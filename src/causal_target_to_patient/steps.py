"""The workflow's steps, in the order workflow.py runs them.

Each step reads the previous steps' outputs for one AACT pull, identified by its
date stamp (YYYYMMDD), and writes its own. Intermediate outputs are parquet
files in the data directory, outside the repository; only export_map writes to
the repository (data/, as CSV). Each step prints a short report of what it did.

    pull_trials        AACT -> ra_trials, ra_interventions
    map_interventions  -> ra_name_molecules, ra_molecule_targets,
                          ra_trial_contrasts, ra_unmatched_names
    check_evidence     AACT -> ra_trial_evidence
    export_map         -> data/ra_trials.csv, data/ra_trial_targets.csv,
                          data/summary.json

Curated inputs (committed, edited by hand) live in curated/trials/.
"""

import json
from datetime import date
from pathlib import Path

import pandas as pd

from causal_target_to_patient.files import read_dated, write_dated
from causal_target_to_patient.release import summary, trial_table, trial_target_table
from causal_target_to_patient.sources.aact import (
    EVIDENCE_TIERS,
    apply_candidate_fallback,
    apply_excluded_trials,
    evidence_tier,
    flag_trials_for_review,
    get_engine,
    pull_ra_trial_arms,
    pull_ra_trial_evidence,
    pull_ra_trial_interventions,
    pull_ra_trials,
)
from causal_target_to_patient.sources.chembl import (
    ChemblClient,
    apply_manual_mechanisms,
    classify_target_contrast,
    flag_excluded_therapies,
    map_names,
    map_targets,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
CURATED = REPO_ROOT / "curated" / "trials"
EXCLUDED_TRIALS = CURATED / "excluded_trials.csv"
OVERRIDES = CURATED / "intervention_overrides.csv"
EXCLUDED_THERAPIES = CURATED / "excluded_therapies.csv"
MANUAL_MECHANISMS = CURATED / "manual_mechanisms.csv"

TEST_CLASSES = ("target_contrast", "head_to_head")


# --- 1. Pull ------------------------------------------------------------------

def pull_trials(data_dir: Path) -> str:
    """Pull the RA trial universe from AACT. Returns the new date stamp.

    Writes, stamped with today's date (AACT refreshes daily):
        ra_trials         one row per eligible trial, with trial set, conditions,
                          arm counts and review flag. Trials in
                          curated/trials/excluded_trials.csv get trial_set
                          "excluded" and their reason.
        ra_interventions  one row per drug or biologic intervention, with its role
                          in the trial (arm_role keeps the role before fallback)
    """
    engine = get_engine()
    trials = pull_ra_trials(engine)
    interventions = pull_ra_trial_interventions(engine)
    arms = flag_trials_for_review(interventions, pull_ra_trial_arms(engine))
    trials = trials.merge(arms, on="nct_id", how="left")
    interventions = apply_candidate_fallback(interventions, arms)

    excluded = pd.read_csv(EXCLUDED_TRIALS)
    trials = apply_excluded_trials(trials, excluded)
    missing = sorted(set(excluded.nct_id) - set(trials.nct_id))
    print(f"Curated trial exclusions applied: {int(trials.exclusion_reason.notna().sum())}"
          + (f"; not in this pull: {', '.join(missing)}" if missing else ""))

    print(f"Eligible trials: {len(trials)}\n")
    print("By trial set and phase:\n",
          trials.groupby(["trial_set", "phase"]).size().to_string(), "\n")
    print("Intervention roles:\n", interventions.role.value_counts().to_string(), "\n")
    print("Trials with no arm records:", int((trials.n_arms == 0).sum()))
    print("Trials by number of investigational interventions:\n",
          trials.n_investigational.value_counts().sort_index().to_string(), "\n")
    print("Trials flagged for review, by trial set:\n",
          trials[trials.needs_review].trial_set.value_counts().to_string(), "\n")

    investigational = interventions[interventions.role == "investigational"]
    print(f"Investigational: {len(investigational)} rows, "
          f"{investigational.intervention_name.str.lower().nunique()} distinct names")
    print("Most frequent investigational names:\n",
          investigational.intervention_name.str.lower()
          .value_counts().head(30).to_string(), "\n")
    print("Most frequent background names:\n",
          interventions[interventions.role == "background"].intervention_name
          .str.lower().value_counts().head(10).to_string())

    stamp = date.today().strftime("%Y%m%d")
    write_dated(trials, data_dir, "ra_trials", stamp)
    write_dated(interventions, data_dir, "ra_interventions", stamp)
    return stamp


# --- 2. Map -------------------------------------------------------------------

def map_interventions(data_dir: Path, stamp: str) -> None:
    """Map interventions to ChEMBL targets and classify each trial's contrast.

    Reads ra_interventions and ra_trials. Writes:
        ra_name_molecules    intervention name -> ChEMBL molecule
        ra_molecule_targets  molecule -> mechanism -> target (gene symbols)
        ra_trial_contrasts   per trial: contrast class and contrasted targets
        ra_unmatched_names   names with no ChEMBL match, by number of trials

    Curated inputs:
        intervention_overrides.csv  name -> name to look up, ChEMBL ID, or EXCLUDE
        excluded_therapies.csv      conventional and symptomatic therapies never
                                    counted as tested
        manual_mechanisms.csv       targets, with sources, for molecules ChEMBL
                                    lacks or has no mechanism for

    ChEMBL responses are cached in <data_dir>/chembl_cache.json and reused.
    """
    interventions = read_dated(data_dir, "ra_interventions", stamp)
    interventions["intervention_key"] = interventions.intervention_name.str.strip().str.lower()
    trials = read_dated(data_dir, "ra_trials", stamp)
    print(f"Read ra_interventions_{stamp}: {len(interventions)} rows")

    overrides_df = pd.read_csv(OVERRIDES)
    overrides = dict(zip(overrides_df.intervention_name.str.strip().str.lower(),
                         overrides_df.maps_to))
    excluded_names = set(pd.read_csv(EXCLUDED_THERAPIES).molecule_pref_name.str.upper())

    to_map = interventions[interventions.role != "placebo"]
    names = sorted(to_map.intervention_key.unique())
    print(f"Mapping {len(names)} distinct names (cached responses are reused)...")

    client = ChemblClient(Path(data_dir) / "chembl_cache.json")
    try:
        molecules = map_names(names, client, overrides)
        parents = sorted(molecules.parent_chembl_id.dropna().unique())
        print(f"Fetching mechanisms for {len(parents)} molecules...")
        targets = map_targets(parents, client)
    finally:
        client.save()

    molecules["excluded_therapy"] = flag_excluded_therapies(molecules, excluded_names)
    no_mechanism = set(parents) - set(targets.parent_chembl_id) if len(targets) else set(parents)
    molecules, targets = apply_manual_mechanisms(molecules, targets,
                                                 pd.read_csv(MANUAL_MECHANISMS))

    # One row per intervention-target pair, for the contrast.
    pairs = (
        interventions[["nct_id", "intervention_key", "role"]]
        .merge(molecules[["intervention_key", "mechanism_key", "excluded_therapy"]],
               on="intervention_key", how="left")
        .merge(targets[["parent_chembl_id", "target_chembl_id"]]
               .rename(columns={"parent_chembl_id": "mechanism_key"}),
               on="mechanism_key", how="left")
    )
    # Arm records showing a control, for trials whose control intervention isn't listed.
    controlled = set(trials.loc[(trials.n_arms >= 2) & (trials.n_comparator_arms >= 1), "nct_id"])
    contrasts = classify_target_contrast(pairs, controlled).merge(
        trials[["nct_id", "trial_set", "phase"]], on="nct_id", how="left"
    )

    excluded_name = molecules.excluded.astype("boolean").fillna(False).astype(bool)
    # Resolved: a ChEMBL molecule, a manual mechanism, or an explicit exclusion.
    resolved = molecules.mechanism_key.notna() | excluded_name
    unmatched = molecules[~resolved]
    unmatched_counts = (
        to_map[to_map.intervention_key.isin(unmatched.intervention_key)]
        .groupby("intervention_key").nct_id.nunique()
        .sort_values(ascending=False).rename("n_trials").reset_index()
    )
    fully_resolved = resolved.groupby(molecules.intervention_key).all()
    print(f"\nNames fully resolved: {fully_resolved.sum()} of {len(fully_resolved)}")
    print(f"Molecules with no ChEMBL mechanism: {len(no_mechanism)}")
    print(f"Components given a manual mechanism: "
          f"{int(molecules.mechanism_key.isin(targets.loc[targets.mechanism_source != 'chembl', 'parent_chembl_id']).sum())}")
    print(f"Name components on the excluded list: {int(molecules.excluded_therapy.sum())}")
    print("\nContrast class by trial set:\n",
          pd.crosstab(contrasts.contrast_class, contrasts.trial_set, margins=True).to_string())
    print("\nMost frequent unmatched names (by trials):\n",
          unmatched_counts.head(30).to_string(index=False))

    labelling = contrasts[(contrasts.trial_set == "labelling") &
                          contrasts.contrast_class.isin(TEST_CLASSES)]
    top = (labelling.contrast_targets.str.split(";").explode()
           .value_counts().head(30).rename_axis("target_chembl_id").rename("n_trials").reset_index()
           .merge(targets.drop_duplicates("target_chembl_id")
                  [["target_chembl_id", "target_pref_name", "gene_symbols"]],
                  on="target_chembl_id", how="left"))
    print("\nMost frequently contrasted targets in labelling trials:\n",
          top.to_string(index=False))

    write_dated(molecules, data_dir, "ra_name_molecules", stamp)
    write_dated(targets, data_dir, "ra_molecule_targets", stamp)
    write_dated(contrasts, data_dir, "ra_trial_contrasts", stamp)
    write_dated(unmatched_counts, data_dir, "ra_unmatched_names", stamp)


# --- 3. Evidence --------------------------------------------------------------

def _share(mask: pd.Series) -> str:
    return f"{int(mask.sum()):>4}  ({mask.mean():.0%})"


def check_evidence(data_dir: Path, stamp: str) -> None:
    """Count the outcome evidence available for each eligible trial.

    Reads ra_trial_contrasts and ra_trials. Evidence counts are pulled live from
    AACT, so they can be newer than the trial pull; the output still carries the
    pull's stamp, so every file from one run shares a stamp. Writes:
        ra_trial_evidence  per eligible trial: evidence counts and tier
    """
    count_columns = ("n_primary_outcomes", "n_primary_p_values",
                     "n_result_refs", "n_derived_refs")
    contrasts = read_dated(data_dir, "ra_trial_contrasts", stamp)
    trials = read_dated(data_dir, "ra_trials", stamp,
                        columns=["nct_id", "overall_status", "why_stopped",
                                 "results_first_submitted_date"])

    evidence = pull_ra_trial_evidence(get_engine())
    df = (contrasts[["nct_id", "trial_set", "phase", "contrast_class"]]
          .merge(trials, on="nct_id", how="left")
          .merge(evidence, on="nct_id", how="left"))
    for col in count_columns:
        df[col] = df[col].fillna(0).astype(int)
    df["n_publications"] = df.n_result_refs + df.n_derived_refs
    df["evidence_tier"] = [
        evidence_tier(o, p, n, w) for o, p, n, w in zip(
            df.n_primary_outcomes, df.n_primary_p_values,
            df.n_publications, df.why_stopped)
    ]
    df["evidence_tier"] = pd.Categorical(df.evidence_tier, categories=EVIDENCE_TIERS,
                                         ordered=True)

    tested = df[(df.trial_set == "labelling") & df.contrast_class.isin(TEST_CLASSES)]
    print(f"\nLabelling trials that test a contrast: {len(tested)}\n")
    print("Evidence held in AACT (a trial can have several):")
    print("  results posted          ", _share(tested.results_first_submitted_date.notna()))
    print("  primary outcome posted  ", _share(tested.n_primary_outcomes > 0))
    print("  primary p-value         ", _share(tested.n_primary_p_values > 0))
    print("  results publication     ", _share(tested.n_result_refs > 0))
    print("  PubMed-linked (derived) ", _share(tested.n_derived_refs > 0))
    print("  any publication         ", _share(tested.n_publications > 0))
    print("  reason for stopping     ", _share(tested.why_stopped.notna()))
    print("  primary outcome posted, no publication ",
          _share((tested.n_primary_outcomes > 0) & (tested.n_publications == 0)))
    print("  publication, no primary outcome posted ",
          _share((tested.n_primary_outcomes == 0) & (tested.n_publications > 0)))
    print("\nBest evidence tier by overall status:\n",
          pd.crosstab(tested.evidence_tier, tested.overall_status,
                      margins=True, dropna=False).to_string())
    print("\nBest evidence tier by phase:\n",
          pd.crosstab(tested.evidence_tier, tested.phase,
                      margins=True, dropna=False).to_string())

    write_dated(df, data_dir, "ra_trial_evidence", stamp)


# --- 4. Export ----------------------------------------------------------------

def export_map(data_dir: Path, stamp: str, out_dir: Path = REPO_ROOT / "data") -> dict:
    """Export the trial-to-target map for publication. Returns the summary.

    Reads all of the above for one stamp and writes, as CSV:
        data/ra_trials.csv         one row per trial
        data/ra_trial_targets.csv  one row per trial, intervention, component, target
        data/summary.json          headline counts and the source date stamp

    Column definitions, licence and attribution are in data/README.md. The
    summary feeds the funnel diagram, so published numbers come from one place.
    """
    def read(prefix):
        return read_dated(data_dir, prefix, stamp)

    targets = read("ra_molecule_targets")
    trials = trial_table(read("ra_trials"), read("ra_trial_contrasts"),
                         read("ra_trial_evidence"), targets)
    trial_targets = trial_target_table(read("ra_interventions"),
                                       read("ra_name_molecules"), targets)
    counts = {"source_stamp": stamp, **summary(trials, trial_targets)}

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    trials.to_csv(out_dir / "ra_trials.csv", index=False)
    trial_targets.to_csv(out_dir / "ra_trial_targets.csv", index=False)
    (out_dir / "summary.json").write_text(json.dumps(counts, indent=2) + "\n")

    print(f"ra_trials.csv: {len(trials)} trials; "
          f"ra_trial_targets.csv: {len(trial_targets)} rows")
    print(f"Labelling trials: {counts['by_trial_set'].get('labelling', 0)}; "
          f"contrast tests: {counts['labelling_tests']}; "
          f"targets tested: {counts['targets_tested']}")
    return counts
