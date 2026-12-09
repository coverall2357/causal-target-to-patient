"""Draft the list of melanoma targets with known clinical successes and failures.

Pulls every drug with clinical records for melanoma from Open Targets, maps the
drugs to their targets, and proposes an outcome per target:

    success     at least one drug against the target is approved for melanoma
    failure     a drug against it reached phase 3 without approval (and has no
                ongoing phase 3), or one of its trials stopped for lack of efficacy
    unresolved  everything else

Scope is cutaneous melanoma: melanoma and its descendants in the disease
ontology, minus the non-cutaneous subtypes (uveal, mucosal and others, by name),
and minus individual trials whose titles name one of those subtypes. Trials
indexed only to "melanoma" are assumed to be cutaneous; most are, but not all.

A failed combination trial counts only against the drugs in it that are not
approved for melanoma: a failed IDO1 inhibitor plus anti-PD-1 trial is an IDO1
failure, not a PD-1 one. Combination failures are flagged for review.

ChEMBL's melanoma indications are a cross-check on approval status.
The output is a draft: Chris reviews it and records decisions in curated/melanoma/.
"""

import re
from datetime import date
from pathlib import Path

import pandas as pd

from causal_target_to_patient.files import write_dated
from causal_target_to_patient.labelling.runs import refuse_overwrite
from causal_target_to_patient.sources.chembl import ChemblClient
from causal_target_to_patient.sources.opentargets import OpenTargetsClient

ROOT_NAME = "melanoma"
# Non-cutaneous melanoma subtypes, matched on disease names and trial titles.
NON_CUTANEOUS = re.compile(
    r"uveal|ocular|intraocular|choroid|ciliary body|\biris\b|conjunctiv|mucosal"
    r"|vulvar|vaginal|anorectal|sinonasal|leptomeningeal",
    re.IGNORECASE,
)
# MeSH "Melanoma", for ChEMBL's indication records (alongside the EFO ids in scope).
CHEMBL_MESH_IDS = ("D008545",)
ONGOING = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING",
           "ENROLLING_BY_INVITATION"}
APPROVED = 4.0


# --- small rules (unit-tested) -------------------------------------------------

def stage_rank(text) -> float:
    """A clinical stage label as a number: approval 4, phase 2/3 2.5, early phase 1 0.5.

    Accepts labels like "APPROVAL", "PHASE_3", "Phase 2/Phase 3", "EARLY_PHASE_1".
    Returns NaN when no phase can be read.
    """
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return float("nan")
    t = str(text).upper()
    if "APPROV" in t or re.search(r"PHASE[_ ]?4|\bIV\b", t):
        return APPROVED
    if "PRECLINICAL" in t:
        return 0.0
    if "EARLY" in t and "1" in t:
        return 0.5
    if "PHASE" in t:
        digits = [int(d) for d in re.findall(r"[1-4]", t)]
        if digits:
            return sum(digits) / len(digits)
    return float("nan")


def is_efficacy_stop(categories) -> bool:
    """True if any stop-reason category means lack of efficacy."""
    return any("negative" in c.lower() or "efficacy" in c.lower()
               for c in (categories or []))


def is_ongoing(status) -> bool:
    if not isinstance(status, str):
        return False
    return re.sub(r"[^A-Z]+", "_", status.upper()).strip("_") in ONGOING


def scope_diseases(tree: list[dict]) -> pd.DataFrame:
    """Diseases in the melanoma tree, with whether each counts as cutaneous."""
    df = pd.DataFrame(tree, columns=["id", "name", "parent"])
    df["included"] = ~df.name.str.contains(NON_CUTANEOUS)
    # Descendants of an excluded subtype are excluded too.
    excluded = set(df.loc[~df.included, "id"])
    changed = True
    while changed:
        more = df.parent.isin(excluded) & df.included
        changed = bool(more.any())
        df.loc[more, "included"] = False
        excluded |= set(df.loc[more, "id"])
    return df


# --- flattening Open Targets records --------------------------------------------

def flatten(candidates: dict[str, dict]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Drugs, drug-target pairs and clinical reports from candidates per disease id."""
    drugs, pairs, reports = [], [], []
    for disease_id, block in candidates.items():
        for row in block["rows"]:
            drug = row.get("drug") or {}
            if not drug.get("id"):
                continue
            drugs.append({"drug_id": drug["id"], "drug_name": drug.get("name"),
                          "drug_type": drug.get("drugType"), "disease_id": disease_id,
                          "max_stage": row.get("maxClinicalStage")})
            for moa in (drug.get("mechanismsOfAction") or {}).get("rows", []):
                for t in moa.get("targets", []):
                    pairs.append({"drug_id": drug["id"], "target_id": t["id"],
                                  "symbol": t["approvedSymbol"],
                                  "action_type": moa.get("actionType")})
            for r in row.get("clinicalReports", []):
                in_report = [d["drug"]["id"] for d in r.get("drugs", []) if d.get("drug")]
                reports.append({
                    "report_id": r["id"], "drug_id": drug["id"], "disease_id": disease_id,
                    "source": r.get("source"), "url": r.get("url"), "title": r.get("title"),
                    "stage": r.get("clinicalStage"), "phase": r.get("trialPhase"),
                    "status": r.get("trialOverallStatus"), "start": r.get("trialStartDate"),
                    "why_stopped": r.get("trialWhyStopped"),
                    "stop_categories": ";".join(r.get("trialStopReasonCategories") or []),
                    "report_drugs": ";".join(sorted(set(in_report) or {drug["id"]})),
                })
    drugs = pd.DataFrame(drugs, columns=["drug_id", "drug_name", "drug_type",
                                         "disease_id", "max_stage"])
    pairs = pd.DataFrame(pairs, columns=["drug_id", "target_id", "symbol", "action_type"])
    reports = pd.DataFrame(reports, columns=[
        "report_id", "drug_id", "disease_id", "source", "url", "title", "stage", "phase",
        "status", "start", "why_stopped", "stop_categories", "report_drugs"])
    return drugs, pairs.drop_duplicates(), reports


# --- outcomes -----------------------------------------------------------------

def drug_outcomes(drugs: pd.DataFrame, reports: pd.DataFrame) -> pd.DataFrame:
    """One row per drug: approved, failed or unresolved, with the basis."""
    best = (drugs.assign(rank=drugs.max_stage.map(stage_rank))
            .groupby(["drug_id", "drug_name"], dropna=False)["rank"].max()
            .rename("max_stage_rank").reset_index())
    approved = set(best.loc[best.max_stage_rank >= APPROVED, "drug_id"])

    reports = reports.drop_duplicates("report_id").copy()
    reports["rank"] = reports.stage.map(stage_rank)
    reports["efficacy_stop"] = reports.stop_categories.str.split(";").map(is_efficacy_stop)
    reports["ongoing"] = reports.status.map(is_ongoing)
    reports["n_drugs"] = reports.report_drugs.str.split(";").map(len)

    stop_failures: dict[str, list[str]] = {}
    combo_failure: set[str] = set()
    for r in reports[reports.efficacy_stop].itertuples():
        for d in r.report_drugs.split(";"):
            if d and d not in approved:
                stop_failures.setdefault(d, []).append(r.report_id)
                if r.n_drugs > 1:
                    combo_failure.add(d)
    ongoing_p3 = set()
    for r in reports[reports.ongoing & (reports["rank"] >= 3)].itertuples():
        ongoing_p3 |= set(r.report_drugs.split(";"))

    out = []
    for b in best.itertuples():
        d = b.drug_id
        if d in approved:
            outcome, basis = "approved", "approved for melanoma"
        elif d in stop_failures:
            outcome = "failed"
            basis = "stopped for efficacy: " + ";".join(sorted(stop_failures[d]))
        elif b.max_stage_rank >= 3 and d not in ongoing_p3:
            outcome, basis = "failed", "reached phase 3 without approval"
        elif b.max_stage_rank >= 3:
            outcome, basis = "unresolved", "phase 3 ongoing"
        else:
            outcome, basis = "unresolved", "below phase 3"
        out.append({"drug_id": d, "drug_name": b.drug_name,
                    "max_stage_rank": b.max_stage_rank, "outcome": outcome,
                    "basis": basis, "combination_failure": d in combo_failure})
    return pd.DataFrame(out, columns=["drug_id", "drug_name", "max_stage_rank", "outcome",
                                      "basis", "combination_failure"])


def target_outcomes(drug_status: pd.DataFrame, pairs: pd.DataFrame) -> pd.DataFrame:
    """One row per target: success, failure or unresolved, from its drugs."""
    df = pairs.merge(drug_status, on="drug_id", how="inner")

    def names(rows, outcome):
        return ";".join(sorted(set(rows.loc[rows.outcome == outcome, "drug_name"].dropna())))

    out = []
    for (tid, sym), rows in df.groupby(["target_id", "symbol"]):
        if (rows.outcome == "approved").any():
            outcome = "success"
        elif (rows.outcome == "failed").any():
            outcome = "failure"
        else:
            outcome = "unresolved"
        failed = rows[rows.outcome == "failed"]
        out.append({
            "target_id": tid, "symbol": sym, "outcome": outcome,
            "approved_drugs": names(rows, "approved"),
            "failed_drugs": names(rows, "failed"),
            "failure_basis": " | ".join(sorted(set(failed.basis))),
            "combination_failure": bool(failed.combination_failure.any()),
            "unresolved_drugs": names(rows, "unresolved"),
            "n_drugs": rows.drug_id.nunique(),
            "max_stage_rank": rows.max_stage_rank.max(),
        })
    order = {"success": 0, "failure": 1, "unresolved": 2}
    return (pd.DataFrame(out).sort_values(
        ["outcome", "max_stage_rank", "n_drugs"], ascending=[True, False, False],
        key=lambda s: s.map(order) if s.name == "outcome" else s)
        .reset_index(drop=True))


def chembl_check(drug_status: pd.DataFrame, chembl_phase: dict[str, float]) -> pd.Series:
    """Per drug: whether ChEMBL's melanoma phase agrees with the approval call."""
    def check(row):
        phase = chembl_phase.get(row.drug_id)
        if phase is None:
            return "not in ChEMBL melanoma indications"
        ot_approved = row.outcome == "approved"
        if ot_approved == (phase >= APPROVED):
            return "agree"
        return (f"Open Targets {'approved' if ot_approved else 'not approved'}; "
                f"ChEMBL phase {phase:g}")
    return drug_status.apply(check, axis=1)


def chembl_melanoma_phases(client: ChemblClient, efo_ids: list[str]) -> dict[str, float]:
    """Highest ChEMBL melanoma phase per parent molecule, by EFO and MeSH ids."""
    best: dict[str, float] = {}
    filters = ([{"efo_id": e} for e in efo_ids if e.startswith("EFO_")]
               + [{"mesh_id": m} for m in CHEMBL_MESH_IDS])
    for f in filters:
        for rec in client.drug_indications(**f):
            phase = pd.to_numeric(rec.get("max_phase_for_ind"), errors="coerce")
            parent = rec.get("parent_molecule_chembl_id") or rec.get("molecule_chembl_id")
            if parent and pd.notna(phase):
                best[parent] = max(best.get(parent, 0.0), float(phase))
    return best


# --- the step -----------------------------------------------------------------

REVIEW_COLUMNS = ["symbol", "target_id", "outcome", "approved_drugs", "failed_drugs",
                  "failure_basis", "combination_failure", "unresolved_drugs", "n_drugs",
                  "max_stage_rank", "chembl_check", "decision", "notes"]


def draft_melanoma_targets(data_dir: Path, root_id: str | None = None,
                           force: bool = False) -> str:
    """Pull, classify and write the draft target list. Returns the date stamp."""
    data_dir = Path(data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    stamp = date.today().strftime("%Y%m%d")
    review_path = data_dir / f"melanoma_target_review_{stamp}.csv"
    refuse_overwrite([review_path], force)

    ot = OpenTargetsClient(data_dir / "opentargets_cache.json")
    try:
        if root_id is None:
            hits = ot.search_diseases(ROOT_NAME)
            exact = [h for h in hits if h["name"].lower() == ROOT_NAME]
            if not exact:
                raise ValueError("No disease named 'melanoma'; hits: "
                                 + "; ".join(f"{h['id']} {h['name']}" for h in hits))
            root_id = exact[0]["id"]
        scope = scope_diseases(ot.disease_tree(root_id))
        print(f"Root: {root_id} ({ROOT_NAME}); diseases in tree: {len(scope)}, "
              f"included: {int(scope.included.sum())}")
        print("Excluded as non-cutaneous:\n  "
              + "\n  ".join(scope.loc[~scope.included, "name"]) )

        candidates = {}
        for did in scope.loc[scope.included, "id"]:
            block = ot.clinical_candidates(did)
            if block["count"] > len(block["rows"]):
                print(f"WARNING {did}: {block['count']} candidates, "
                      f"{len(block['rows'])} returned (paging needed)")
            candidates[did] = block
    finally:
        ot.save()

    drugs, pairs, reports = flatten(candidates)
    non_cut = reports.title.fillna("").str.contains(NON_CUTANEOUS)
    print(f"\nDrugs: {drugs.drug_id.nunique()}; drug-target pairs: {len(pairs)}; "
          f"clinical reports: {reports.report_id.nunique()} "
          f"({int(non_cut.sum())} dropped for non-cutaneous titles)")
    reports = reports[~non_cut]
    print("maxClinicalStage values:", sorted(drugs.max_stage.dropna().unique()))
    print("Report stage values:", sorted(reports.stage.dropna().unique()))
    print("Trial status values:", sorted(reports.status.dropna().unique()))
    cats = sorted({c for s in reports.stop_categories for c in s.split(";") if c})
    print("Stop-reason categories:", cats)

    status = drug_outcomes(drugs, reports)
    chembl = ChemblClient(data_dir / "chembl_cache.json")
    try:
        phases = chembl_melanoma_phases(chembl, list(scope.loc[scope.included, "id"]))
    finally:
        chembl.save()
    status["chembl_check"] = chembl_check(status, phases)
    targets = target_outcomes(status, pairs)
    disagree = status[status.chembl_check.str.startswith("Open Targets")]
    targets["chembl_check"] = targets.target_id.map(
        lambda t: "; ".join(
            f"{r.drug_name}: {r.chembl_check}"
            for r in disagree[disagree.drug_id.isin(pairs.loc[pairs.target_id == t, "drug_id"])]
            .itertuples()) or "agree or not in ChEMBL")
    targets["decision"] = ""
    targets["notes"] = ""

    print("\nDrugs by outcome:\n", status.outcome.value_counts().to_string())
    print("Targets by outcome:\n", targets.outcome.value_counts().to_string())
    print(f"Drugs where ChEMBL disagrees on approval: {len(disagree)}")
    print("\nTop targets:\n", targets[["symbol", "outcome", "approved_drugs",
                                       "failed_drugs"]].head(30).to_string(index=False))

    write_dated(scope, data_dir, "melanoma_scope", stamp)
    write_dated(status, data_dir, "melanoma_drugs", stamp)
    write_dated(reports, data_dir, "melanoma_reports", stamp)
    write_dated(pairs, data_dir, "melanoma_drug_targets", stamp)
    write_dated(targets, data_dir, "melanoma_targets", stamp)
    targets[REVIEW_COLUMNS].to_csv(review_path, index=False)
    print(f"\nReview sheet: {review_path}")
    return stamp
