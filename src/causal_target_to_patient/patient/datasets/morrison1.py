"""MORRISON-1: harmonized melanoma immunotherapy cohorts (Campbell et al. 2023).

Campbell KM et al., Cancer Cell 41(4):791-806 (2023), doi:10.1016/j.ccell.2023.03.010.
Data: github.com/ParkerICI/MORRISON-1-public, registered as "morrison1" in
causal-data/datasets.yaml.

427 patients from six cohorts. Two are randomized: CheckMate 067 (anti-CTLA-4,
anti-PD-1, or both) and CheckMate 064 (the two drugs in either order). The
others are single-arm or observational.

Caveats from the data dictionary and inspection:
- PFS and OS have no event status, so they are kept but not usable as
  survival outcomes; best overall response is the outcome.
- Molecular covariates exist only for patients with a pre-treatment biopsy
  (one per patient); on- and post-treatment samples are excluded.
"""

import re
from pathlib import Path

import pandas as pd

from causal_target_to_patient.registry import DEFAULT_DATA_ROOT, dataset_dir

KEY = "morrison1"
RESPONDERS = {"CR", "PR"}
RANDOMIZED_COHORTS = {"064", "067"}
CLINICAL_FILE = "Subjects-CancerCell-MORRISON1-metadata.tsv"
WES_FILE = "WES-CancerCell-MORRISON1-metadata.tsv"
RNA_FILE = "RNA-CancerCell-MORRISON1-metadata.tsv"
SIGNATURES_FILE = "RNA-CancerCell-MORRISON1-immune_signatures-tiara_pd1-all_samples.tsv"


def load_clinical(data_root: Path = DEFAULT_DATA_ROOT) -> pd.DataFrame:
    """One row per patient, in standard column names."""
    raw = pd.read_csv(dataset_dir(KEY, "clinical", data_root) / CLINICAL_FILE,
                      sep="\t", dtype={"cohort": str})
    return pd.DataFrame({
        "subject_id": raw["subject.id"],
        "cohort": raw["cohort"],
        "randomized": raw["cohort"].isin(RANDOMIZED_COHORTS),
        "treatment": raw["treatment.regimen.name"],
        "bor": raw["bor"],
        "response": raw["bor"].isin(RESPONDERS).astype(int),
        "age": raw["subject.age"],
        "sex": raw["subject.sex"],
        "tumor_type": raw["sample.tumor.type"],
        "prior_anti_ctla4": raw["previous.treatment"].eq("ctla4"),
        "pfs_months_no_event_status": raw["pfs"],
        "os_months_no_event_status": raw["os"],
    })


def _pre_treatment(meta: pd.DataFrame) -> pd.DataFrame:
    pre = meta[meta["timepoint.id"].str.endswith("-pre")]
    if pre["subject.id"].duplicated().any():
        raise ValueError("more than one pre-treatment sample for a patient")
    return pre


def load_baseline_tmb(data_root: Path = DEFAULT_DATA_ROOT) -> pd.DataFrame:
    """Pre-treatment exome features: TMB (mutations per Mb), purity, ploidy."""
    meta = pd.read_csv(dataset_dir(KEY, "wes", data_root) / WES_FILE, sep="\t")
    pre = _pre_treatment(meta)
    return pre[["subject.id", "tmb", "purity", "ploidy"]].rename(
        columns={"subject.id": "subject_id"})


def load_baseline_signatures(data_root: Path = DEFAULT_DATA_ROOT) -> pd.DataFrame:
    """Pre-treatment immune gene-signature scores, one row per patient.

    Columns are prefixed "sig_" and made safe for formulas (each run of spaces
    and symbols becomes one underscore).
    """
    meta = pd.read_csv(dataset_dir(KEY, "rna_seq", data_root) / RNA_FILE, sep="\t")
    scores = pd.read_csv(dataset_dir(KEY, "rna_seq_data", data_root) / SIGNATURES_FILE,
                         sep="\t")
    pre = _pre_treatment(meta)[["sample.id", "subject.id"]]
    merged = pre.merge(scores.drop(columns=["subject.id", "response",
                                            "previous.treatment"]), on="sample.id")
    features = merged.drop(columns=["sample.id", "subject.id"])
    features.columns = ["sig_" + re.sub(r"[^0-9A-Za-z]+", "_", c).strip("_")
                        for c in features.columns]
    return pd.concat([merged[["subject.id"]].rename(columns={"subject.id": "subject_id"}),
                      features], axis=1)


def standard_table(data_root: Path = DEFAULT_DATA_ROOT) -> pd.DataFrame:
    """Clinical table with baseline TMB and signatures joined (missing if no
    pre-treatment biopsy), plus flags for which data each patient has."""
    clinical = load_clinical(data_root)
    tmb = load_baseline_tmb(data_root)
    signatures = load_baseline_signatures(data_root)
    table = (clinical.merge(tmb, on="subject_id", how="left")
             .merge(signatures, on="subject_id", how="left"))
    table["has_wes"] = table.subject_id.isin(tmb.subject_id)
    table["has_rna"] = table.subject_id.isin(signatures.subject_id)
    return table
