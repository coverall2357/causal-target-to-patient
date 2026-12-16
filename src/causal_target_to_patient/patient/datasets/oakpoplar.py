"""OAK and POPLAR: atezolizumab vs docetaxel in previously treated lung cancer.

Gandara DR et al., Nature Medicine 24:1441-1448 (2018), doi:10.1038/s41591-018-0134-3,
Supplementary Table 8. Registered as "oakpoplar" in causal-data/datasets.yaml.

Two randomized trials in one workbook: OAK (850 patients) and POPLAR (287).

What was checked, and what to know:
- Censoring flags (OS.CNSR, PFS.CNSR) are 1 = censored, 0 = event. Confirmed
  against the survival times; `os_event` and `pfs_event` are 1 = event.
- Times are in months.
- "." marks a missing value in the workbook.
- `response` follows the trials' own convention: 1 = confirmed CR or PR, 0 for
  everyone else, including "NE" (not evaluable) and blank. Patients without a
  usable response are far more common on docetaxel (74 vs 30 in OAK), so
  dropping them would favor docetaxel. The raw `bcor` column stays for anyone
  who wants to restrict to evaluable patients.
- PD-L1 categories exist only for OAK; they are missing for every POPLAR patient.
- Nobody is dropped here. The biomarker-evaluable flag (`bep`) and the blood
  TMB QC result stay as columns; excluding patients is an analysis choice.
"""

import warnings
from pathlib import Path

import pandas as pd

from causal_target_to_patient.registry import DEFAULT_DATA_ROOT, dataset_dir

KEY = "oakpoplar"
FILE = "41591_2018_134_MOESM3_ESM.xlsx"
SHEETS = {"OAK": "OAK_Clinical_Data", "POPLAR": "POPLAR_Clinical_Data"}
ARMS = {"MPDL3280A": "atezolizumab", "Docetaxel": "docetaxel"}
RESPONDERS = {"CR", "PR"}

# Released column -> standard name. Where the two trials name a column
# differently, both spellings are listed.
RENAME = {
    "BAGE": "age", "SEX": "sex", "race2": "race", "HIST": "histology",
    "ECOGGR": "ecog", "PRIORTX": "prior_therapy", "PRIORTXC": "prior_therapy",
    "TOBHX": "smoking", "blSLD": "baseline_sld", "METSITES": "met_sites",
    "KRASMUT": "kras", "EGFRMUT": "egfr", "EMLAMUT": "alk", "EML4MUT": "alk",
    "BCOR": "bcor", "btmb": "btmb", "cfDNA_input_ng": "cfdna_input_ng",
    "cfDNA_Input_ng": "cfdna_input_ng", "MSAF": "msaf",
    "Median_exon_coverage": "median_exon_coverage",
    "btmb_QC": "btmb_qc", "QC_Status": "btmb_qc",
}
LOWERCASE = ["sex", "histology", "smoking", "race", "kras", "egfr", "alk", "btmb_qc"]

COLUMNS = [
    "patient_id", "trial", "arm", "treated",
    "os_months", "os_event", "pfs_months", "pfs_event", "bcor", "response",
    "age", "sex", "race", "histology", "ecog", "prior_therapy", "smoking",
    "baseline_sld", "met_sites", "kras", "egfr", "alk",
    "pdl1_any", "pdl1_high", "btmb", "bep", "btmb_qc",
    "cfdna_input_ng", "msaf", "median_exon_coverage",
]


def _read_sheet(path: Path, sheet: str) -> pd.DataFrame:
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unknown extension", category=UserWarning)
        return pd.read_excel(path, sheet_name=sheet, na_values=".")


def _event(censored: pd.Series) -> pd.Series:
    if not censored.isin([0, 1]).all():
        raise ValueError(f"censoring flag has values other than 0 and 1: "
                         f"{sorted(censored.dropna().unique())}")
    return (1 - censored).astype(int)


def _pdl1(raw: pd.DataFrame, column: str, positive: str) -> pd.Series:
    """1 = positive category, 0 = negative, missing if unknown or not measured."""
    if column not in raw:
        return pd.Series(pd.NA, index=raw.index, dtype="Int64")
    values = raw[column].where(raw[column].ne("UNKNOWN"))
    return values.map(lambda v: pd.NA if pd.isna(v) else int(v == positive)).astype("Int64")


def _standardize(raw: pd.DataFrame, trial: str) -> pd.DataFrame:
    unknown_arms = set(raw["TRT01P"].dropna()) - set(ARMS)
    if unknown_arms:
        raise ValueError(f"{trial}: unexpected treatment arms {sorted(unknown_arms)}")
    out = raw.rename(columns=RENAME).copy()
    out["patient_id"] = trial + "-" + raw["PtID"].astype(str)
    out["trial"] = trial
    out["arm"] = raw["TRT01P"].map(ARMS)
    out["treated"] = out["arm"].eq("atezolizumab").astype(int)
    out["os_months"] = raw["OS"].astype(float)
    out["os_event"] = _event(raw["OS.CNSR"])
    out["pfs_months"] = raw["PFS"].astype(float)
    out["pfs_event"] = _event(raw["PFS.CNSR"])
    out["response"] = raw["BCOR"].isin(RESPONDERS).astype(int)
    out["pdl1_any"] = _pdl1(raw, "TC1IC1", "TC1/2/3 or IC1/2/3")
    out["pdl1_high"] = _pdl1(raw, "TC3IC3", "TC3 or IC3")
    out["bep"] = raw["BEP"].eq("Y")
    for column in LOWERCASE:
        out[column] = out[column].str.lower()
    return out.reindex(columns=COLUMNS)


def load(data_root: Path = DEFAULT_DATA_ROOT) -> pd.DataFrame:
    """One row per patient, both trials, in standard column names."""
    path = dataset_dir(KEY, "tables", data_root) / FILE
    table = pd.concat(
        [_standardize(_read_sheet(path, sheet), trial) for trial, sheet in SHEETS.items()],
        ignore_index=True,
    )
    if table["patient_id"].duplicated().any():
        raise ValueError("duplicate patient ids")
    return table
