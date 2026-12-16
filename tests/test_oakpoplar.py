"""Tests for the OAK and POPLAR loader, on a tiny made-up workbook."""

import pandas as pd
import pytest

from causal_target_to_patient.patient.datasets import oakpoplar

REGISTRY = """oakpoplar:
  source: supplement
  accession: gandara2018
  data_dirs:
    tables: .
"""

COMMON = {
    "PtID": [1, 2, 3], "BEP": ["Y", "N", "Y"], "BAGE": [60, 70, 65],
    "race2": ["WHITE", "ASIAN", "OTHER"], "SEX": ["M", "F", "M"],
    "HIST": ["SQUAMOUS", "NON-SQUAMOUS", "NON-SQUAMOUS"], "ECOGGR": [0, 1, 1],
    "TOBHX": ["NEVER", "CURRENT", "PREVIOUS"], "blSLD": [50.0, 80.0, 20.0],
    "METSITES": [2, 3, 1], "KRASMUT": [None, "POSITIVE", "NEGATIVE"],
    "EGFRMUT": ["NEGATIVE", "POSITIVE", "."], "btmb": [4.0, ".", 12.0],
    "MSAF": [0.1, 0.2, 0.3], "Median_exon_coverage": [1000, 1100, 1200],
    "PFS": [1.0, 3.0, 5.0], "PFS.CNSR": [0, 0, 1],
    "OS": [4.0, 6.0, 9.0], "OS.CNSR": [0, 1, 1],
    "TRT01P": ["Docetaxel", "MPDL3280A", "MPDL3280A"], "BCOR": ["PD", "CR", "NE"],
}


@pytest.fixture
def data_root(tmp_path):
    (tmp_path / "datasets.yaml").write_text(REGISTRY)
    folder = tmp_path / "supplement" / "gandara2018" / "downloaded"
    folder.mkdir(parents=True)
    oak = pd.DataFrame({
        **COMMON, "cfDNA_input_ng": [8.0, 9.0, 10.0], "btmb_QC": ["pass", "fail", "pass"],
        "PRIORTXC": [1, 2, 1], "EML4MUT": ["NEGATIVE"] * 3,
        "TC1IC1": ["TC1/2/3 or IC1/2/3", "TC0 and IC0", "UNKNOWN"],
        "TC3IC3": ["TC3 or IC3", "TC0/1/2 and IC0/1/2", "UNKNOWN"],
    })
    poplar = pd.DataFrame({
        **COMMON, "cfDNA_Input_ng": [8.0, 9.0, 10.0], "QC_Status": ["PASS"] * 3,
        "PRIORTX": [1, 1, 2], "EMLAMUT": ["NEGATIVE"] * 3,
    })
    with pd.ExcelWriter(folder / oakpoplar.FILE) as writer:
        oak.to_excel(writer, sheet_name="OAK_Clinical_Data", index=False)
        poplar.to_excel(writer, sheet_name="POPLAR_Clinical_Data", index=False)
    return tmp_path


def test_one_row_per_patient_with_unique_ids(data_root):
    table = oakpoplar.load(data_root)
    assert len(table) == 6
    assert table["trial"].value_counts().to_dict() == {"OAK": 3, "POPLAR": 3}
    assert table["patient_id"].is_unique
    assert list(table.columns) == oakpoplar.COLUMNS


def test_censoring_is_flipped_to_event(data_root):
    oak = oakpoplar.load(data_root).query("trial == 'OAK'")
    assert oak["os_event"].tolist() == [1, 0, 0]
    assert oak["pfs_event"].tolist() == [1, 1, 0]
    assert oak["os_months"].tolist() == [4.0, 6.0, 9.0]


def test_treatment_coding(data_root):
    oak = oakpoplar.load(data_root).query("trial == 'OAK'")
    assert oak["arm"].tolist() == ["docetaxel", "atezolizumab", "atezolizumab"]
    assert oak["treated"].tolist() == [0, 1, 1]


def test_dots_become_missing_and_columns_harmonize(data_root):
    table = oakpoplar.load(data_root)
    assert table["btmb"].isna().sum() == 2
    assert table["egfr"].isna().sum() == 2
    assert table["prior_therapy"].notna().all()
    assert table["alk"].notna().all()
    assert table["btmb_qc"].str.islower().all()


def test_response_is_intention_to_treat_and_pdl1(data_root):
    table = oakpoplar.load(data_root)
    oak = table.query("trial == 'OAK'")
    assert oak["response"].tolist() == [0, 1, 0]
    assert oak["response"].notna().all()
    for column in ("pdl1_any", "pdl1_high"):
        assert oak[column].isna().tolist() == [False, False, True]
        assert oak[column].iloc[:2].tolist() == [1, 0]
    assert table.query("trial == 'POPLAR'")["pdl1_any"].isna().all()


def test_bad_censoring_flag_is_rejected(data_root):
    path = data_root / "supplement" / "gandara2018" / "downloaded" / oakpoplar.FILE
    sheets = pd.read_excel(path, sheet_name=None)
    sheets["OAK_Clinical_Data"].loc[0, "OS.CNSR"] = 2
    with pd.ExcelWriter(path) as writer:
        for name, frame in sheets.items():
            frame.to_excel(writer, sheet_name=name, index=False)
    with pytest.raises(ValueError, match="censoring flag"):
        oakpoplar.load(data_root)
