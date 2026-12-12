"""Tests for the dataset registry and the MORRISON-1 loader, on tiny made-up files."""

import pandas as pd
import pytest

from causal_target_to_patient.patient.datasets import morrison1
from causal_target_to_patient.registry import dataset_dir

REGISTRY = """morrison1:
  source: github
  accession: MORRISON-1-public
  data_dirs:
    clinical: Clinical
    rna_seq: RNASeq
    rna_seq_data: RNASeq/data
    wes: WES
"""


@pytest.fixture
def data_root(tmp_path):
    (tmp_path / "datasets.yaml").write_text(REGISTRY)
    base = tmp_path / "github" / "MORRISON-1-public" / "downloaded"
    for sub in ("Clinical", "RNASeq/data", "WES"):
        (base / sub).mkdir(parents=True)
    pd.DataFrame({
        "subject.id": ["a", "b", "c"], "sample.tumor.type": ["cutaneous"] * 3,
        "meddra.disease.preferred.name": ["Malignant melanoma"] * 3,
        "subject.age": [50, 60, None], "subject.sex": ["male", "female", "male"],
        "treatment.regimen.name": ["PD1", "CTLA4", "PD1"], "bor": ["CR", "SD", "PR"],
        "pfs": [10.0, 2.0, 5.0], "os": [20.0, 8.0, 9.0],
        "previous.treatment": ["naive", "naive", "ctla4"], "cohort": ["067", "067", "liu"],
    }).to_csv(base / "Clinical" / morrison1.CLINICAL_FILE, sep="\t", index=False)
    pd.DataFrame({
        "sample.id": ["a-pre", "a-on", "b-pre"], "subject.id": ["a", "a", "b"],
        "timepoint.id": ["PD1-pre", "PD1-on", "CTLA4-pre"],
        "tmb": [12.0, 99.0, 3.0], "purity": [0.5, 0.4, 0.6], "ploidy": [2.0, 2.1, 3.0],
    }).to_csv(base / "WES" / morrison1.WES_FILE, sep="\t", index=False)
    pd.DataFrame({
        "sample.id": ["a-pre", "c-pre", "c-on"], "subject.id": ["a", "c", "c"],
        "timepoint.id": ["PD1-pre", "PD1-pre", "PD1-on"],
    }).to_csv(base / "RNASeq" / morrison1.RNA_FILE, sep="\t", index=False)
    pd.DataFrame({
        "sample.id": ["a-pre", "c-pre", "c-on"], "subject.id": ["a", "c", "c"],
        "response": ["CRPR"] * 3, "previous.treatment": ["naive"] * 3,
        "CD8+ Tcell infiltration": [1.5, 0.2, 9.9], "IMPRES": [3, 1, 9],
    }).to_csv(base / "RNASeq" / "data" / morrison1.SIGNATURES_FILE, sep="\t", index=False)
    return tmp_path


def test_dataset_dir_resolves_and_reports_unknowns(data_root):
    assert dataset_dir("morrison1", "wes", data_root).name == "WES"
    with pytest.raises(KeyError):
        dataset_dir("morrison1", "nope", data_root)
    with pytest.raises(KeyError):
        dataset_dir("unknown", "wes", data_root)


def test_standard_table_uses_pre_treatment_samples_only(data_root):
    t = morrison1.standard_table(data_root).set_index("subject_id")
    assert t.response.to_dict() == {"a": 1, "b": 0, "c": 1}
    assert t.randomized.to_dict() == {"a": True, "b": True, "c": False}
    assert t.loc["a", "tmb"] == 12.0           # the on-treatment 99.0 is ignored
    assert t.loc["c", "sig_IMPRES"] == 1       # the on-treatment 9 is ignored
    assert t.loc["a", "sig_CD8_Tcell_infiltration"] == 1.5
    assert t.has_wes.to_dict() == {"a": True, "b": True, "c": False}
    assert t.has_rna.to_dict() == {"a": True, "b": False, "c": True}
    assert bool(t.loc["c", "prior_anti_ctla4"])
