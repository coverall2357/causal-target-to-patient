import pandas as pd
import pytest

from causal_target_to_patient.files import (
    dated_path,
    latest_dated,
    read_dated,
    stamp_of,
    write_dated,
)


def test_latest_dated_ignores_backups_and_other_prefixes(tmp_path):
    for name in ("ra_trials_20261009.csv", "ra_trials_20261013.csv",
                 "ra_trials_20261013_before_b1.csv", "ra_trials_backup.csv",
                 "ra_trials_extra_20261099.csv", "ra_trial_contrasts_20261201.csv"):
        (tmp_path / name).write_text("x\n")
    latest = latest_dated(tmp_path, "ra_trials")
    assert latest.name == "ra_trials_20261013.csv"
    assert stamp_of(latest) == "20261013"


def test_latest_dated_prefers_newest_stamp_then_parquet(tmp_path):
    for name in ("ra_trials_20261022.csv", "ra_trials_20261022.parquet",
                 "ra_trials_20261013.parquet"):
        (tmp_path / name).write_text("x\n")
    assert latest_dated(tmp_path, "ra_trials").name == "ra_trials_20261022.parquet"
    (tmp_path / "ra_trials_20261116.csv").write_text("x\n")
    assert latest_dated(tmp_path, "ra_trials").name == "ra_trials_20261116.csv"


def test_latest_dated_errors():
    with pytest.raises(FileNotFoundError):
        latest_dated("/nonexistent", "ra_trials")
    with pytest.raises(ValueError):
        stamp_of("ra_trials_before.csv")


def test_write_and_read_dated_keep_types(tmp_path):
    df = pd.DataFrame({"nct_id": ["NCT1", "NCT2"],
                       "flag": pd.array([True, None], dtype="boolean"),
                       "n": pd.array([1, None], dtype="Int64")})
    path = write_dated(df, tmp_path, "ra_trials", "20261116")
    assert path.name == "ra_trials_20261116.parquet"
    back = read_dated(tmp_path, "ra_trials", "20261116")
    pd.testing.assert_frame_equal(back, df)
    assert read_dated(tmp_path, "ra_trials", columns=["nct_id"]).columns.tolist() == ["nct_id"]


def test_read_dated_falls_back_to_csv(tmp_path):
    (tmp_path / "ra_trials_20261022.csv").write_text("nct_id,n\nNCT1,1\n")
    assert read_dated(tmp_path, "ra_trials", "20261022", columns=["nct_id"]).nct_id.tolist() == ["NCT1"]
    with pytest.raises(FileNotFoundError):
        dated_path(tmp_path, "ra_trials", "20261023")
