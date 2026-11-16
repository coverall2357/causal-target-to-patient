"""Finding, reading and writing dated data files.

Intermediate outputs are written as <prefix>_YYYYMMDD.parquet, where the stamp
is the date of the AACT pull they derive from. Older runs wrote
<prefix>_YYYYMMDD.csv; both are recognised, and parquet wins when a stamp has
both. Anything else with the same prefix, such as a backup
(<prefix>_YYYYMMDD_before_x.csv), is ignored, so a stray copy can't be mistaken
for data.
"""

import re
from pathlib import Path

import pandas as pd

EXTENSIONS = (".parquet", ".csv")  # preference order within one stamp
_DATED = re.compile(r"_(\d{8})\.(?:parquet|csv)$")


def _dated_files(data_dir: Path, prefix: str) -> list[Path]:
    exact = re.compile(re.escape(prefix) + r"_\d{8}\.(?:parquet|csv)")
    return [p for p in Path(data_dir).glob(f"{prefix}_*")
            if exact.fullmatch(p.name)]


def latest_dated(data_dir: Path, prefix: str) -> Path:
    """Newest <prefix>_YYYYMMDD file in data_dir (parquet before csv)."""
    files = _dated_files(data_dir, prefix)
    if not files:
        raise FileNotFoundError(f"No {prefix}_YYYYMMDD.parquet or .csv in {data_dir}")
    return max(files, key=lambda p: (stamp_of(p), -EXTENSIONS.index(p.suffix)))


def stamp_of(path: Path) -> str:
    """The YYYYMMDD stamp of a dated file."""
    match = _DATED.search(Path(path).name)
    if not match:
        raise ValueError(f"Not a dated file: {path}")
    return match.group(1)


def dated_path(data_dir: Path, prefix: str, stamp: str) -> Path:
    """The existing <prefix>_<stamp> file, parquet before csv."""
    for ext in EXTENSIONS:
        path = Path(data_dir) / f"{prefix}_{stamp}{ext}"
        if path.exists():
            return path
    raise FileNotFoundError(f"{prefix}_{stamp}.parquet (or .csv) is missing "
                            f"from {data_dir}; rerun the workflow for {stamp}")


def read_dated(data_dir: Path, prefix: str, stamp: str | None = None,
               **kwargs) -> pd.DataFrame:
    """Read <prefix>_<stamp> (the latest stamp if none is given).

    Keyword arguments go to the reader; `columns` works for both formats.
    """
    path = (latest_dated(data_dir, prefix) if stamp is None
            else dated_path(data_dir, prefix, stamp))
    if path.suffix == ".parquet":
        return pd.read_parquet(path, **kwargs)
    if "columns" in kwargs:
        kwargs["usecols"] = kwargs.pop("columns")
    return pd.read_csv(path, **kwargs)


def write_dated(df: pd.DataFrame, data_dir: Path, prefix: str, stamp: str) -> Path:
    """Write df as <prefix>_<stamp>.parquet and return the path."""
    path = Path(data_dir) / f"{prefix}_{stamp}.parquet"
    df.to_parquet(path, index=False)
    return path
