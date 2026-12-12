"""Find dataset folders through the shared registry, causal-data/datasets.yaml.

Each entry names a source, an accession and its data folders:

    morrison1:
      source: github
      accession: MORRISON-1-public
      data_dirs:
        clinical: Clinical

and the files live at <data_root>/<source>/<accession>/downloaded/<data_dir>.
"""

from pathlib import Path

import yaml

DEFAULT_DATA_ROOT = Path(__file__).resolve().parents[2].parent / "causal-data"


def dataset_dir(key: str, data_dir: str, data_root: Path = DEFAULT_DATA_ROOT) -> Path:
    """The folder for one data_dir of a registered dataset; raises if it's missing."""
    data_root = Path(data_root)
    registry = yaml.safe_load((data_root / "datasets.yaml").read_text())
    if key not in registry:
        raise KeyError(f"{key!r} is not in {data_root / 'datasets.yaml'}")
    entry = registry[key]
    if data_dir not in entry["data_dirs"]:
        raise KeyError(f"{key!r} has no data_dir {data_dir!r}; "
                       f"known: {sorted(entry['data_dirs'])}")
    path = (data_root / entry["source"] / entry["accession"] / "downloaded"
            / entry["data_dirs"][data_dir])
    if not path.exists():
        raise FileNotFoundError(path)
    return path
