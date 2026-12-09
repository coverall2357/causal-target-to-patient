"""The whole workflow, from AACT to the published trial-to-target map.

Each step reads the outputs of the steps before it for one AACT pull, identified
by its date stamp, and writes its own. Intermediate outputs are parquet files in
the data directory, outside the repository. The steps themselves are in
src/causal_target_to_patient/steps.py; the diagram is in funnel.py.

    1. pull      AACT -> the RA trial universe and its interventions
                 (minus curated/trials/excluded_trials.csv)
    2. map       interventions -> ChEMBL molecules and targets, with the curated
                 overrides; then each trial's contrast class
    3. evidence  AACT -> outcome evidence available per trial (results, papers)
    4. export    -> data/ra_trials.csv, data/ra_trial_targets.csv,
                    data/summary.json  (the published map, CC BY-SA 4.0)
    5. diagram   data/summary.json -> docs/mvp_map.svg

Steps 1 and 3 query AACT and need AACT_USER and AACT_PASSWORD in .env. Step 2
queries ChEMBL, reusing cached responses.

Usage:
    python workflow.py                     # everything, from a new AACT pull
    python workflow.py --from map          # reuse the latest pull
    python workflow.py --from export --stamp 20261022
"""

import argparse
from pathlib import Path

from causal_target_to_patient import steps
from causal_target_to_patient.files import latest_dated, stamp_of
from causal_target_to_patient.funnel import write_funnel

REPO_ROOT = Path(__file__).resolve().parent
STEPS = ("pull", "map", "evidence", "export", "diagram")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-dir", type=Path,
                        default=REPO_ROOT.parent / "causal-data" / "aact",
                        help="where intermediate outputs live (default: %(default)s)")
    parser.add_argument("--from", dest="start", choices=STEPS, default="pull",
                        help="first step to run; earlier outputs are reused")
    parser.add_argument("--stamp", help="pull to reuse, as YYYYMMDD (default: the latest)")
    args = parser.parse_args()
    data_dir = args.data_dir
    data_dir.mkdir(parents=True, exist_ok=True)

    def runs(step):
        return STEPS.index(step) >= STEPS.index(args.start)

    def header(step):
        print(f"\n=== {STEPS.index(step) + 1}. {step} ".ljust(60, "="))

    if runs("pull"):
        header("pull")
        stamp = steps.pull_trials(data_dir)
    else:
        stamp = args.stamp or stamp_of(latest_dated(data_dir, "ra_trials"))
    print(f"\nAACT pull: {stamp}")

    if runs("map"):
        header("map")
        steps.map_interventions(data_dir, stamp)
    if runs("evidence"):
        header("evidence")
        steps.check_evidence(data_dir, stamp)
    if runs("export"):
        header("export")
        steps.export_map(data_dir, stamp, REPO_ROOT / "data")
    if runs("diagram"):
        header("diagram")
        write_funnel(REPO_ROOT / "data" / "summary.json", REPO_ROOT / "docs" / "mvp_map.svg")

    print(f"\nDone. Intermediate outputs: {data_dir}/*_{stamp}.parquet")


if __name__ == "__main__":
    main()
