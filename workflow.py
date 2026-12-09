"""The mechanism knowledge base workflow, step by step (MVP: cutaneous melanoma).

Intermediate outputs are dated parquet files in the data directory, outside the
repository. Steps are added here as they are built.

    1. targets   Open Targets (+ ChEMBL cross-check) -> melanoma targets with a
                 proposed outcome (success, failure, unresolved) and a review
                 sheet; decisions are recorded by hand in curated/melanoma/
    2. corpus    PubMed abstracts for each curated mechanism (target-synonym and
                 drug-name searches, top 150 each); synonyms from HGNC are
                 saved to curated/melanoma/synonyms.csv for review

Steps 1 and 2 query public APIs (Open Targets, ChEMBL, HGNC, PubMed);
responses are cached in the data directory.

Usage:
    python workflow.py                      # run all steps
    python workflow.py --from corpus
    python workflow.py --from corpus --refresh-synonyms
"""

import argparse
from pathlib import Path

from causal_target_to_patient.mechanism.corpus import build_melanoma_corpus
from causal_target_to_patient.mechanism.targets import draft_melanoma_targets

REPO_ROOT = Path(__file__).resolve().parent
CURATED_DIR = REPO_ROOT / "curated" / "melanoma"
STEPS = ("targets", "corpus")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-dir", type=Path,
                        default=REPO_ROOT.parent / "causal-data" / "mechanism",
                        help="where intermediate outputs live (default: %(default)s)")
    parser.add_argument("--from", dest="start", choices=STEPS, default=STEPS[0],
                        help="first step to run")
    parser.add_argument("--disease-id", help="override the melanoma root disease id")
    parser.add_argument("--force", action="store_true",
                        help="overwrite today's review sheet")
    parser.add_argument("--refresh-synonyms", action="store_true",
                        help="rebuild curated/melanoma/synonyms.csv from HGNC")
    args = parser.parse_args()

    def runs(step):
        return STEPS.index(step) >= STEPS.index(args.start)

    if runs("targets"):
        print("\n=== 1. targets ".ljust(60, "="))
        draft_melanoma_targets(args.data_dir, args.disease_id, args.force)

    if runs("corpus"):
        print("\n=== 2. corpus ".ljust(60, "="))
        build_melanoma_corpus(args.data_dir, CURATED_DIR, args.refresh_synonyms)


if __name__ == "__main__":
    main()
