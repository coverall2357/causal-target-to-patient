# Cold storage: the RA trial ladder

The earlier focus of this repository: a ladder of standalone results on rheumatoid
arthritis trials (what was tried, what worked, why, who responds, who to enrol).
Rung 1, the RA trial-to-target map, was published and still lives in
[`data/`](../../data/).

The files here are kept for reference and are not runnable from this location:
their imports and paths point at the layout they were written for. To run them,
check out the tag that preserves that layout:

```bash
git checkout ladder-v1
```

Contents: the workflow (`workflow.py`) and its steps, the RA-specific package
modules, scripts, curated inputs with provenance (`curated/trials/`), curation
logs (`docs/curation/`), labelling rules (`docs/labelling.md`), and their tests.
The general infrastructure (AACT, ChEMBL and PubMed clients, dated-file helpers,
LLM extraction with quote verification, review sheets) stayed in `src/` and is
reused by the current work.
