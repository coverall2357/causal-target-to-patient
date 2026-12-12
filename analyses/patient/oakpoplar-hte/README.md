# OAK and POPLAR: heterogeneous treatment effects of atezolizumab vs docetaxel

**Status:** data in hand; question (stage 0) not yet settled.

## Data

Patient-level data from two randomized trials of atezolizumab (anti-PD-L1)
vs docetaxel in previously treated advanced non-small-cell lung cancer,
released as Supplementary Table 8 of Gandara et al., *Nat Med* 2018
(doi:10.1038/s41591-018-0134-3). Raw file in `causal-data` (registry key
`oakpoplar`), not in this repository.

| Trial | Design | Patients | Blood TMB evaluable | PD-L1 |
|---|---|---|---|---|
| POPLAR | phase 2, randomized 1:1 | 287 (atezolizumab 144, docetaxel 143) | 211 | no |
| OAK | phase 3, randomized 1:1 | 850 (425 per arm; primary analysis population) | 642 | yes (TC/IC categories) |

**Outcomes:** overall survival (the trials' primary endpoint) and
progression-free survival, both with censoring indicators; best confirmed
overall response.

**Baseline covariates:** age, sex, race, histology, ECOG performance status,
prior therapies, smoking history, baseline tumor size (sum of longest
diameters), number of metastatic sites, KRAS/EGFR/ALK status (partly missing),
blood TMB and maximum somatic allele frequency (biomarker-evaluable subset),
PD-L1 (OAK only).

POPLAR and OAK compare the same treatments, so one can serve for discovery and
the other for validation.

## Question

To decide (see `analysis_plan.md`, stage 0).

## Software

Python harness (EconML for HTE estimators); the causal survival forest comes
from the R package `grf`, called through `rpy2`. R and `grf` come from the
conda environment (`r-base` from conda-forge; `grf` from CRAN on Apple
Silicon), not from pip.

## Layout

- `analysis_plan.md`: the plan, stage by stage
- `workflow.py`: this analysis's steps (to come)
- `notebooks/`: exploration
- `tests/`: tests specific to this analysis
- `writeup.md`: results (to come)

Intermediate outputs go to `causal-data/analyses/patient/oakpoplar-hte/`.
