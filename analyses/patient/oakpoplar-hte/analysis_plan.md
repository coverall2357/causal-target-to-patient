# Analysis plan: OAK and POPLAR HTE

Draft 1, 2026-12-11 (written for MORRISON-1; adapted when the
analysis moved to OAK and POPLAR). Each stage is explored in the notebook first; once settled,
its code moves into `workflow.py` (specific to this analysis) or
`src/causal_target_to_patient/patient/` (reusable), with outputs saved to
`causal-data/analyses/patient/oakpoplar-hte/`.

## 0. Question

Pin down the estimand before touching the data:
- **Population:** which patients (e.g. OAK, all randomized patients).
- **Treatment contrast:** which arms are compared.
- **Outcome and scale:** e.g. response, as a difference in response rates.
- **Candidate effect modifiers:** a short list, named in advance.

Writing these down first is what separates a test from a fishing trip.

## 1. Pre-processing

- **Analysis population:** how the trial populations narrow to the analysis set, recorded as a flow table.
- **Balance check (Table 1):** randomization balances the full trial, not necessarily the biopsy subset.
- **Missingness:** who lacks molecular data, and whether that relates to arm or outcome (if so, the biopsy subset is a biased sample).
- **Covariates:** pre-treatment only; sensible transforms (e.g. log TMB); the 28 correlated signatures cut to a few chosen in advance.
- **Treatment assignment probabilities:** known from the randomization, used directly rather than estimated.

## 2. Analysis

- **Average effect first,** with a confidence interval; every heterogeneity claim is read against it.
- **Simple baseline:** a model with treatment x modifier interactions for the pre-named modifiers.
- **Flexible estimates:** a causal forest and a doubly robust learner, with cross-fitting.
- **Simulation check:** the same pipeline on simulated data of the same size with a known effect, to show what this sample size can and cannot detect.

## 3. Post-processing (validation)

- **Is there heterogeneity at all?** Calibration test and RATE on held-out folds.
- **If yes, where?** Effects by groups of predicted benefit, with honest intervals.
- **Is anyone harmed?** Any group whose effect is plausibly negative.
- **Stability:** different seeds and learners; does the conclusion survive?

## 4. Reporting

- Estimand, population flow and Table 1.
- Average effect.
- Heterogeneity evidence: calibration, RATE, TOC plot, distribution of individual effect estimates.
- Limitations: sample size, biopsy selection, response as the outcome.
- A one-sentence conclusion with its strength stated (e.g. "no reliable heterogeneity detected at this sample size", or "candidate modifier X, to be tested in Y"), which can go back into the mechanism knowledge base as an effect-modifier claim.
