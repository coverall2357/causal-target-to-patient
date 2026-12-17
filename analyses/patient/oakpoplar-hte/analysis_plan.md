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

**Decisions so far:**
- **Treatment contrast:** atezolizumab vs docetaxel (the only one available).
- **Trials:** OAK (850 patients) for discovery, POPLAR (287) for validation.
  OAK gives the main analysis its power and is the only trial with PD-L1, so
  any PD-L1 finding cannot be validated in POPLAR. (Decided 2026-12-11.)
- **Two models** (decided 2026-12-11):
  1. a *portable* model using only covariates both trials share (clinical
     variables and blood TMB), trained on OAK and validated in POPLAR;
  2. a *full OAK* model that adds PD-L1, validated within OAK only
     (cross-fitting, calibration, RATE on held-out folds).
  Comparing them shows how much PD-L1 adds beyond the shared covariates.
  POPLAR's PD-L1 was measured in the trial but is not in the released table;
  getting it would mean redoing the POPLAR analysis inside Vivli (Roche's
  terms forbid linking Vivli data to the public table). Revisit only if PD-L1
  turns out to carry most of the heterogeneity.
- **Outcome and scale** (decided 2026-12-11): overall survival, the trials'
  primary endpoint, on an absolute scale.
  - Main: difference in restricted mean survival time (RMST) up to a horizon.
  - Secondary: difference in 12-month survival.
  - Exploratory: objective response (CR or PR), in everyone randomized; NE
    and blank count as non-responders, as in the trials' own reporting
    (decided 2026-12-16).
  - The horizon is chosen from OAK's survival curves and follow-up (first
    notebook step): long enough to capture the difference, short enough that
    many patients are still followed in both arms.
  - OS includes the effect of later treatment (many docetaxel patients later
    received immunotherapy), so the contrast is "atezolizumab first vs
    docetaxel first".
- **Candidate effect modifiers** (decided 2026-12-16), named before looking at
  any outcome-by-covariate results:
  - Primary: PD-L1 (full OAK model only), blood TMB, EGFR mutation.
  - Secondary: smoking history, histology (squamous vs non-squamous), and a
    combined prognosis score built from ECOG, tumor burden and number of
    metastatic sites.
  - Left out: KRAS (missing for 588 of 850 in OAK) and ALK (only 2 positive).
  - Every other column is used as a covariate for adjustment, not as a named
    modifier; anything found there is reported as exploratory.

## 1. Pre-processing

- **Analysis population:** how the trial populations narrow to the analysis set, recorded as a flow table.
- **Balance check (Table 1):** randomization balances the full trial, not necessarily the biopsy subset.
- **Missingness:** who lacks molecular data, and whether that relates to arm or outcome (if so, the biopsy subset is a biased sample).
  - Already seen: a usable response is missing for 30 atezolizumab and 74 docetaxel patients in OAK (blank or NE), and for 10 vs 22 in POPLAR, so response is analysed in everyone randomized rather than only the evaluable.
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

## Tools

- **Plots:** matplotlib, with the shared style and plot functions in `patient/plotting.py` (decided 2026-12-16), so every analysis looks the same and a different package would only mean changing that file.
- **Balance and selection checks:** `patient/balance.py`, one function for both "arm vs arm" and "has the measurement vs not".
- **Heterogeneity models:** EconML for forests and doubly robust learners; grf (causal survival forest) called from Python through rpy2 for the survival outcome.
