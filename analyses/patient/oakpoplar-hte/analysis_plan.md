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
  Comparing them shows how much PD-L1 adds beyond the shared covariates; the
  comparison is made on the same patients, those with both blood TMB and
  PD-L1 (decided 2026-12-17, see "Exploratory looks so far").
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
  - **Horizon: 18 months** (decided 2026-12-17; reasoning below).
  - OS includes the effect of later treatment (many docetaxel patients later
    received immunotherapy), so the contrast is "atezolizumab first vs
    docetaxel first".
- **How the 18-month horizon was chosen** (2026-12-17):
  - *Rule:* the latest 3-month mark at which at least 20% of patients in each
    OAK arm are still under follow-up. The rule uses only follow-up counts,
    never an effect estimate.
  - *Numbers at risk in OAK* (atezolizumab / docetaxel, of 425 each):
    12 months 218 / 151 (51% / 36%); 15 months 188 / 123 (44% / 29%);
    18 months 157 / 98 (37% / 23%); 21 months 74 / 51 (17% / 12%);
    24 months 28 / 16 (7% / 4%). The rule gives 18 months.
  - *Why not longer:* the number at risk falls steeply between 18 and 21
    months (many patients were censored at the data cut-off), and beyond that
    the heterogeneity models would lean on a few patients carrying large
    censoring weights. At 24 months only 16 docetaxel patients remain.
  - *POPLAR:* the same horizon works there. At 18 months 50 of 144
    (atezolizumab) and 29 of 143 (docetaxel) patients are still followed,
    which is 35% and 20%.
  - *Why not shorter:* a short horizon averages over the first months, when
    immunotherapy typically shows no benefit yet (a known pattern, not
    something taken from our curves) and would understate the effect. This was
    a supporting argument, not the basis of the choice; the rule above decides.
  - *What we had seen before choosing:* the overall survival curves by arm in
    OAK; the overall hazard ratios (OAK overall survival 0.73 (0.62, 0.86),
    matching the published 0.73 (0.62, 0.87), used to check the loader; OAK
    progression-free survival 0.94 (0.81, 1.08); POPLAR overall survival
    0.68 (0.51, 0.89)); and the numbers at risk.
  - *What we had not seen:* RMST differences at any horizon; survival or
    treatment effects within any named modifier (PD-L1, blood TMB, EGFR,
    smoking, histology, the prognosis score); survival split by blood TMB
    availability; any individual-level estimate. Nothing seen could have
    tuned the horizon to the heterogeneity results.
  - *Commitments:* RMST differences are not computed at several horizons in
    order to pick one. Sensitivity analyses at 12 and 21 months are reported
    whatever they show. The survival split by blood TMB availability is not
    one of the named modifiers and will be labeled exploratory when run.
  - *Open item:* the POPLAR hazard ratio (0.68) differs from the 0.73
    (0.53, 0.99) in the original POPLAR report. Likely a different data
    cut-off or Cox setup, but unverified; check before POPLAR is used as the
    validation set.
- **Candidate effect modifiers** (decided 2026-12-16), named before looking at
  any outcome-by-covariate results:
  - Primary: PD-L1 (full OAK model only), blood TMB, EGFR mutation.
  - Secondary: smoking history, histology (squamous vs non-squamous), and a
    combined prognosis score built from ECOG, tumor burden and number of
    metastatic sites.
  - Left out: KRAS (missing for 588 of 850 in OAK) and ALK (only 2 positive).
  - Every other column is used as a covariate for adjustment, not as a named
    modifier; anything found there is reported as exploratory.
- **Modifier definitions** (2026-12-17), fixed before looking at any effect
  within a modifier:
  - *PD-L1 (OAK only):* high (TC3 or IC3) vs not. Secondary coding: any
    expression (TC1/2/3 or IC1/2/3) vs none. Patients with an unknown category
    are excluded from this modifier's analysis, and the count is shown.
  - *Blood TMB:* main coding continuous on a log scale, log(1 + bTMB), only
    patients with a value. Binary coding at the published cut-point of 16,
    never a cut-point chosen from our data. *Confirmed 2026-12-17.* The cut-point of 16 was defined in POPLAR and
    validated in OAK in the original paper, so POPLAR is not an independent
    test of the binary coding; the continuous coding is the main one to
    validate in POPLAR.
  - *EGFR:* positive vs negative; patients not tested are excluded and the
    count is shown. With few positives (85 in OAK) power is low, stated in
    advance.
  - *Smoking (secondary):* never vs ever (current or former).
  - *Histology (secondary):* squamous vs non-squamous.
  - *Prognosis score (secondary), baseline-risk model:* a Cox model of overall
    survival in the docetaxel arm only, using ECOG (0 or 1), log baseline tumor
    burden (sum of longest diameters) and number of metastatic sites. Every
    patient gets a cross-fitted predicted risk (docetaxel patients scored out
    of fold, so no one's own outcome enters their score), split into thirds.
  - *Effect measure and tests:* the RMST difference at 18 months within each
    level, with the hazard ratio reported alongside; two-sided tests. On the
    RMST scale the interaction is tested by pseudo-observation regression with
    robust standard errors (to be described when built); on the hazard scale
    by a Cox interaction, stratified where needed.
  - *Patient-level RMST outcome (decided 2026-12-17):* pseudo-observations
    computed once on the pooled sample (all patients in the trial, both arms),
    at the 18-month horizon. First check before use: the average of the
    pseudo-observations within each arm must agree with the arm RMSTs from the
    Kaplan-Meier fits (11.85 and 10.39 months in OAK) to within about 0.1
    months. If it does not, switch to within-arm computation and record why.
    *Result (OAK):* 11.87 and 10.42 months, so the check passed and the pooled
    computation stands.
  - *Multiplicity:* the three primary modifiers (PD-L1, blood TMB, EGFR) form
    the confirmatory family, with a Holm correction at 0.05; the three
    secondary modifiers are reported with ordinary 95% intervals and labeled
    secondary. Anything outside the list is exploratory.

## 1. Pre-processing

- **Analysis population:** how the trial populations narrow to the analysis set, recorded as a flow table.
- **Balance check (Table 1):** randomization balances the full trial, not necessarily the biopsy subset.
- **Missingness:** who lacks molecular data, and whether that relates to arm or outcome (if so, the biopsy subset is a biased sample).
  - Already seen: a usable response is missing for 30 atezolizumab and 74 docetaxel patients in OAK (blank or NE), and for 10 vs 22 in POPLAR, so response is analysed in everyone randomized rather than only the evaluable.
- **Covariates:** pre-treatment only; sensible transforms (e.g. log TMB); the 28 correlated signatures cut to a few chosen in advance.
- **Treatment assignment probabilities:** known from the randomization, used directly rather than estimated.

## 2. Analysis

- **Average effect first,** with a confidence interval; every heterogeneity claim is read against it.
- **Conventional analysis first** (added 2026-12-17), one step at a time, each
  added as needed and logged in the notebook:
  1. *Proportional hazards check:* Schoenfeld tests and hazard ratios by time
     window, because the curves seemed to separate late (typical of
     immunotherapy). **Done 2026-12-17, OAK overall survival:** no evidence
     against proportional hazards (Schoenfeld p = 0.44 with Kaplan-Meier time,
     0.45 with rank time). Hazard ratios by window: 0-3 months 0.85
     (0.58, 1.25); 3-6 months 0.73 (0.51, 1.04); 6-12 months 0.63
     (0.47, 0.84); 12-24 months 0.82 (0.60, 1.13); the intervals overlap each
     other and the overall 0.73. The test has limited power, so this is
     "nothing contradicts the assumption", not proof. RMST remains the main
     outcome because it is on an absolute, interpretable scale and does not
     depend on the assumption, not because the check found a violation; the
     hazard ratio and the RMST difference agree in direction.
  2. *Sensitivity analyses of the average effect:* stratified by the trial's
     design factors, adjusted for baseline covariates, and at 12 and 21 months.
  3. *Prespecified subgroup analyses:* the treatment effect within each level
     of each named modifier, the treatment-by-modifier interaction test, and a
     forest plot (this is the simple baseline below).
  4. *Continuous biomarkers* (blood TMB, and any continuous modifier): modelled
     as continuous, with splines or sliding windows, not by hunting for a
     cut-point; any cut-point comes from the literature.
  5. *Multiplicity:* the named modifiers are tested as a family; anything
     outside the list is labeled exploratory.
  6. *Replication:* the same steps in POPLAR.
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

## Exploratory looks so far

Looks at effects within subgroups that are not among the named modifiers.
They are post hoc, uncorrected for multiplicity, and do not change the named list.

- **Blood TMB availability** (seen 2026-12-17, after the horizon was set). OAK
  overall survival, atezolizumab vs docetaxel:
  - with a blood TMB value (642 patients): hazard ratio 0.66 (0.55, 0.79);
  - without a value (208 patients): hazard ratio 1.06 (0.72, 1.56);
  - Cox model with a treatment-by-availability interaction, stratified by
    availability: ratio of hazard ratios 0.62 (0.41, 0.95), p = 0.029.
  - Patients without a value have less tumor burden and survive longer on
    docetaxel, so availability is prognostic as well as possibly predictive.
    A plausible reading is that it stands in for tumor burden; that
    hypothesis is tested through the named prognosis-score modifier, not
    through this split.
  - *Consequence for the design (decided 2026-12-17):* the portable model
    trains on a group where the average benefit is larger than in OAK overall,
    so the portable and full models are compared on the same patients, those
    with both blood TMB and PD-L1, to show how much PD-L1 adds.

## Tools

- **Plots:** matplotlib, with the shared style and plot functions in `patient/plotting.py` (decided 2026-12-16), so every analysis looks the same and a different package would only mean changing that file.
- **Balance and selection checks:** `patient/balance.py`, one function for both "arm vs arm" and "has the measurement vs not".
- **Heterogeneity models:** EconML for forests and doubly robust learners; grf (causal survival forest) called from Python through rpy2 for the survival outcome.
