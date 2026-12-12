"""Loaders that map each dataset onto one standard patient table.

Standard columns: subject_id, cohort, treatment, response (1 = CR or PR,
0 = SD or PD), plus baseline covariates. Covariates are measured before
treatment only, since effect modifiers must not be affected by treatment.
"""
