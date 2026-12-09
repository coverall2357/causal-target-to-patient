import math

import pandas as pd

from causal_target_to_patient.mechanism.targets import (
    drug_outcomes,
    flatten,
    is_efficacy_stop,
    is_ongoing,
    scope_diseases,
    stage_rank,
    target_outcomes,
)


def test_stage_rank():
    assert stage_rank("APPROVAL") == 4
    assert stage_rank("PHASE_3") == 3
    assert stage_rank("Phase 2/Phase 3") == 2.5
    assert stage_rank("PHASE_1_2") == 1.5
    assert stage_rank("EARLY_PHASE_1") == 0.5
    assert stage_rank("PRECLINICAL") == 0
    assert math.isnan(stage_rank("UNKNOWN"))
    assert math.isnan(stage_rank(None))


def test_stop_and_status_rules():
    assert is_efficacy_stop(["Negative"])
    assert is_efficacy_stop(["Business_Administrative", "Insufficient_Efficacy"])
    assert not is_efficacy_stop(["Safety_Sideeffects", "Insufficient_Enrollment"])
    assert not is_efficacy_stop([])
    assert is_ongoing("RECRUITING") and is_ongoing("Active, not recruiting")
    assert not is_ongoing("TERMINATED") and not is_ongoing(None)


def test_scope_excludes_non_cutaneous_subtrees():
    tree = [{"id": "M", "name": "melanoma", "parent": None},
            {"id": "C", "name": "cutaneous melanoma", "parent": "M"},
            {"id": "U", "name": "uveal melanoma", "parent": "M"},
            {"id": "U2", "name": "choroid melanoma", "parent": "U"},
            {"id": "U3", "name": "metastatic melanoma of the eye x", "parent": "U"}]
    s = scope_diseases(tree).set_index("id").included
    assert s["M"] and s["C"]
    assert not s["U"] and not s["U2"] and not s["U3"]


def _report(rid, drugs, stage, status, cats=()):
    return {"id": rid, "source": "ct.gov", "url": None, "title": "melanoma trial",
            "clinicalStage": stage, "trialPhase": stage, "trialOverallStatus": status,
            "trialStartDate": None, "trialWhyStopped": None,
            "trialStopReasonCategories": list(cats),
            "drugs": [{"drugFromSource": d, "drug": {"id": d, "name": d}} for d in drugs]}


def _row(drug, stage, targets, reports):
    return {"maxClinicalStage": stage,
            "drug": {"id": drug, "name": drug.lower(), "drugType": "x",
                     "mechanismsOfAction": {"rows": [{"actionType": "INHIBITOR",
                                                      "mechanismOfAction": "",
                                                      "targets": [{"id": t, "approvedSymbol": t}
                                                                  for t in targets]}]}},
            "clinicalReports": reports}


def test_combination_failure_attributed_to_unapproved_drug():
    combo = _report("NCT1", ["PEMBRO", "EPACA"], "PHASE_3", "TERMINATED", ["Negative"])
    candidates = {"M": {"count": 3, "rows": [
        _row("PEMBRO", "APPROVAL", ["PDCD1"], [combo]),
        _row("EPACA", "PHASE_3", ["IDO1"], [combo]),
        _row("NEWDRUG", "PHASE_3", ["TIGIT"],
             [_report("NCT2", ["NEWDRUG"], "PHASE_3", "RECRUITING")]),
    ]}}
    drugs, pairs, reports = flatten(candidates)
    status = drug_outcomes(drugs, reports).set_index("drug_id")
    assert status.loc["PEMBRO", "outcome"] == "approved"
    assert status.loc["EPACA", "outcome"] == "failed"
    assert status.loc["EPACA", "combination_failure"]
    assert status.loc["NEWDRUG", "outcome"] == "unresolved"
    assert status.loc["NEWDRUG", "basis"] == "phase 3 ongoing"

    targets = target_outcomes(status.reset_index(), pairs).set_index("symbol")
    assert targets.loc["PDCD1", "outcome"] == "success"
    assert targets.loc["IDO1", "outcome"] == "failure"
    assert targets.loc["TIGIT", "outcome"] == "unresolved"


def test_phase3_without_approval_and_success_wins():
    candidates = {"M": {"count": 2, "rows": [
        _row("OLD", "PHASE_3", ["T1"], [_report("NCT3", ["OLD"], "PHASE_3", "COMPLETED")]),
        _row("GOOD", "APPROVAL", ["T1"], []),
    ]}}
    drugs, pairs, reports = flatten(candidates)
    status = drug_outcomes(drugs, reports)
    assert status.set_index("drug_id").loc["OLD", "basis"] == "reached phase 3 without approval"
    t = target_outcomes(status, pairs).set_index("symbol").loc["T1"]
    assert t.outcome == "success" and t.failed_drugs == "old"
