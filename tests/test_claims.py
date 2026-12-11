"""Tests for claim extraction helpers, without network access."""

import json
from types import SimpleNamespace

import pandas as pd

from causal_target_to_patient.mechanism.claims import (
    CLAIM_FIELDS, CLAIMS_SCHEMA, claim_rows, claim_text, evidence_tier,
    extract_claims, model_tag, pilot_sample, quote_verified)

TRIAL = {
    "a": "epacadostat", "a_to_b": "no_effect", "a_to_b_basis": "causal",
    "b": "progression-free survival", "b_to_c": None, "b_to_c_basis": None, "c": None,
    "context": "added to pembrolizumab vs pembrolizumab alone; phase 3",
    "system": "human_trial", "background": False,
    "quote": "Epacadostat plus pembrolizumab did not improve progression-free survival.",
}
CHAIN = {
    "a": "compound 1d", "a_to_b": "decreases", "a_to_b_basis": "causal",
    "b": "RAF1 kinase activity", "b_to_c": "increases", "b_to_c_basis": "associational",
    "c": "melanoma cell proliferation", "context": "", "system": "cell_line",
    "background": False, "quote": "x",
}
RECORD = {"title": "ECHO-301", "is_review": False, "year": 2019.0,
          "abstract": "Background text.  Epacadostat plus pembrolizumab did not "
                      "improve\nprogression-free survival. More text."}


def test_claim_text_one_and_two_arrows():
    assert claim_text(TRIAL) == (
        "epacadostat has no effect on progression-free survival [causal] "
        "[added to pembrolizumab vs pembrolizumab alone; phase 3]")
    assert claim_text(CHAIN) == (
        "compound 1d decreases RAF1 kinase activity [causal], which increases "
        "melanoma cell proliferation [associational]")


def test_tiers():
    assert evidence_tier("human_trial") == 1
    assert evidence_tier("cell_line") == 4
    assert evidence_tier("unknown") == 5


def test_quote_verified_tolerates_whitespace_only():
    assert quote_verified(TRIAL["quote"], RECORD["title"], RECORD["abstract"])
    assert not quote_verified("Epacadostat improved survival.", RECORD["title"],
                              RECORD["abstract"])
    assert not quote_verified("", "t", "a")


def test_claim_rows_add_computed_fields():
    (row,) = claim_rows("29", RECORD, {"claims": [TRIAL]}, "claude-sonnet-5-5")
    assert row["claim_id"] == "29-1" and row["quote_verified"]
    assert row["evidence_tier"] == 1 and row["secondary"] is False
    assert row["causal_from_observational"] is False
    assert row["provisional"] is True  # the test record never mentions melanoma
    (melanoma,) = claim_rows("29", {**RECORD, "title": "ECHO-301 in melanoma"},
                             {"claims": [TRIAL]}, "m")
    assert melanoma["provisional"] is False
    assert all(f in row for f in CLAIM_FIELDS)
    observational = {**TRIAL, "system": "human_observational", "background": True}
    (flagged,) = claim_rows("29", RECORD, {"claims": [observational]}, "m")
    assert flagged["causal_from_observational"] and flagged["secondary"]


def test_schema_requires_every_field():
    item = CLAIMS_SCHEMA["properties"]["claims"]["items"]
    assert set(item["required"]) == set(item["properties"])
    assert item["additionalProperties"] is False


def test_pilot_sample_covers_every_mechanism_once_per_pmid():
    rows = [{"mechanism": f"m{m}", "query_type": t, "pmid": f"{m}{t[0]}{i}", "rank": i}
            for m in range(16) for t in ("drug", "target") for i in range(10)]
    hits = pd.DataFrame(rows)
    sample = pilot_sample(hits)
    assert len(sample) == 50 and len(set(sample)) == 50
    covered = hits[hits.pmid.isin(sample)].groupby("mechanism").pmid.nunique()
    assert (covered >= 3).all() and len(covered) == 16
    assert sample == pilot_sample(hits)  # deterministic


def test_extract_claims_parses_structured_output():
    response = SimpleNamespace(
        content=[SimpleNamespace(type="text", text=json.dumps({"claims": [CHAIN]}))],
        stop_reason="end_turn", usage=SimpleNamespace(input_tokens=500, output_tokens=200))
    client = SimpleNamespace(messages=SimpleNamespace(create=lambda **kw: response))
    answer = extract_claims(client, "t", "a", "claude-sonnet-5-5")
    assert answer["claims"][0]["c"] == "melanoma cell proliferation"


def test_model_tag():
    assert model_tag("claude-haiku-5-5") == "haiku"
