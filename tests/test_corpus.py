"""Tests for corpus query building, without network access."""

import pandas as pd

from causal_target_to_patient.mechanism.corpus import (
    build_query, build_synonyms, mechanism_queries, split_list)


class FakeHgnc:
    def terms(self, symbol):
        return {"PDCD1": [("PDCD1", "approved_symbol"),
                          ("programmed cell death 1", "approved_name"),
                          ("PD-1", "alias_symbol"), ("pd-1", "prev_symbol"),
                          ("PD", "alias_symbol")]}[symbol]


def test_split_list_drops_parentheticals():
    assert split_list("relatlimab (with nivolumab); x") == ["relatlimab", "x"]


def test_synonyms_dedupe_and_short_terms_off():
    syn = build_synonyms(["PDCD1"], FakeHgnc())
    assert syn.term.tolist() == ["PDCD1", "programmed cell death 1", "PD-1", "PD"]
    assert syn.set_index("term").use.to_dict()["PD"] == "no"


def test_queries_use_only_accepted_synonyms():
    targets = pd.DataFrame({"mechanism": ["PD-1 blockade"], "targets": ["PDCD1"],
                            "key_drugs": ["nivolumab; pembrolizumab"]})
    syn = build_synonyms(["PDCD1"], FakeHgnc())
    q = mechanism_queries(targets, syn).set_index("query_type").pubmed_query
    assert '"PD-1"[tiab]' in q["target"] and '"PD"[tiab]' not in q["target"]
    assert q["drug"].startswith('("nivolumab"[tiab] OR "pembrolizumab"[tiab]) AND')
    assert "NOT (uveal[ti]" in build_query(["x"])


def test_drug_query_includes_drug_synonyms():
    targets = pd.DataFrame({"mechanism": ["TLR9 agonism"], "targets": ["PDCD1"],
                            "key_drugs": ["tilsotolimod"], "drug_synonyms": ["IMO-2125"]})
    q = mechanism_queries(targets, build_synonyms(["PDCD1"], FakeHgnc()))
    assert '"IMO-2125"[tiab]' in q.set_index("query_type").pubmed_query["drug"]
