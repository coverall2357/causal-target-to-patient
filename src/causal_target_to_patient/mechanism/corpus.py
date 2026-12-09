"""Build the literature corpus for the curated melanoma mechanisms (M1).

For each mechanism in curated/melanoma/targets.csv, two PubMed searches, each
restricted to melanoma, with an abstract, in English, and excluding uveal,
ocular and mucosal melanoma by title:

    target  any synonym of the mechanism's target genes (from HGNC)
    drug    any of the mechanism's key drugs or drug synonyms (older, brand
            and code names, from the drug_synonyms column)

Each search keeps the top PER_QUERY PMIDs by PubMed Best Match; the total hit
count is recorded too (a measure of how well studied a mechanism is). Reviews
are kept and flagged. There is no date floor.

Synonyms are written once to curated/melanoma/synonyms.csv with a `use` column
(terms under MIN_TERM_LENGTH characters default to "no"). Later runs read that
file, so hand edits stick (switched-off terms, and rows added by hand with
kind "manual"); pass refresh_synonyms to rebuild it from HGNC.

Outputs, in the data directory:
    melanoma_corpus_queries_<stamp>    one row per search: pubmed_query, count, retrieved
    melanoma_corpus_hits_<stamp>       one row per (mechanism, query type, PMID)
    melanoma_corpus_abstracts_<stamp>  one row per PMID
"""

import os
import re
from datetime import date
from pathlib import Path

import pandas as pd
from dotenv import load_dotenv

from causal_target_to_patient.files import write_dated
from causal_target_to_patient.sources.hgnc import HgncClient
from causal_target_to_patient.sources.pubmed import PubmedClient

PER_QUERY = 150
MIN_TERM_LENGTH = 3
MELANOMA = "(melanoma[MeSH Terms] OR melanoma[tiab])"
NOT_CUTANEOUS = ("(uveal[ti] OR ocular[ti] OR choroidal[ti] OR conjunctival[ti]"
                 " OR mucosal[ti])")
LIMITS = "hasabstract[text] AND english[lang]"
SYNONYM_COLUMNS = ["symbol", "term", "kind", "use"]


def split_list(cell: str) -> list[str]:
    """'a; b (with c)' -> ['a', 'b']: semicolon list, parentheticals dropped."""
    items = [re.sub(r"\(.*?\)", "", x).strip() for x in str(cell).split(";")]
    return [x for x in items if x]


def build_synonyms(symbols: list[str], hgnc: HgncClient) -> pd.DataFrame:
    rows = []
    for symbol in symbols:
        seen = set()
        for term, kind in hgnc.terms(symbol):
            if term.lower() in seen:
                continue
            seen.add(term.lower())
            use = "yes" if len(term) >= MIN_TERM_LENGTH else "no"
            rows.append({"symbol": symbol, "term": term, "kind": kind, "use": use})
    return pd.DataFrame(rows, columns=SYNONYM_COLUMNS)


def any_of(terms: list[str]) -> str:
    """("a"[tiab] OR "b"[tiab]); double quotes inside terms are dropped."""
    quoted = [f'"{t.replace(chr(34), "")}"[tiab]' for t in dict.fromkeys(terms)]
    return "(" + " OR ".join(quoted) + ")"


def build_query(terms: list[str]) -> str:
    return f"{any_of(terms)} AND {MELANOMA} AND {LIMITS} NOT {NOT_CUTANEOUS}"


def drug_terms(mechanism) -> list[str]:
    """Key drugs plus any drug synonyms (older names, brand names, code names)."""
    extra = getattr(mechanism, "drug_synonyms", "")
    extra = "" if pd.isna(extra) else extra
    return split_list(mechanism.key_drugs) + split_list(extra)


def mechanism_queries(targets: pd.DataFrame, synonyms: pd.DataFrame) -> pd.DataFrame:
    """One row per (mechanism, query type) with its PubMed query string."""
    usable = synonyms[synonyms.use.str.lower() == "yes"]
    rows = []
    for m in targets.itertuples():
        symbols = split_list(m.targets)
        terms = usable.loc[usable.symbol.isin(symbols), "term"].tolist()
        rows.append({"mechanism": m.mechanism, "query_type": "target",
                     "pubmed_query": build_query(terms)})
        rows.append({"mechanism": m.mechanism, "query_type": "drug",
                     "pubmed_query": build_query(drug_terms(m))})
    return pd.DataFrame(rows)


def first_year(text) -> float:
    match = re.search(r"\d{4}", str(text or ""))
    return float(match.group()) if match else float("nan")


def build_melanoma_corpus(data_dir: Path, curated_dir: Path,
                          refresh_synonyms: bool = False) -> str:
    """Search, fetch and write the corpus tables. Returns the date stamp."""
    data_dir, curated_dir = Path(data_dir), Path(curated_dir)
    stamp = date.today().strftime("%Y%m%d")
    targets = pd.read_csv(curated_dir / "targets.csv")

    synonyms_path = curated_dir / "synonyms.csv"
    if refresh_synonyms or not synonyms_path.exists():
        symbols = sorted({s for cell in targets.targets for s in split_list(cell)})
        hgnc = HgncClient(data_dir / "hgnc_cache.json")
        try:
            synonyms = build_synonyms(symbols, hgnc)
        finally:
            hgnc.save()
        synonyms.to_csv(synonyms_path, index=False)
        print(f"Wrote {synonyms_path} ({len(synonyms)} terms for {len(symbols)} genes)")
    synonyms = pd.read_csv(synonyms_path, dtype=str).fillna("")
    print(f"Synonyms in use: {(synonyms.use.str.lower() == 'yes').sum()} of {len(synonyms)}")

    load_dotenv()
    pubmed = PubmedClient(data_dir / "pubmed_cache.json", os.getenv("NCBI_API_KEY"))
    queries = mechanism_queries(targets, synonyms)
    queries[["count", "retrieved"]] = 0
    queries["warnings"] = ""
    hits = []
    try:
        for i, q in queries.iterrows():
            result = pubmed.search(q.pubmed_query, PER_QUERY)
            queries.loc[i, ["count", "retrieved"]] = result["count"], len(result["pmids"])
            queries.loc[i, "warnings"] = "; ".join(result["warnings"])
            hits += [{"mechanism": q.mechanism, "query_type": q.query_type,
                      "pmid": p, "rank": r + 1} for r, p in enumerate(result["pmids"])]
        hits = pd.DataFrame(hits)
        records = pubmed.abstracts(hits.pmid.unique().tolist())
    finally:
        pubmed.save()

    abstracts = pd.DataFrame([{
        "pmid": r["pmid"], "title": r["title"], "abstract": r["abstract"],
        "journal": r["journal"], "year": first_year(r["year"]),
        "publication_types": "; ".join(r["publication_types"]),
        "mesh_terms": "; ".join(r.get("mesh_terms", [])),
        "is_review": any("Review" in t for t in r["publication_types"]),
    } for r in records.values()])
    queries[["count", "retrieved"]] = queries[["count", "retrieved"]].astype(int)

    for df, prefix in ((queries, "melanoma_corpus_queries"),
                       (hits, "melanoma_corpus_hits"),
                       (abstracts, "melanoma_corpus_abstracts")):
        print("Wrote", write_dated(df, data_dir, prefix, stamp))

    summary = queries.pivot(index="mechanism", columns="query_type",
                            values="count").astype(int)
    summary["unique_pmids"] = hits.groupby("mechanism").pmid.nunique()
    print(f"\nPubMed hit counts (top {PER_QUERY} kept per query):")
    print(summary.sort_values("target", ascending=False).to_string())
    print(f"\nAbstracts: {len(abstracts)} unique PMIDs, "
          f"{int(abstracts.is_review.sum())} reviews, "
          f"years {abstracts.year.min():.0f}-{abstracts.year.max():.0f}, "
          f"{len(set(hits.pmid) - set(abstracts.pmid))} PMIDs without a record")
    warned = queries[queries.warnings != ""]
    if len(warned):
        print("\nPhrases PubMed ignored or didn't find:")
        for q in warned.itertuples():
            print(f"  {q.mechanism} ({q.query_type}): {q.warnings}")
    return stamp
