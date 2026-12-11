"""Extract causal and associational claims from the melanoma corpus abstracts (M2).

The model reads one abstract and answers in JSON constrained to CLAIMS_SCHEMA
(structured outputs). Each claim is a chain of one or two arrows,

    a --(increases | decreases | no_effect)--> b [--> c]

where each arrow is marked causal (the study manipulated the upstream entity
and measured the downstream one, e.g. a trial, knockout or drug treatment) or
associational (observed together, or asserted without a test). Everything
else the claim depends on (population, comparator, combination partner,
biomarker, effect estimate) goes in free-text context. Entities are kept as
written; mapping them to IDs is the normalization step.

Set by code, not the model:
- claim: a readable line, e.g. "A decreases B [causal], which increases C
  [associational] [context]"
- quote_verified: the quote appears in the title or abstract (after Unicode,
  punctuation and whitespace normalization), the guard against made-up evidence
- evidence_tier: 1 human trial, 2 human observational, 3 animal, 4 cell line,
  5 other
- secondary: the claim comes from a review, or is background the abstract
  states as already known
- causal_from_observational: an arrow is marked causal although the evidence
  is human observational data, a likely error to check
- provisional: the title and abstract never mention melanoma (PubMed matched
  the paper on another field, such as indexing or keywords), so its relevance
  rests on the full text; follow up with the full text

Answers are cached by model, prompt version and PMID, so a prompt change
reruns only what it affects. Current models don't accept sampling settings
such as temperature, so answers can vary between runs.

Pilot mode extracts from a fixed sample of PILOT_SIZE abstracts, at least
three per mechanism, saved once to melanoma_claims_pilot_pmids.csv so every
model and prompt version sees the same abstracts. It also writes a review
sheet of REVIEW_SIZE randomly chosen claims to check by hand.
"""

import json
import os
import random
from datetime import date
from pathlib import Path

import pandas as pd
from dotenv import load_dotenv

from causal_target_to_patient.files import read_dated, write_dated
from causal_target_to_patient.labelling.extract import normalise_text
from causal_target_to_patient.labelling.runs import refuse_overwrite

PROMPT_VERSION = "v3"
# v1: subject-relation-object claims with a fixed relation list.
# v2: adds approved_for and causes_adverse_event; excludes pharmacokinetics.
# v3: simplified schema: a chain of one or two signed arrows, each causal or
#     associational, with free-text context (after the v2 hand review).
DEFAULT_MODEL = "claude-sonnet-5-5"
MAX_TOKENS = 8000
PILOT_SIZE = 50
PER_MECHANISM = 3
REVIEW_SIZE = 30
SEED = 20261209

SIGNS = ("increases", "decreases", "no_effect")
BASES = ("causal", "associational")
SYSTEMS = ("human_trial", "human_observational", "animal", "cell_line", "other")
TIERS = {system: tier for tier, system in enumerate(SYSTEMS, start=1)}

_STRING_OR_NULL = {"anyOf": [{"type": "string"}, {"type": "null"}]}


def _enum(values, description, nullable=False):
    if nullable:
        return {"anyOf": [{"type": "string", "enum": list(values)}, {"type": "null"}],
                "description": description}
    return {"type": "string", "enum": list(values), "description": description}


CLAIM_SCHEMA = {
    "type": "object",
    "properties": {
        "a": {"type": "string", "description": "First entity, as written."},
        "a_to_b": _enum(SIGNS, "Effect of a on b."),
        "a_to_b_basis": _enum(BASES, "How the abstract supports the a-to-b arrow."),
        "b": {"type": "string", "description": "Second entity, as written."},
        "b_to_c": _enum(SIGNS, "Effect of b on c; null for a single arrow.", nullable=True),
        "b_to_c_basis": _enum(BASES, "How the abstract supports the b-to-c arrow; "
                              "null for a single arrow.", nullable=True),
        "c": {**_STRING_OR_NULL, "description": "Third entity; null for a single arrow."},
        "context": {"type": "string", "description": (
            "What the claim depends on, as short text: population or genotype, "
            "comparator, combination partner, biomarker, setting, trial phase, "
            "effect estimate. Empty string if none.")},
        "system": _enum(SYSTEMS, "Where the evidence for this claim comes from."),
        "background": {"type": "boolean", "description": (
            "True if the abstract states this as already known rather than as "
            "a finding of the study (or, for a review, a conclusion it draws).")},
        "quote": {"type": "string", "description": (
            "The single sentence from the title or abstract that supports the "
            "claim, copied exactly.")},
    },
    "required": ["a", "a_to_b", "a_to_b_basis", "b", "b_to_c", "b_to_c_basis", "c",
                 "context", "system", "background", "quote"],
    "additionalProperties": False,
}
CLAIMS_SCHEMA = {
    "type": "object",
    "properties": {"claims": {"type": "array", "items": CLAIM_SCHEMA}},
    "required": ["claims"],
    "additionalProperties": False,
}
CLAIM_FIELDS = tuple(CLAIM_SCHEMA["required"])

SYSTEM_PROMPT = """\
You extract causal and associational claims from one PubMed abstract about \
melanoma. Use only the title and abstract. Do not add outside knowledge.

Each claim is a chain of one or two arrows between entities (genes or \
proteins, drugs, pathways, cell types, processes, phenotypes, clinical \
outcomes):

    a --sign--> b              one arrow
    a --sign--> b --sign--> c  two arrows: a acts on b, which drives c

Each arrow has a sign (increases, decreases, no_effect) and a basis:
- causal: the study manipulated the upstream entity and measured the \
downstream one (a randomized or single-arm trial of a treatment, a drug \
treatment, knockout, knockdown or overexpression), or the abstract reports \
such a test.
- associational: the two were observed together (correlation, expression \
pattern, prognostic association), or the abstract asserts the link without \
testing it.
Mark each arrow separately: in "compound 1d inhibits RAF1, which drives \
proliferation", the first arrow can be causal and the second associational.

Rules:
- Use two arrows when the abstract states or implies a mechanism: a drug or \
gene acts on something, which in turn drives an outcome. Use one arrow \
otherwise. Never more than two.
- Group named instances under their class rather than making one claim each: \
"ipilimumab increases immune activation, which increases immune-related \
adverse events (dermatitis, colitis, thyroiditis, hypophysitis, hepatitis)".
- Clinical results: a is the treatment, b the outcome (e.g. "overall \
survival", "objective response"). Put the comparator, population, line of \
therapy, trial phase and effect estimate in context. A trial that found no \
benefit is a_to_b no_effect, basis causal.
- Effect modification: when an effect depends on a biomarker or genotype, \
say so in context (e.g. "BRAF V600-mutant only"; "irrespective of PD-L1 \
status").
- A regulatory approval: a is the drug, a_to_b increases, b "clinical \
benefit", basis causal, with the indication and agency in context.
- Adverse events: a is the treatment, a_to_b increases, b the event or class \
of events.
- Use no_effect for any finding of no effect or no association.
- Skip study logistics, methods, epidemiology alone, and pharmacokinetics, \
biodistribution or imaging-tracer properties.
- Keep entity names as written (e.g. "PD-1", "nivolumab plus ipilimumab"). \
Entities may be short phrases (e.g. "MAPK pathway reactivation").
- Mark claims the abstract presents as already known as background.
- The quote must be one sentence copied exactly from the title or abstract.
- If the abstract makes no such claims, return an empty list.
"""


def evidence_tier(system: str) -> int:
    return TIERS.get(system, TIERS["other"])


def _arrow(sign: str, target: str, basis: str) -> str:
    verb = "has no effect on" if sign == "no_effect" else sign
    return f"{verb} {target} [{basis}]"


def claim_text(claim: dict) -> str:
    """One readable line: 'a decreases b [causal], which increases c
    [associational] [context]'."""
    text = f"{claim['a']} {_arrow(claim['a_to_b'], claim['b'], claim['a_to_b_basis'])}"
    if claim.get("c"):
        text += f", which {_arrow(claim['b_to_c'], claim['c'], claim['b_to_c_basis'])}"
    if claim.get("context"):
        text += f" [{claim['context']}]"
    return text


def quote_verified(quote: str, title: str, abstract: str) -> bool:
    if not quote or not quote.strip():
        return False
    return normalise_text(quote) in normalise_text(f"{title}\n{abstract}")


def model_tag(model: str) -> str:
    for name in ("opus", "sonnet", "haiku"):
        if name in model:
            return name
    return model.replace("-", "_")


def pilot_sample(hits: pd.DataFrame, size: int = PILOT_SIZE,
                 per_mechanism: int = PER_MECHANISM, seed: int = SEED) -> list[str]:
    """PER_MECHANISM PMIDs per mechanism (drug and target hits alternating),
    topped up at random to `size`. No PMID appears twice."""
    rng = random.Random(seed)
    chosen = []
    for mechanism, group in hits.groupby("mechanism", sort=True):
        by_type = {t: rng.sample(sorted(g.pmid), len(g)) for t, g in group.groupby("query_type")}
        order = [p for pair in zip(by_type.get("drug", []), by_type.get("target", []))
                 for p in pair] or sum(by_type.values(), [])
        taken = 0
        for pmid in order + sum(by_type.values(), []):
            if taken == per_mechanism:
                break
            if pmid not in chosen:
                chosen.append(pmid)
                taken += 1
    rest = sorted(set(hits.pmid) - set(chosen))
    chosen += rng.sample(rest, max(0, size - len(chosen)))
    return chosen


def extract_claims(client, title: str, abstract: str, model: str) -> dict:
    """Ask the model for an abstract's claims; return them with run metadata."""
    response = client.messages.create(
        model=model,
        max_tokens=MAX_TOKENS,
        system=SYSTEM_PROMPT,
        output_config={"format": {"type": "json_schema", "schema": CLAIMS_SCHEMA}},
        messages=[{"role": "user", "content":
                   f"<title>{title}</title>\n<abstract>\n{abstract}\n</abstract>"}],
    )
    texts = [b.text for b in response.content if getattr(b, "type", None) == "text"]
    if not texts:
        raise ValueError(f"No text in response (stop_reason={response.stop_reason})")
    return {
        "claims": json.loads(texts[0])["claims"],
        "stop_reason": response.stop_reason,
        "input_tokens": response.usage.input_tokens,
        "output_tokens": response.usage.output_tokens,
    }


def claim_rows(pmid: str, record: dict, answer: dict, model: str) -> list[dict]:
    rows = []
    for i, claim in enumerate(answer["claims"], start=1):
        row = {"claim_id": f"{pmid}-{i}", "pmid": pmid, "claim": claim_text(claim)}
        row.update({f: claim.get(f) for f in CLAIM_FIELDS})
        row["quote_verified"] = quote_verified(claim.get("quote"), record["title"],
                                               record["abstract"])
        row["evidence_tier"] = evidence_tier(claim["system"])
        row["secondary"] = bool(record["is_review"]) or bool(claim["background"])
        row["provisional"] = "melanoma" not in (
            f"{record['title']} {record['abstract']}".lower())
        row["causal_from_observational"] = (
            claim["system"] == "human_observational"
            and "causal" in (claim["a_to_b_basis"], claim.get("b_to_c_basis")))
        row.update({"year": record["year"], "is_review": record["is_review"],
                    "model": model, "prompt_version": PROMPT_VERSION})
        rows.append(row)
    return rows


def build_melanoma_claims(data_dir: Path, model: str = DEFAULT_MODEL,
                          full: bool = False, force: bool = False) -> str:
    """Extract claims (pilot sample unless full) and write them. Returns the stamp."""
    import anthropic

    data_dir = Path(data_dir)
    stamp = date.today().strftime("%Y%m%d")
    tag = model_tag(model)
    prefix = f"melanoma_claims_{'' if full else 'pilot_'}{tag}_{PROMPT_VERSION}"
    review_path = data_dir / f"{prefix}_review_{stamp}.csv"
    if not full:
        refuse_overwrite([review_path], force)

    hits = read_dated(data_dir, "melanoma_corpus_hits")
    abstracts = read_dated(data_dir, "melanoma_corpus_abstracts").set_index("pmid")
    if full:
        pmids = list(abstracts.index)
    else:
        sample_path = data_dir / "melanoma_claims_pilot_pmids.csv"
        if not sample_path.exists():
            pmids = pilot_sample(hits[hits.pmid.isin(abstracts.index)])
            pd.DataFrame({"pmid": pmids}).to_csv(sample_path, index=False)
            print(f"Wrote {sample_path} ({len(pmids)} PMIDs)")
        pmids = pd.read_csv(sample_path, dtype=str).pmid.tolist()

    load_dotenv()
    client = anthropic.Anthropic(api_key=os.getenv("ANTHROPIC_API_KEY"))
    cache_path = data_dir / "claims_cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    rows, failed = [], []
    try:
        for n, pmid in enumerate(pmids, start=1):
            record = abstracts.loc[pmid]
            key = f"{model}|{PROMPT_VERSION}|{pmid}"
            if key not in cache:
                try:
                    cache[key] = extract_claims(client, record["title"],
                                                record["abstract"], model)
                except (anthropic.AuthenticationError, anthropic.PermissionDeniedError):
                    raise  # a bad key fails every call; stop at the first
                except (anthropic.APIError, ValueError, json.JSONDecodeError) as err:
                    failed.append(pmid)
                    print(f"  {pmid}: {err}")
                    continue
                if n % 10 == 0:
                    cache_path.write_text(json.dumps(cache))
                    print(f"  {n}/{len(pmids)} abstracts")
            rows += claim_rows(pmid, record, cache[key], model)
    finally:
        cache_path.write_text(json.dumps(cache))

    claims = pd.DataFrame(rows)
    print("Wrote", write_dated(claims, data_dir, prefix, stamp))
    answers = [cache[f"{model}|{PROMPT_VERSION}|{p}"] for p in pmids
               if f"{model}|{PROMPT_VERSION}|{p}" in cache]
    print(f"\n{model}: {len(answers)} abstracts, {len(claims)} claims "
          f"({len(claims) / max(len(answers), 1):.1f} per abstract), {len(failed)} failed")
    print(f"Tokens: {sum(a['input_tokens'] for a in answers):,} in, "
          f"{sum(a['output_tokens'] for a in answers):,} out; "
          f"truncated answers: {sum(a['stop_reason'] == 'max_tokens' for a in answers)}")
    if len(claims):
        two = claims.c.notna() & (claims.c != "")
        print(f"Quotes verified: {claims.quote_verified.mean():.0%}; "
              f"two-arrow chains: {two.mean():.0%}; "
              f"secondary: {claims.secondary.mean():.0%}; "
              f"causal from observational data: {int(claims.causal_from_observational.sum())}; "
              f"provisional (no melanoma in abstract): {int(claims.provisional.sum())}")
        arrows = pd.concat([
            claims[["a_to_b", "a_to_b_basis"]].set_axis(["sign", "basis"], axis=1),
            claims.loc[two, ["b_to_c", "b_to_c_basis"]].set_axis(["sign", "basis"], axis=1)],
            ignore_index=True)
        print("\nArrows by sign and basis:\n"
              + pd.crosstab(arrows.sign, arrows.basis).to_string())
        print("\nsystem:\n" + claims.system.value_counts().to_string())

    if not full and len(claims):
        sample = claims.sample(min(REVIEW_SIZE, len(claims)), random_state=SEED)
        sample = sample.merge(abstracts[["title", "abstract"]], left_on="pmid",
                              right_index=True)
        cols = ["claim_id", "pmid", "title", "abstract", "quote", "claim",
                *[f for f in CLAIM_FIELDS if f != "quote"], "quote_verified",
                "evidence_tier", "causal_from_observational", "provisional"]
        sheet = sample[cols].assign(correct="", reviewer_note="")
        # one line per cell, so the sheet pastes cleanly into a spreadsheet
        text = sheet.select_dtypes("object").columns
        sheet[text] = sheet[text].apply(
            lambda c: c.str.replace(r"\s*\n\s*", " | ", regex=True))
        sheet.to_csv(review_path, index=False)
        print(f"\nWrote {review_path}: mark `correct` yes, partly or no")
    return stamp
