# Claims pilot review: Sonnet, prompt v2

Hand review of 30 randomly sampled claims from the M2 pilot
(`claude-sonnet-5-5`, prompt v2, 50 abstracts, 299 claims). Source sheet:
`melanoma_claims_pilot_sonnet_v2_review_20261209.csv` in the data directory.
Reviewed 2026-12-10.

Each claim is judged against its abstract alone, by the checklist:
1. in the abstract; 2. subject and object; 3. relation type; 4. direction
(polarity); 5. evidence source (system, phase, claim source); 6. context;
7. clinical fields (endpoint, effect, endpoint met).

Verdicts: **yes** (all checks pass), **partly** (1-4 pass, one of 5-7 fails),
**no** (any of 1-4 fails). Failed checks are listed by number.

| # | claim_id | claim | verdict | failed checks | note |
|---|---|---|---|---|---|
| 1 | 23812399-2 | compound 1d inhibits RAF1 serine/threonine kinase | partly | link missing | Leaves out the causal link from RAF1 inhibition to antiproliferation. The abstract's other claims: -1 (compounds inhibit A375P proliferation) and -3 (compound 1d "inhibits" "antiproliferative activity ... via RAF1 kinase inhibition"), which tries the link but garbles relation and object. |
| 2 | 25641691-6 | Ipilimumab causes adverse event hepatitis [immune-related adverse event; advanced melanoma] | partly | split, mediator missing | Garbled. Better: "As a consequence of its immunomodulatory mechanism of action, ipilimumab causes immune-related adverse events, such as dermatitis, colitis, thyroiditis, hypophysitis and hepatitis." |

<!-- table continues above; design notes collected during review -->
## Design notes from the review

- **Mediated claims ("A acts on B, which drives C").** The schema needs an explicit way to state mediation, whether the abstract presents it as causal or as an association. Raised at claim 1.
- **Grouped claims with examples.** The prompt's "one claim per relation" rule split one sentence into separate claims per adverse event (hepatitis, colitis, …). Prefer one claim about the class (immune-related adverse events) with the named instances listed as examples. Raised at claim 2.
- **Mechanism-of-action as mediator.** Claim 2 is another mediated claim: the immunomodulatory mechanism of action drives the adverse events. Raised at claim 2.

## Outcome

Review stopped after claim 2 (2026-12-10). Both claims showed that the v2 schema (one subject-relation-object triple per claim, a long relation list) could not express mechanism chains or group related instances. Prompt v3 replaces it with a simpler schema: each claim is a chain of one or two signed arrows (increases, decreases, no effect), each marked causal or associational, with free-text context. The v3 pilot gets a fresh review of 30 claims.
