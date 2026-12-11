# Claims pilot review: Sonnet, prompt v3

Hand review of 30 randomly sampled claims from the M2 pilot
(`claude-sonnet-5-5`, prompt v3, 50 abstracts, 186 claims). Source sheet:
`melanoma_claims_pilot_sonnet_v3_review_20261210.csv` in the data directory.
Reviewed 2026-12-10. The earlier v2 review is in `claims_pilot_review.md`.

Each claim is a chain of one or two arrows (a -> b [-> c]), each with a sign
(increases, decreases, no effect) and a basis (causal: the study manipulated
the upstream entity and measured the downstream one; associational: observed
together, or asserted without a test). Judged against its abstract alone:
1. in the abstract; 2. the right entities; 3. sign of each arrow;
4. basis of each arrow; 5. chain structure (a mechanism split or missed, or
named instances not grouped); 6. context; 7. system and background.

Verdicts: **yes** (all checks pass), **partly** (1-3 pass, one of 4-7 fails),
**no** (any of 1-3 fails).

| # | claim_id | claim | verdict | failed checks | note |
|---|---|---|---|---|---|
| 1 | 26959130-3 | neoadjuvant systemic therapy increases sustainable long-term effects [associational] [isolated, operable orbital melanoma; potential opportunity, not tested] | yes | | Associational from the abstract alone; the abstract may simply be poorly written, and the full text could support a stronger (causal) claim. Orbital (ocular) melanoma slipped past the corpus title filter. |
| 2 | 25941596-1 | LAG-3 (CD223) increases IFNα-deficient activation of plasmacytoid dendritic cells at tumor sites [causal], which increases immunosuppression by pDCs [associational] | provisional | | The abstract never mentions melanoma (it entered through the LAG-3 target search, matched on a field outside the title and abstract). Provisional: follow up with the full text. Otherwise a reasonable reading; the chain fits the mechanism. |
| 3 | 42805115-4 | adding TIGIT blockade to pembrolizumab has no effect on efficacy [causal] [Adjuvant melanoma, double-blind active-comparator phase 3 trial] | yes | 5 (as a set) | Correct on its own, but the abstract's five claims restate two findings. Agreed target claim: "adding TIGIT blockade (vibostolimab) to pembrolizumab has no effect on efficacy (recurrence-free survival; HR 1.25, 95% CI 0.9-1.8; met futility at first interim analysis) [causal] and increases toxicity (serious adverse events 11% vs 4%; grade >=3 immune-mediated events 12% vs 4%) [causal] [adjuvant, resected stage IIB-IV melanoma; phase 3 KEYVIBE-010, double-blind, vs pembrolizumab alone]". See decisions D1-D4. Full-text follow-up: the paper may give more specific toxicity measures, and the mechanism of action and biology the combination disrupts (which would support a mechanism chain behind the toxicity). |
| 4 | 10093039-3 | IFN-alpha-containing regimens increases 1-year survival [causal] [metastatic melanoma (5 trials) and advanced RCC (3 trials); pooled OR 0.69 (95% CI 0.50-0.94) in melanoma and 0.46 (0.28-0.75) in RCC] | yes | | Correct. "1-year" comes from the preceding sentence, not the quoted one: a D4 case (quote every sentence a claim draws on). |
| 5 | 24460976-4 | Vemurafenib (PLX4032) increases clinical responses [associational] [BRAFV600E melanoma patients; resistance usually develops within a year] | partly | 2 | Revise b to "beneficial clinical responses". Full-text follow-up (D7 `measures`): which beneficial responses, and how significant. Also seen in this abstract: -1 keeps BRAF V600E -> pERK but drops "-> disease progression"; resistance within a year is buried in context rather than a claim; as a background statement, -4 still gets tier 1 from its system. |

## Design notes from the review

- **Abstracts vs full text.** Some abstracts understate the evidence; the full text may support a stronger claim (e.g. causal rather than associational). Candidate for later: full text where available (PMC Open Access). Raised at claim 1; at claim 3, the full text may add specific toxicity measures and the mechanism of action behind them.
- **Corpus filter.** "Orbital" melanoma (ocular) is not excluded by the title filter; add it. Raised at claim 1.
- **Proposed, not decided: support field.** Separate what kind of claim it is (basis: causal or associational) from what supports it in this abstract (tested, cited as known, or hypothesized), replacing the background yes/no. Raised at claim 1.
- **Provisional claims.** 115 of 3,038 abstracts (4%) never mention melanoma in the title or abstract; PubMed matched them on another field. Decision: keep them, mark their claims provisional, and follow up with the full text. Implemented as the `provisional` column in the claims table. Raised at claim 2.
- **Duplicate claims within an abstract.** Results sentences and the conclusion sentence each yield claims about the same finding: in 42805115, -4 (no effect on efficacy) repeats -1 (no effect on RFS, with the HR), and -5 (increases toxicity) repeats -2 and -3. This inflates evidence counts for one study. Options: keep the most specific claim (with the estimate), or prompt for one claim per finding. Raised at claim 3.

## Decisions for prompt v4

- **D1. One claim per finding.** A finding stated in the results and again in the conclusion is one claim, using the most specific statement (with its estimate). From claim 3.
- **D2. A claim is a small graph of arrows:** a chain (a -> b -> c) or a fan-out (a -> b, a -> c), with a sign and basis on each arrow. Benefit and harm of the same intervention go in one claim. From claim 3.
- **D3. Name each node for what it is.** An outcome summarized from measured events is one node, the construct with its measures and estimates in parentheses (e.g. "toxicity (serious adverse events 11% vs 4%)"). A biological process that causes clinical manifestations is a chain, with the process named explicitly (e.g. "immune-mediated tissue injury, which increases colitis"). Never chain a construct to its own measure. From claim 3.
- **D4. Quotes for compound claims.** A claim drawing on several sentences quotes each one; every sentence is checked against the abstract. Follows from D2.
- **D5. No effect vs harm.** Use no_effect when the confidence interval includes no difference; put the point estimate and any futility stop in context. From claim 3.
- **D6. The comparator goes in context** ("vs pembrolizumab alone"), never in an entity's name. From claim 3.
- **D7. Flag claims the full text could sharpen.** New field `full_text_followup`: a list of reasons, empty when the abstract is enough. `measures` (a result summarized without its measures or estimates; claim 3), `mechanism` (a link stated without its mechanism or biology; claims 1 and 3), `hedged` (speculative or understated; claim 1), `reported_elsewhere` (findings cited from another paper; claim 2), `population` (who or what was studied is unclear; claim 2). The code adds `population` whenever the claim is provisional (no mention of melanoma). Counts per paper rank which full texts to fetch first. From the discussion after claim 3.
