# Curated melanoma targets (MVP scope)

`targets.csv` is the MVP's evaluation scope: 16 target-specific mechanisms in
cutaneous melanoma, 8 clinical successes and 8 failures, chosen by hand
(2026-12-09) from the draft review sheet that `workflow.py` (step `targets`)
writes from Open Targets, with ChEMBL as a cross-check.

Columns: `mechanism`, `targets` (HGNC symbols, `;`-separated), `outcome`
(success or failure), `key_drugs`, `drug_synonyms` (older, brand
and code names used in the drug search), `evidence` (approval or decisive trial),
`source`, `verified` (whether the evidence was checked against the source, or
is from memory and still to confirm), and `notes`.

Left out on purpose: broad cytotoxics (tubulins, ribonucleotide reductase),
tebentafusp (approved for uveal, not cutaneous, melanoma), conditioning agents
in cell-therapy regimens, and drugs whose melanoma records come from trials
listing many conditions. Therapies without a protein target (TIL therapy,
oncolytic viruses) are outside a target-based list.

`synonyms.csv` holds the target-gene search terms, pulled from HGNC by the
`corpus` step. Set `use` to `no` to drop a term; add rows with `kind` `manual`
for terms HGNC lacks. Switched off by hand (2026-12-09): KIT, PBT, GSE, FLT,
PCL and INDO, which match unrelated words or uses. Added by hand: KIT mutation
terms, MEK, and H2 receptor terms.
