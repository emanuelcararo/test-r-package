# Raw scan records

`papers.jsonl` — one JSON object per open-access paper retrieved from Europe PMC
for `docs/LIT_REVIEW.md`. 496 unique records (deduplicated by PMCID), produced by
`inst/scripts/literature_scan.py` on 2026-12-04.

`ids.json` — the (PMCID, year) list the scan started from.

Per record: `pmcid`, `year`, `relevant` (mentions a species-area relationship),
`fits` (mentions AIC/AICc, "fitted", "nls"...), `doc` (model -> mentions anywhere
in the document), `para` (model -> paragraphs that also contain a SAR term).

Records with an `error` key are papers whose full text could not be fetched; they
are counted as failures in the review, not as papers without models.
