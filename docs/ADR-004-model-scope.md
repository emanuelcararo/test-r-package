# ADR-004: Which 23 models ship, and what stays out

**Status:** Accepted

## Context

The literature contains 30+ proposed SAR functions. Shipping all of them would make the
comparison table noisy and the maintenance burden real. The package must reflect what
the 2016-2026 literature actually uses, not what has ever been proposed.

`docs/LIT_REVIEW.md` records the evidence: a full-text scan of open-access papers
indexed in Europe PMC (2016-2026: 994 records, 313 parsed, 289 on SARs, 189 fitting
models) plus the model sets used by the recent methodological reviews (Tjorve 2003,
2009; Dengler 2009; Matthews et al. 2019; Carey et al. 2023).

## Decision

Ship the 23 models that are either (a) used in the large majority of empirical papers or
(b) required to reproduce the standard model-comparison tables of the field. Grouped by
family, matching the file layout in `R/`:

| File | Models |
|---|---|
| `forms-power.R` | linear, power, power_rosenzweig, extended_power_1, extended_power_2, persistence_1, persistence_2 |
| `forms-logarithmic.R` | logarithmic, kobayashi, generalized_logarithmic |
| `forms-asymptotic.R` | monod, negative_exponential, asymptotic, rational, lomolino |
| `forms-sigmoid.R` | logistic, he_legendre, chapman_richards, weibull3, weibull4, morgan_mercer_flodin, gompertz, beta_p |

Both `logistic` and `he_legendre` ship because the 2016-2026 literature uses the word
"logistic" for both forms: Tjorve's common logistic `d / (1 + exp(-z*A + c))` and the
He-Legendre `d / (c + A^-z)` that the `sars` package also calls a logistic. Dropping
either one would make a published comparison table unreproducible.

Explicitly out of scope for v1:

- **Piecewise / breakpoint models and small-island-effect detection.** These need a
  breakpoint data contract (one vs two segments, threshold bounds, continuity), which is
  a different package design. See `docs/LIT_REVIEW.md`: they appear in ~4% of papers.
- **Sampling-based estimators** (Coleman, rarefaction, species-accumulation estimators).
  They model sampling, not the area-richness curve.
- **Mechanistic / neutral-theory SARs** (Plotkin's persistence forms are in, as
  `persistence_1/2`; full neutral models are not).
- **Tjorve's six-parameter hybrid** (Eq. 3 in Carey et al. 2023): the authors themselves
  note it only works on nested sampling data and is not intended for island SARs.

## Consequences

- **Positive:** `sar_multifit()` produces a table comparable, model for model, with the
  standard 20-model comparison in Matthews et al. (2019) plus the 2023 hybrid.
- **Positive:** every shipped model has at least one explicit use in the 2016-2026
  sample, except the generalized logarithmic model (published in 2023) and
  Chapman-Richards, beta-P and Lomolino, which appear by name in only a handful of
  papers. Those four stay because the standard 20-model comparison set contains
  them, and dropping them would make a published table unreproducible.
- **Negative:** users who want the small-island-effect breakpoint cannot get it here.
- **Negative:** the extended power and persistence functions are rarely used (1-4% of
  papers) yet carry most of the numerical fragility; they are kept because omitting them
  would break comparability with the standard tables.
- **Follow-up:** a companion package for piecewise/breakpoint SARs if demand appears.

## Alternatives considered

1. **Ship all 30+ models from Tjorve's reviews.** Rejected: four of the extra models had
   zero occurrences in the 10-year sample; they add surface area, not capability.
2. **Ship only power + logarithmic + monod (the "big three").** Rejected: that removes
   the diagnostic value of comparison — the whole point of an AICc table is that a
   different shape sometimes wins.

## References

- `docs/LIT_REVIEW.md` (evidence table)
- Tjorve (2003) *J. Biogeogr.* 30:331-351; Tjorve (2009) *J. Biogeogr.* 36:1244-1253
- Matthews et al. (2019) *Ecography* 42:1-14 (`sars`)
- Carey, Boland & Keppel (2023) *Environ. Model. Assess.* 28:491-499
