# SPEC: sarforms — species-area relationship functions for R

> Written before any code. One page. Non-goals are the most important section.

## Goal

Give ecologists a small, dependency-free R package that evaluates and fits the
species-area relationship (SAR) functions that dominate the published literature of the
last decade, so a user can compute a curve, fit it to their own island/site data, and
compare candidate models on one AICc table.

## Inputs

- `area`: numeric vector, area of each island / site / sample, in any internally
  consistent unit (m2, ha, km2). Must be `> 0`, finite, no `NA`.
- `species`: numeric vector, species richness of the matching site. Must be `>= 0`,
  finite, no `NA`. Same length as `area`.
- Example (6 rows, real island data shape):

```
area,species
0.2,17
1.3,44
13.0,71
85.0,109
```

For curve evaluation the functions take `area` plus the model's own parameters, e.g.
`sar_power(area, c = 5, z = 0.3)`.

## Outputs

- A model function returns a numeric vector, one predicted richness per `area`.
- `sar_fit()` returns an object of class `sar_fit` with named coefficients, fitted
  values, residuals, RSS, AIC, AICc, R2, and a `converged` flag.
- `sar_multifit()` returns an object of class `sar_multifit` whose `$table` is a
  data.frame with one row per model:

```
model                 k   AICc  delta  weight  R2     converged
power                 2   61.4   0.00   0.62    0.94   TRUE
logarithmic           2   62.9   1.50   0.29    0.93   TRUE
monod                 2   67.1   5.70   0.04    0.89   TRUE
```

## Constraints

- R >= 3.5.0. Base R only at runtime (`stats`, `graphics`, `grDevices`). `testthat`
  and `roxygen2` are development dependencies only.
- Offline: no network calls, no downloads, no compiled code.
- Runtime: `sar_multifit()` on 20 models x 50 points must finish in < 5 s.
- Must pass `R CMD check` with no ERROR and no WARNING.

## Non-goals

- Does **not** do model selection beyond AICc and Akaike weights: no cross-validation,
  no bootstrap, no Bayesian fitting.
- Does **not** handle sampling-effort correction, species accumulation curves, or
  rarefaction. It fits area -> richness only.
- Does **not** do spatially explicit or mechanistic (process-based) SAR models,
  distance-decay, or the small-island-effect breakpoint detection itself.
- Does **not** plot publication-quality figures; `plot()` methods are diagnostic only.
- Does **not** guess starting values endlessly: non-convergence is reported, not hidden.
- Does **not** carry a compiled backend, C++, or tidyverse dependencies.

## Definition of done

From a fresh clone, this command runs the suite and exits 0:

```
$ Rscript -e 'testthat::test_local(".")'
Test passed. All tests OK
```

plus, on the same clone:

```
$ R CMD build . && R CMD check --no-manual sarforms_*.tar.gz
Status: OK
```

and the model functions reproduce a published worked example: the four models
compared in the package's `docs/LIT_REVIEW.md` give power-model `z` in the range
0.15-0.45 for the bundled demo dataset, with `R2 > 0.8`.

## Failure modes (fail closed)

| Situation | Expected behaviour |
|---|---|
| `area` contains `NA` | `stop()` naming the offending positions; nothing fitted |
| `area <= 0` | `stop()`; log-based models cannot take zero/negative area |
| `length(area) != length(species)` | `stop()` with both lengths in the message |
| fewer points than parameters + 2 | `stop()` naming the model and the required n |
| all richness identical | `stop()`; no variance to fit |
| fewer than 3 distinct areas | `stop()` |
| `nls` fails for every start | return `converged = FALSE`, coefficients `NA`, and a `warning()`; `sar_multifit()` keeps the row with `NA` AICc rather than dropping it silently |
| unknown `model` name | `stop()` listing valid names |
| a parameter pinned at a declared bound | fit returned, `at_bound` records it, and a `warning()` says the fit is degenerate |
| `n - P - 1 <= 0` for AICc (P = k + 1, variance included) | AICc is `NA`, with `delta`/`weight` computed on the estimable subset |

## Open questions

- Whether to add piecewise/breakpoint models (small-island effect). Deferred: see
  ADR-004. Recorded as a non-goal until a data contract for breakpoints exists.
