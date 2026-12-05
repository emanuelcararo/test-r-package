# Independent review, and what happened to each finding

**Reviewer:** a clean agent session (no access to the author's reasoning), given
`docs/SPEC.md`, `docs/ADR-001..005`, the `R/` sources, the tests and the
documentation. **Date:** 2026-12-04. **Method:** it diffed every closed form
against the `sars` CRAN sources, exercised the engine on adversarial data, and
reported 25 findings.

**Verdict by the author of this file:** two high-severity defects were real and
are fixed; the rest were triaged below. Every "fixed" item was reproduced first
and re-checked afterwards with `R CMD check` (`Status: OK`) and the test suite.

The human owner has not yet ratified this list — see "What still needs you".

---

## High

| # | Finding | Decision |
|---|---|---|
| 1 | AICc used `k`, not `P = k+1` (variance). Correction and NA cut-off both wrong; weights move materially. | **Fixed.** `.sar_aic()` now matches `stats::AIC()` on an nls fit (`P = k+1`, full Gaussian constant), `.sar_aicc()` uses `2P(P+1)/(n-P-1)`. A test asserts equality with `stats::AIC()`. |
| 2 | `lomolino`, `he_legendre` and `morgan_mercer_flodin` are one curve in three parameterisations; their weights are one family split three ways. | **Documented, not merged.** Help pages now state the identity and the split-weight consequence; a test pins the algebra. Kept as separate names because the literature cites them separately and dropping one breaks table comparability. |
| 3 | The L-BFGS-B fallback used a finite sentinel for NaN predictions, so `optim` reported convergence at the start `nls` had failed on — a "converged" fit with all-NaN values. | **Fixed.** Objective returns `Inf`; the RSS is recomputed from the returned parameters; a sentinel-sized value is rejected. |

## Medium

| # | Finding | Decision |
|---|---|---|
| 4 | Parameters with a lower bound of exactly 0 were not log-scaled, so `c`, `d` and `q` could sit at 0. | **Fixed.** The rule is now `lower >= 0`, so `c`, `d` and `q` are positive by construction. |
| 5 | Fits pinned at a bound were accepted with no diagnostic. | **Fixed.** Every fit carries `at_bound`; `sar_fit()` warns; `print()` and `sar_multifit()` report it. It immediately flagged two of the 23 models as degenerate on the demo data (`weibull4`'s `c`, `beta_p`'s `f`). |
| 6 | `predict()` on a non-converged fit failed open (NA vector, or a hard error for the generalized logarithmic model). | **Fixed.** Warns and returns `NA`s; covered by a new test. |
| 7 | `n >= k+1` admitted `n = k+1`, where AICc is undefined, and the error did not name the model. | **Fixed.** Requires `n >= k+2`, and the message names the model and the count. ADR-003 and SPEC updated. |
| 8 | README showed invented example output. | **Fixed earlier** (commit `3d78889`), independently of the review: `5.000 9.976 19.905` and `c = 12.952, z = 0.288`. |
| 9 | `q` pinned at 0 or 1, duplicating `sar_logarithmic` / `sar_power` as separate rows. | **Fixed** as a consequence of #4: `q` is now strictly inside `(0, 1)`. |
| 10 | The non-convergence test asserted nothing (always-true predicate, dead branch). | **Fixed.** Replaced with two tests: one builds a non-converged fit and checks coefficients, `predict()` and `print()`; the other checks the every-start-fails path. |
| 11 | The `sort_by = "R2"` test asserted an AICc property that need not hold. | **Fixed.** It now asserts R2 is non-increasing, that the numbers do not change, and that `sar_best()` still means lowest AICc. |
| 12 | delta/weight recomputed with the implementation's own expression; the `NA` path untested. | **Partly fixed.** The recomputation is kept (it is the definition), and a new test forces an `NA` row and checks that delta/weight are computed on the estimable subset. |
| 13 | The formula-string test only checks `grepl(param, formula)`. | **Deferred.** A real check needs to parse the documented formula, which only works for the subset whose syntax is plain R. The registry test now at least pins parameter order, names, bounds and the presence of every parameter in the string. |

## Low

| # | Finding | Decision |
|---|---|---|
| 14 | README links `docs/REVIEW.md`, which did not exist. | **Fixed:** this file. |
| 15 | `LIT_REVIEW.md` referenced a `sar_exponential` that is not exported. | **Fixed.** |
| 16 | ADR-004 claimed every model has empirical use, contradicted by the review's own table. | **Fixed:** four models are named as present for comparability, not for measured use. |
| 17 | The scan script capped at 400 records and applied an access filter, so it could not reproduce the stated 994/496 counts. | **Fixed:** cap raised to 2000, and the docstring states the two different counts explicitly. |
| 18 | Vignette said three curves "tie because 14 points cannot separate them"; they tie because they are identical. | **Fixed:** the vignette now says so, and points at `?sar_he_legendre`. |
| 19 | Vignette claimed power was excluded "everywhere the window catches the bend", contradicted by its own row 1 (`delta` 0.99). | **Fixed:** rewritten without the specific numbers, then re-rendered and re-read. |
| 20 | "monod and MMF converge above about 100" was false at that area. | **Fixed.** |
| 21 | Package doc said `area = 0` returns `NaN`; it returns `-Inf` or 0. | **Fixed.** |
| 22 | The "too few points" error did not name the model, against SPEC. | **Fixed** (see #7). |
| 23 | `sar_best()` documented as "the first row", false when sorting by AIC or R2. | **Fixed.** |
| 24 | `tryCatch(..., error = NULL)` in `sar_multifit()` turned any bug or contract violation into a "did not converge" row. | **Fixed:** errors now propagate; non-convergence is already a value. |
| 25 | `power_rosenzweig` can reach `k = -697, c = 699` with catastrophic cancellation and a plausible-looking `r2 ≈ 1`. | **Deferred.** It needs a cancellation diagnostic (relative magnitude of `k` vs the fitted range), which is a design decision rather than a patch. Recorded here and in the README's "does not do" list. |

---

## What the review confirmed as correct

- No transcription error in any of the 23 equations against `sars`.
- `delta` and Akaike weights are correctly computed on the estimable subset, and
  stay AICc-based when the table is sorted by AIC or R2.
- `q -> 1` in the generalized logarithmic model is continuous and numerically
  stable (checked at `q = 0.99, 0.999, 1`).
- The ADR-003 invariants that are listed are all enforced.

## What still needs you

1. **Ratify the deferred items** (#13, #25) or ask for them to be done.
2. **Re-run the gate yourself** before trusting this file:
   `R CMD build . && R CMD check --no-manual sarforms_0.1.0.tar.gz`, and
   `Rscript -e 'testthat::test_local(".")'`.
3. **Check any AICc number you have already published.** Finding #1 changed
   every AICc in the package; absolute values shifted and weights moved, both in
   the direction the textbook convention predicts.
