# ADR-005: Fit on log(parameter) and fall back to L-BFGS-B

**Status:** Accepted — supersedes [ADR-002](ADR-002-fitting-strategy.md)

## Context

ADR-002 committed to bounded `nls(algorithm = "port")` over a deterministic set of
starting values. Building the package showed that commitment was wrong in two ways,
both discovered by fitting the demo data rather than by reading the docs:

1. **PORT reports "false convergence" when parameters live on different scales.**
   Weibull-4 has `c` around `2e-4` and `f` around `2`. PORT's relative convergence
   test is built around the parameter magnitudes, and for that pair it exits with
   `false convergence (8)` from every start, including starts derived from a
   converged Weibull-3 fit. Loosening `tol`, tightening it, and changing
   `scaleOffset` made no difference.
2. **`nls` needs a usable gradient.** beta-P (four parameters, near-flat ridge)
   exits with "function evaluation limit reached without convergence (9)"; the
   default Gauss-Newton algorithm reports a singular gradient.

Measured after the change (demo data, 12 points, 23 models): every model converges,
total fit time 1.86 s against a 5 s budget.

## Decision

Two changes to the engine, both inside `.sar_nls_once()`:

**1. Positive parameters are fitted on the log scale.** A parameter whose declared
lower bound is strictly positive is passed to the optimiser as `u = log(p)` and
exponentiated inside the model wrapper. The rule is derived from the registry
(`lower > 0`) rather than hand-annotated per model, so it cannot drift out of sync
with the bounds. This makes `2e-4` and `2` the same size to the optimiser, which is
what removes the false-convergence exit.

**2. nls first, L-BFGS-B second.** Each start is tried with bounded `nls` (fast,
gives a real convergence diagnostic). If nls fails on that start, the same start is
retried with `stats::optim(method = "L-BFGS-B")` on the same log-parameterisation,
with infinite bounds replaced by `+/-1e10`. The fit records which engine produced it
(`nls` or `lbfgsb`) so a surprising result can be traced.

Failure is still a value, not an exception: if every start fails under both engines,
`sar_fit()` returns `converged = FALSE` with `NA` coefficients and a warning.

## Consequences

- **Positive:** the 4-parameter models are fittable at all. Before this, 3 of 23
  models were silently unfittable on ordinary data.
- **Positive:** `sar_multifit()` no longer shows `NA` rows for models that should
  work, so a `NA` row now means something real.
- **Positive:** the log scale also enforces positivity exactly, so no fit can return
  a negative rate parameter.
- **Negative:** `coef()` returns parameters on the natural scale, but no standard
  errors — the log-parameterisation would require a delta-method transform, and the
  L-BFGS-B path has no Hessian. This is why the package reports no `se` column.
- **Negative:** L-BFGS-B uses finite-difference gradients, so it is slower per
  iteration and its `convergence == 0` is a weaker guarantee than nls's.
- **Follow-up:** if users need standard errors, add a bootstrap (`sar_boot()`) rather
  than trying to recover a Hessian from the optimiser.

## Alternatives considered

1. **Use `optim` for everything (what the `sars` package does).** Rejected: it throws
   away nls's exact gradient and its convergence diagnostics, and it is slower on the
   twenty models that fit fine.
2. **Rescale the area variable instead of the parameters.** Rejected: it changes the
   meaning of every area-unit parameter (`c`, Kobayashi's `z`, beta-P's `c`), so every
   coefficient would have to be back-transformed per model — a large, error-prone
   special case for a problem the log transform solves generally.
3. **Fit with a Bayesian sampler (`rstan`, `brms`).** Rejected for a base-R package:
   it would add a compiled dependency and a heavyweight install for a curve-fitting
   problem that a bounded quasi-Newton method handles.

## References

- ADR-002 (superseded), ADR-003 (the bounds the positivity rule reads)
- `R/fit.R`, `.sar_nls_once()`
- Nash JC (1990) *Compact Numerical Methods for Computers* — the PORT algorithm
  behind `nls(algorithm = "port")`
