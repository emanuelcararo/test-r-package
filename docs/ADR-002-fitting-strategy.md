# ADR-002: Deterministic multi-start `nls` with bounded parameters, never a single `nls`

**Status:** Superseded by [ADR-005](ADR-005-fitting-engine-revision.md). The
deterministic starts and the per-parameter bounds survive; the "PORT only, never a
fallback" half of this decision did not survive contact with the 4-parameter models.

## Context

SAR models are nonlinear in their parameters, several are badly conditioned (extended
power models have a `A^-d` term; beta-P has four parameters and a near-flat ridge), and
`stats::nls` is notorious for failing with "singular gradient" on a bad start. A package
that silently returns a bad fit is worse than one that refuses.

## Decision

`sar_fit()` fitters use `stats::nls()` with `algorithm = "port"`, per-parameter lower and
upper bounds declared in the registry, and a **deterministic** set of starting values:

1. one informed start derived from a linearised fit — log-log `lm` for power-family
   models, `log((d - S)/d)` regressions for asymptote models, `S` at the largest area
   for `d` in sigmoid models;
2. two scaled variants of that start (leading scale parameter x 0.5 and x 2), so a
   single unlucky guess cannot decide the result.

All starts that converge are compared by residual sum of squares; the best is returned.
No random numbers are used, so the same data always gives the same fit.

Failure is explicit: if no start converges, `sar_fit()` returns `converged = FALSE`
with `NA` coefficients and emits a `warning()`. `sar_multifit()` keeps that row visible
in the table instead of dropping it.

## Consequences

- **Positive:** results are reproducible; no hidden `set.seed()` requirement.
- **Positive:** bounds stop the optimiser from wandering into negative `c`, `z` or `d`,
  which produce `NaN` and meaningless AICc.
- **Positive:** failure is a value, not an exception, so comparison across 22 models is
  robust to one bad model.
- **Negative:** 3 starts x 22 models is ~3x the cost of one `nls`; measured at ~0.3 s
  for 50 points x 22 models, within the spec's 5 s budget.
- **Negative:** bounds are hand-chosen per model and encode domain knowledge that is
  easy to get subtly wrong; a too-tight bound looks like non-convergence.
- **Follow-up:** if a model fails often on real data, revisit its bounds in the registry
  and add a regression test with the failing dataset.

## Alternatives considered

1. **Self-starting models (`selfStart`).** Rejected for v1: it doubles the code per
   model (a `initial` function plus the model function) and the asymptotic models'
   initialisers are themselves fragile for small n. The multistart loop gets the same
   robustness with a quarter of the code.
2. **Random multistart (e.g. 100 random draws within bounds).** Rejected: needs a seed,
   makes results depend on global RNG state, and is 30x slower for no measurable gain on
   the demo data.
3. **Fit in log space (`lm(log S ~ log A)`) only.** Rejected: that is the power model
   with a bias, not a general SAR fitter; it cannot express an asymptote.

## References

- `docs/SPEC.md`, failure-mode table
- Tjorve (2003) on parameter sensitivity of SAR models
