# ADR-003: Area and richness are a two-column contract; bad data is an error, never dropped

**Status:** Accepted

## Context

SAR fitting is where silent data problems do the most damage: a duplicated island, a
zero-area plot, a site with `NA` richness. Each of those can still produce a number, and
the number looks plausible. The curriculum's rule is to fail closed.

## Decision

Every function that consumes data accepts two plain numeric vectors, `area` and
`species`, and validates them through one internal function, `.check_sar_data()`. The
internal working representation is a data.frame `data.frame(A = <sorted area>, S = <richness>)`,
sorted by `A`, because every fitting routine here is order-insensitive but the plotting
and residual diagnostics are easier on sorted input.

Invariants enforced (violations are `stop()`, never a dropped row):

| Rule | Reason |
|---|---|
| `length(area) == length(species)` | a pair, not two overlapping series |
| no `NA` / `NaN` / `Inf` | `nls` fails obscurely on them |
| `area > 0` | `log(area)`, `A^z` with non-integer `z`, and `A^-d` all break at 0 |
| `species >= 0` | negative richness is a data entry error |
| `n >= n_params + 1` | otherwise the fit is saturated and AICc is undefined |
| >= 3 distinct `area` values | 2 points define any 2-parameter curve exactly |
| > 1 distinct `species` value | zero variance; nothing to explain |
| `sd(area) > 0` | constant area cannot identify a slope |

Duplicates are **not** an error: repeated `(area, species)` pairs are legitimate
(replicate plots at the same grain), so they are allowed and counted in `n`.

Units: `area` may be m2, ha or km2; the package never converts. `z` (the power-model
slope) is therefore scale-free and comparable across studies, but `c` is not — this is
stated in the help page and in the README, because it is the single most common
misinterpretation of a published `c`.

Missing-value policy: no imputation, no `na.omit`, no `drop = TRUE`. The user decides
what to drop before calling the package.

## Consequences

- **Positive:** one validation path, tested once, used by 24 entry points.
- **Positive:** error messages can name the offending positions, which saves debugging.
- **Negative:** a user with a messy table must clean it themselves; some will find this
  unfriendly compared with functions that quietly `na.omit()`.
- **Negative:** the ">= 3 distinct areas" rule rejects a legitimate 2-point experiment;
  accepted, because a 2-point SAR is an interpolation, not a fit.
- **Follow-up:** a `sar_data()` constructor that returns the validated frame, so users
  can validate once and pass it to several functions.

## Alternatives considered

1. **Accept a data.frame and guess the columns (`A`, `S`, `area`, `species`).** Rejected:
   guessing is how packages silently fit richness to latitude.
2. **`na.omit()` with a warning.** Rejected: a warning scrolls past, and the user rarely
   knows how many rows vanished. An error forces the decision into the open.

## References

- `docs/SPEC.md`, failure-mode table
- Curriculum principle 4 ("design for failure")
