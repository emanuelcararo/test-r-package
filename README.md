# sarforms

Species-area relationship (SAR) functions for R: the 23 curves that dominate the
ecology literature of the last decade, plus a small fitting and comparison layer
on top of them.

Base R only. No compiled code, no network calls, no tidyverse.

## What it does

Three verbs:

```r
library(sarforms)

# 1. evaluate any curve
sar_power(c(1, 10, 100), c = 5, z = 0.3)
#> [1]  5.000  9.976 19.905

# 2. fit one model to your data
d <- sar_demo()
fit <- sar_fit(d$area, d$species, model = "power")
coef(fit)
#>         c         z
#> 12.952461  0.287805

# 3. compare candidates on one AICc table
mf <- sar_multifit(d$area, d$species)
mf$table
sar_best(mf)
```

`plot(mf, log = "xy")` draws every converged curve on one plot, with the winner
highlighted.

## Install

```r
# from source
install.packages("https://github.com/emanuelcararo/test-r-package/archive/refs/heads/main.tar.gz",
                 repos = NULL, type = "source")
```

Or clone and `R CMD INSTALL .`

## The models

23 functions, grouped by shape, each one the published equation with its source
in the help page:

| Family | Models |
|---|---|
| power (no asymptote) | `linear`, `power`, `power_rosenzweig`, `extended_power_1`, `extended_power_2`, `persistence_1`, `persistence_2` |
| logarithmic | `logarithmic`, `kobayashi`, `generalized_logarithmic` |
| asymptotic | `monod`, `negative_exponential`, `asymptotic`, `rational`, `lomolino` |
| sigmoid | `logistic`, `he_legendre`, `chapman_richards`, `weibull3`, `weibull4`, `morgan_mercer_flodin`, `gompertz`, `beta_p` |

`sar_forms()` returns the whole registry as a table: parameters, formula, shape,
asymptote, reference.

Why these 23 and not others is an evidence question, answered in
[docs/LIT_REVIEW.md](docs/LIT_REVIEW.md) with a measured scan of open-access
literature (2016-2026) and in
[docs/ADR-004-model-scope.md](docs/ADR-004-model-scope.md).

## What it deliberately does not do

- No cross-validation, bootstrap or Bayesian fitting. AICc and Akaike weights only.
- No small-island-effect or breakpoint detection (a different data contract).
- No species accumulation curves, rarefaction, or sampling estimators.
- No area-unit conversion. `z` is scale-free; `c` is not, and the package will not
  guess which unit you meant.
- No standard errors. The fitting engine works on log-parameters (see
  [ADR-005](docs/ADR-005-fitting-engine-revision.md)) and no Hessian is available.

## Design notes

The package follows a spec-first, review-everything workflow, and the record is
in the repository rather than in this README:

- [docs/SPEC.md](docs/SPEC.md) - inputs, outputs, non-goals, definition of done, and
  the failure-mode table that `sar_data()` implements.
- [docs/ADR-001](docs/ADR-001-registry-architecture.md) ... [ADR-005](docs/ADR-005-fitting-engine-revision.md)
  - the five decisions that shaped the code, including one that was superseded
  after the 4-parameter models refused to converge under the original design.
- [docs/REVIEW.md](docs/REVIEW.md) - the independent review and what was fixed.
- `vignette("sarforms")` - simulated patterns, and what an AICc table does and does
  not tell you.

## Reproduce the checks

```sh
R CMD build .
R CMD check --no-manual sarforms_0.1.0.tar.gz     # Status: OK
Rscript -e 'testthat::test_local(".")'            # 107 assertions, 27 test blocks
```

The literature scan that justified the model set is reproducible:

```sh
python3 inst/scripts/literature_scan.py           # writes one JSON record per paper
```

## Citation

If this helps in a paper, cite the models you used (the help pages list the
primary reference for each) rather than the package. The package itself:

```
Cararo E (2026) sarforms: species-area relationship functions used in ecology.
R package version 0.1.0. https://github.com/emanuelcararo/test-r-package
```

## License

MIT.
