# ADR-001: Registry-driven architecture with one function per model as the public API

**Status:** Accepted

## Context

The package must expose 22 SAR models, fit them, compare them, and keep the model
metadata (number of parameters, formula, whether it has an asymptote) consistent across
evaluation, fitting, printing and comparison. Three structures were possible.

## Decision

A single internal registry, `.sar_registry()`, is the one source of truth: a named list
where each entry holds the model function, its parameter names, its formula as a string,
its fitting bounds and its deterministic starting values. Everything else — `sar_fit()`,
`sar_multifit()`, `sar_forms()`, `print()`, `summary()` — reads the registry.

The public API is nevertheless **one explicit exported function per model**
(`sar_power()`, `sar_logarithmic()`, ...), implemented as a thin wrapper that forwards
named arguments to the registry entry.

```
                       +----------------------+
   sar_power(A, c, z) ->| registry entry       |
   sar_monod(A, d, c) ->|  $fn  $params        |--> formals / bounds / starts
   sar_betap(A, ...) -->|  $formula $starts    |
                       +----------+-----------+
                                  |
             sar_fit() -----------+----------- sar_multifit()
                                  |
                          print / summary / plot
```

## Consequences

- **Positive:** adding a model means adding one registry entry and one wrapper; every
  downstream feature (fit, compare, print, docs table) picks it up with no edit.
- **Positive:** users get tab-completion and readable `?sar_power` help, not
  `sar_model("power")`.
- **Positive:** the formula string printed in output cannot drift from the code that
  computes it, because both live in the same entry and a test compares the two.
- **Negative:** 22 near-identical wrappers are boring, repetitive code.
- **Negative:** the registry is a list of closures, so `str()` on it is noisy to debug.
- **Follow-up:** if the model count grows past ~40, generate the wrappers from the
  registry at build time.

## Alternatives considered

1. **A single dispatcher, `sar_model(area, model = "power", ...)`.** Rejected: the
   argument list becomes `...` and users lose both autocomplete and signature
   documentation; every call needs a string that R cannot check.
2. **S3 classes per model (`sar_power()` returning a class).** Rejected: each model is a
   pure closed-form function of area and parameters; wrapping it in an object adds
   ceremony with no state to carry.

## References

- `docs/SPEC.md`
- Matthews et al. (2019) `sars`: an R package for fitting SAR models — the same
  registry insight, reached independently here.
