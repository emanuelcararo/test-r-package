# Literature review: which SAR functions are actually used (2016-2026)

This document is the evidence base for the model set that ships in the package
(see `ADR-004`). It has two parts: a quantitative scan of open-access full texts,
and the qualitative record from the methodological reviews that define the
standard comparison sets.

Everything below is reproducible: `inst/scripts/literature_scan.py` re-runs the
scan and writes one JSON record per paper.

---

## 1. Method

**Source.** Europe PMC REST API (`/search`, `/fullTextXML`), restricted to
`FIRST_PDATE:[2016-01-01 TO 2026-12-31]` with the query

```
("species-area relationship" OR "species-area relationships"
 OR "species area relationship" OR "species-area relationships")
```

**Corpus.** 994 records match; 496 are open access with retrievable full text;
313 of those were parsed successfully (183 requests failed under load and are
excluded, so the sample is 63% of the open-access set). Of the 313, **289
mention a species-area relationship** and **189 actually fit or compare
models** ("AIC/AICc", "fitted", "model selection", "nls", "nonlinear").

**Measure.** For each paper, a model counts as used if its name or its
eponymous author appears in the full text, and separately if it appears in the
*same paragraph* as a species-area term. The same-paragraph count is the
precise one; the document count is the recall-oriented one.

### Caveats that must travel with these numbers

- **These are lower bounds for the power model.** A paper that writes
  "we fitted `S = cA^z`" without the word "power" or "Arrhenius" is not
  counted. In the same-paragraph column this is visible: power is the highest
  entry, but many of the 289 papers name no model at all.
- **"linear" is an upper bound.** The pattern `linear (function|model|
  regression|relationship)` matches any mention of linear regression, including
  regressions that have nothing to do with SAR shape. Read its 58.5% as
  "linear methods are mentioned", not "58.5% of papers fit a linear SAR".
- **Europe PMC is not the whole field.** It indexes open-access life-science
  literature well and the BES/Wiley ecology journals poorly, so the
  methodological core of the field (J. Biogeography, Ecography, Global Ecology
  and Biogeography) is under-represented. The qualitative section below
  corrects for that.
- **Author names inflate two rows.** "Lomolino" and "Kobayashi" are also
  prolific authors cited for other work; their counts are floors, not ceilings,
  in the opposite direction.

---

## 2. What the scan found

Percentages: of the 289 SAR papers (document / same paragraph), and of the 189
papers that actually fit models.

| model | document | same para | fitting | shipped as |
|---|---|---|---|---|
| linear | 58.5% | 18.0% | 67.7% | `sar_linear` |
| power (Arrhenius) | 39.4% | 31.5% | 50.8% | `sar_power` |
| logarithmic (Gleason) | 9.0% | 7.6% | 13.2% | `sar_logarithmic` |
| piecewise / breakpoint | 6.6% | 2.1% | 6.9% | **not shipped** (ADR-004) |
| exponential | 6.2% | 3.1% | 7.9% | `sar_negative_exponential`, `sar_exponential` shape |
| small-island effect | 5.2% | 4.5% | 7.4% | **not shipped** (ADR-004) |
| Monod / Michaelis-Menten | 4.5% | 1.4% | 5.3% | `sar_monod` |
| logistic | 3.5% | 1.0% | 4.8% | `sar_logistic`, `sar_he_legendre` |
| Weibull | 3.1% | 1.4% | 4.8% | `sar_weibull3`, `sar_weibull4` |
| negative exponential | 2.8% | 1.0% | 3.7% | `sar_negative_exponential` |
| Kobayashi | 1.7% | 1.4% | 1.6% | `sar_kobayashi` |
| persistence functions | 1.4% | 0.7% | 2.1% | `sar_persistence_1/2` |
| rational | 1.0% | 0.3% | 1.6% | `sar_rational` |
| Gompertz | 1.0% | 0.7% | 1.6% | `sar_gompertz` |
| extended power | 0.7% | 0.7% | 1.1% | `sar_extended_power_1/2` |
| asymptotic regression | 0.7% | 0.3% | 1.1% | `sar_asymptotic` |
| Chapman-Richards | 0.3% | 0.0% | 0.5% | `sar_chapman_richards` |
| beta-P | 0.3% | 0.0% | 0.5% | `sar_beta_p` |
| Lomolino | 0.3% | 0.0% | 0.5% | `sar_lomolino` |
| generalized logarithmic | 0% | 0% | 0% | `sar_generalized_logarithmic` |

The ordering is the one the reviews describe: **the power model dominates, the
logarithmic model is a clear second, Michaelis-Menten/Monod is the most used
model with an asymptote, and everything else is a long tail.** The generalized
logarithmic model scans at zero because it was published in 2023 and is still
rarely cited by name; it is shipped because it generalises the two dominant
models and resolves the choice between them.

---

## 3. What the reviews say (the qualitative record)

These are the sources that define the standard model sets, and they agree with
the scan on the ranking:

| Source | Claim |
|---|---|
| Tjorve (2003) *J. Biogeogr.* 30:331-351 | Reviews 20+ candidate functions; "the power and the exponential functions are by far the models that are best known and most frequently applied". Defines the table this package implements. |
| Tjorve (2009) *J. Biogeogr.* 36:1435-1445 | "Today, most ecologists still model SARs by fitting a linear model in log-log space, i.e. applying the power model". |
| Dengler (2009) *J. Biogeogr.* 36:728-744 | Compares 20 models on 12 datasets; reports the power model as the general default. |
| Matthews et al. (2019) *Ecography* 42:1-14 | The `sars` package: 20 models, the de facto comparison set that recent papers cite when they say "the standard models". |
| Carey, Boland & Keppel (2023) *Environ. Model. Assess.* 28:491-499 | Introduces the generalized logarithmic model; on 100 datasets the power law beat the semi-log in 68% of head-to-head comparisons, and an intermediate model won in 44%. |
| Passy et al. (2023) *Ecology* 104:e3917 | Freshwater SARs: compares logarithmic, power and Michaelis-Menten; power most frequent, logarithmic only at the smallest scales. |
| Steffens et al. (2025) *Ecol. Evol.* 15:e71928 | Compares 20 models with AICc: power best in the west, Monod followed by Kobayashi, logarithmic and negative exponential in the east. |
| Matthews et al. (2024) *PNAS* (global island SAR for plants) | Power model best supported for native richness (z = 0.32, R2 = 66%). |

Two facts from these sources shaped the design more than the percentages did:

1. **Model choice is data-dependent, not settled.** Power wins most often, but
   the second-best model changes by taxon and scale. That is why the package
   ships a comparison table instead of declaring a winner.
2. **The two-parameter power model is fitted as a log-log regression in most
   papers**, which is a different estimator from a nonlinear least-squares fit
   of the same equation. `sar_fit()` does the nonlinear fit; the test suite
   checks that it agrees with the log-log estimate to within 5% on the demo
   data, so the two literatures stay comparable.

---

## 4. From evidence to shipped models

Rule applied (ADR-004): ship a model if it is either in the dominant group
(power, logarithmic, Monod) or part of the standard 20-model comparison set that
recent papers cite. That yields 23 functions:

```
power family (7)      linear, power, power_rosenzweig,
                      extended_power_1, extended_power_2,
                      persistence_1, persistence_2
logarithmic (3)       logarithmic, kobayashi, generalized_logarithmic
asymptotic (5)        monod, negative_exponential, asymptotic,
                      rational, lomolino
sigmoid (8)           logistic, he_legendre, chapman_richards,
                      weibull3, weibull4, morgan_mercer_flodin,
                      gompertz, beta_p
```

Excluded, with reasons in ADR-004: piecewise/breakpoint models and the
small-island effect (a different data contract), sampling estimators (Coleman,
rarefaction), and Tjorve's six-parameter hybrid (its author restricts it to
nested sampling data, so it would be wrong for island SARs).

---

## References

- Carey M, Boland J, Keppel G (2023) Generalized logarithmic species-area
  relationship resolves the Arrhenius-Gleason debate. *Environmental Modeling &
  Assessment* 28:491-499. doi:10.1007/s10666-023-09873-6
- Dengler J (2009) Which function describes the species-area relationship best?
  *Journal of Biogeography* 36:728-744.
- Matthews TJ, Triantis KA, Whittaker RJ, Guilhaumon F (2019) `sars`: an R
  package for fitting, evaluating and comparing species-area relationship
  models. *Ecography* 42:1-14.
- Passy SI et al. (2023) On the shape and origins of the freshwater
  species-area relationship. *Ecology* 104:e3917.
- Steffens TS et al. (2025) Power through or keep looking? *Ecology and
  Evolution* 15:e71928.
- Tjorve E (2003) Shapes and functions of species-area curves: a review of
  possible models. *Journal of Biogeography* 30:331-351.
- Tjorve E (2009) Shapes and functions of species-area curves (II): a review of
  new models and parameterizations. *Journal of Biogeography* 36:1435-1445.
