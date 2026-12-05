#' sarforms: species-area relationship functions used in ecology
#'
#' @description Closed-form species-area relationship (SAR) functions that
#'   dominate the ecology literature of the last decade, with a small fitting
#'   and comparison layer on top.
#'
#'   There are three things you can do with the package:
#'
#'   * **Evaluate** a curve: `sar_power(area, c = 5, z = 0.3)`. Every model in
#'     `sar_forms()` has a matching `sar_*()` function.
#'   * **Fit** one model to your data: `sar_fit(area, species, "power")`.
#'   * **Compare** models on one AICc table: `sar_multifit(area, species)`.
#'
#' @section Model functions:
#' All model functions take a numeric vector of `area` first, then the model's
#' own parameters, and return a numeric vector the same length. They are
#' vectorised, do no validation and no fitting: at `area = 0` the models behave
#' as their mathematics dictates (`sar_power(0)` is 0, `sar_logarithmic(0)` is
#' `-Inf`), which is not an error. Validation lives in [sar_fit()] and
#' [sar_data()].
#'
#' @section Units and comparability:
#' `area` is never converted between units. The power model's exponent `z` is
#' scale-free, so it is comparable across studies; its intercept `c` is not,
#' and a `c` from a study measuring area in hectares is not the `c` from a
#' study measuring km2. This is the single most common misreading of a
#' published SAR.
#'
#' @seealso [sar_forms()], [sar_fit()], [sar_multifit()]
#' @keywords internal
"_PACKAGE"
