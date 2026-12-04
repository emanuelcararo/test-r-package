# Logarithmic-family SAR functions: richness grows linearly with log(area).

#' Logarithmic (Gleason) species-area relationship
#'
#' `S = c + z * log(area)`. The second most used SAR: a straight line in
#' semi-log space, historically the main rival of the power model. It has no
#' asymptote, so it keeps predicting new species as area grows.
#'
#' @inheritParams sar_linear
#' @param c Intercept: richness at log(area) = 0, i.e. area = 1.
#' @param z Increase in richness per unit of log(area). Must be positive for a
#'   rising curve.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Gleason HA (1922) On the relation between species and area.
#'   *Ecology* 3:158-162.
#' @examples
#' sar_logarithmic(c(1, 10, 100), c = 10, z = 12)
#' @export
sar_logarithmic <- function(area, c, z) {
  c + z * log(area)
}

#' Kobayashi logarithmic species-area relationship
#'
#' `S = c * log(1 + area / z)`. A logarithmic curve that passes through the
#' origin, unlike the Gleason form, so it predicts zero species at zero area
#' and is better behaved for very small areas.
#'
#' @inheritParams sar_logarithmic
#' @param c Multiplier on the logarithm.
#' @param z Scale for area inside the logarithm; must be positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Kobayashi S (1975) The species-area relation. I. A model for
#'   discrete distributions. *Research on Population Ecology* 17:51-58.
#' @examples
#' sar_kobayashi(c(1, 10, 100), c = 10, z = 10)
#' @export
sar_kobayashi <- function(area, c, z) {
  c * log(1 + area / z)
}

#' Generalized logarithmic (Carey) species-area relationship
#'
#' `ln_q(S) = d + z * log(area)`, where `ln_q` is the generalized logarithm
#' `(x^p - q^p) / p` with `p = 1 - q`. The extra parameter `q` slides the curve
#' between the two rival SARs: `q = 0` reproduces the Gleason semi-log model and
#' `q = 1` reproduces the Arrhenius power law. Values in between are the
#' intermediate SARs that the original paper found to fit best in about 44% of
#' 100 published datasets.
#'
#' @inheritParams sar_logarithmic
#' @param d Intercept of the generalized-log linear model.
#' @param z Slope on log(area); at `q = 1`, `exp(d)` is the power model's `c`
#'   and `z` is its exponent.
#' @param q Transformation parameter in `[0, 1]`. `0` = semi-log (Gleason),
#'   `1` = power law (Arrhenius).
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Carey M, Boland J, Keppel G (2023) Generalized logarithmic
#'   species-area relationship resolves the Arrhenius-Gleason debate.
#'   *Environmental Modeling & Assessment* 28:491-499.
#'   \doi{10.1007/s10666-023-09873-6}
#' @examples
#' # q = 0 is the Gleason form, q = 1 the Arrhenius form
#' sar_generalized_logarithmic(c(1, 10, 100), d = 10, z = 12, q = 0)
#' sar_generalized_logarithmic(c(1, 10, 100), d = log(5), z = 0.3, q = 1)
#' @export
sar_generalized_logarithmic <- function(area, d, z, q) {
  if (any(q < 0 | q > 1)) {
    warning("q outside [0, 1]: the model is defined but the shape is ",
            "extrapolated beyond the semi-log to power-law family", call. = FALSE)
  }
  p <- 1 - q
  y <- d + z * log(area)
  # q -> 1 is the power model: the generalized log degenerates to log()
  if (abs(p) < 1e-8) {
    return(exp(y))
  }
  out <- (q^p + p * y)^(1 / p)
  # the generalized inverse is undefined where the base is negative
  out[q^p + p * y < 0] <- NaN
  out
}
