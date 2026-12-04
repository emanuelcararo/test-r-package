# Power-family SAR functions: S scales with A^z, with no upper asymptote.
# Each function is the closed form published in the cited source; none of them
# does any fitting or validation. Use sar_fit() for that.

#' Linear species-area relationship
#'
#' The simplest SAR: richness is a straight line in area. Included for
#' completeness and as the null model in a comparison table; it has no
#' biological justification beyond very small ranges of area.
#'
#' @param area Numeric vector of areas. Must be finite; for the power-family
#'   models the area scale is free but must be positive and consistent.
#' @param b0 Intercept (species at zero area, an extrapolation).
#' @param b1 Slope (species per unit area).
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Connor EF, McCoy ED (1979) The statistics and biology of the
#'   species-area relationship. *American Naturalist* 113:791-833.
#' @examples
#' sar_linear(c(1, 10, 100), b0 = 20, b1 = 0.5)
#' @export
sar_linear <- function(area, b0, b1) {
  b0 + b1 * area
}

#' Power (Arrhenius) species-area relationship
#'
#' `S = c * area^z`. The most frequently used SAR in the literature: a straight
#' line in log-log space. `z` is scale-free and typically 0.1-0.4 for islands;
#' `c` depends on the area unit and the taxon, so `c` values from different
#' studies are not comparable while `z` values are.
#'
#' @inheritParams sar_linear
#' @param c Intercept of the log-log fit; richness at area = 1 in the chosen
#'   unit. Must be positive.
#' @param z Exponent (slope of the log-log fit). Must be positive; values above
#'   about 1 are not observed in practice.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Arrhenius O (1921) Species and area. *Journal of Ecology*
#'   9:95-99. Preston FW (1962) The canonical distribution of commonness and
#'   rarity. *Ecology* 43:185-215.
#' @examples
#' sar_power(c(1, 10, 100), c = 5, z = 0.3)
#' @export
sar_power <- function(area, c, z) {
  c * area^z
}

#' Power model with an offset (Rosenzweig)
#'
#' `S = k + c * area^z`. A three-parameter power model in which `k` absorbs a
#' richness offset, so the curve no longer passes through the origin.
#'
#' @inheritParams sar_power
#' @param k Additive offset. May be negative.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Rosenzweig ML (1995) *Species Diversity in Space and Time*.
#'   Cambridge University Press.
#' @examples
#' sar_power_rosenzweig(c(1, 10, 100), k = -2, c = 5, z = 0.3)
#' @export
sar_power_rosenzweig <- function(area, k, c, z) {
  k + c * area^z
}

#' Extended power model 1
#'
#' `S = c * area^(z * area^(-d))`. The exponent itself decays (or grows, if `d`
#' is negative) with area, so the log-log curve can bend. It may develop an
#' inflection point for some parameter values.
#'
#' @inheritParams sar_power
#' @param d Shape parameter controlling how the exponent changes with area.
#'   May be negative.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Tjorve E (2009) Shapes and functions of species-area curves
#'   (II): a review of new models and parameterizations. *Journal of
#'   Biogeography* 36:1435-1445.
#' @examples
#' sar_extended_power_1(c(1, 10, 100), c = 5, z = 0.4, d = 0.05)
#' @export
sar_extended_power_1 <- function(area, c, z, d) {
  c * area^(z * area^(-d))
}

#' Extended power model 2
#'
#' `S = c * area^(z - d / area)`. An alternative way of letting the log-log
#' exponent vary with area; it can produce a sigmoid shape.
#'
#' @inheritParams sar_extended_power_1
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Tjorve E (2009) Shapes and functions of species-area curves
#'   (II): a review of new models and parameterizations. *Journal of
#'   Biogeography* 36:1435-1445; Gitay H, Roxburgh SH, Wilson JB (1991)
#'   Species-area relations in a New Zealand tussock grassland. *Journal of
#'   Vegetation Science* 2:643-648.
#' @examples
#' sar_extended_power_2(c(1, 10, 100), c = 5, z = 0.4, d = 1)
#' @export
sar_extended_power_2 <- function(area, c, z, d) {
  c * area^(z - d / area)
}

#' Persistence function 1
#'
#' `S = c * area^z * exp(-d * area)`. A power law multiplied by an exponential
#' decay: it rises as a power law at small areas and then bends over and can
#' decline at large areas.
#'
#' @inheritParams sar_extended_power_1
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Plotkin JB, Potts MD, Yu DW, et al. (2000) Predicting species
#'   diversity from tropical forests of known ages. *Nature* 405:735-737.
#' @examples
#' sar_persistence_1(c(1e-3, 1e-2, 1e-1), c = 500, z = 0.2, d = 1)
#' @export
sar_persistence_1 <- function(area, c, z, d) {
  c * area^z * exp(-d * area)
}

#' Persistence function 2
#'
#' `S = c * area^z * exp(-d / area)`. The power law is suppressed at small
#' areas by the `exp(-d/area)` term, which gives a sigmoid shape in log-log
#' space without an asymptote.
#'
#' @inheritParams sar_extended_power_1
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Ulrich W, Buszko J (2003) Species-area relationships of
#'   butterflies in Poland. *Basic and Applied Ecology* 4:537-554.
#' @examples
#' sar_persistence_2(c(1, 10, 100), c = 5, z = 0.3, d = 0.5)
#' @export
sar_persistence_2 <- function(area, c, z, d) {
  c * area^z * exp(-d / area)
}
