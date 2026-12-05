# Sigmoid SAR functions: an initial convex rise, an inflection point, and an
# asymptote. These are the shapes used when richness is sampled across a wide
# enough range of areas that the curve clearly bends.

#' Logistic species-area relationship
#'
#' `S = d / (1 + exp(-z * area + c))`. The standard three-parameter logistic:
#' sigmoid in linear area, asymptote `d`, inflection where `z * area = c`.
#'
#' @inheritParams sar_linear
#' @param d Asymptote (maximum richness). Positive.
#' @param c Location of the inflection point on the `z * area` scale.
#' @param z Steepness of the rise. Positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Ratkowsky DA (1990) *Handbook of Nonlinear Regression Models*.
#'   Marcel Dekker; Tjorve E (2003) Shapes and functions of species-area
#'   curves. *Journal of Biogeography* 30:331-351.
#' @examples
#' sar_logistic(c(1, 10, 100), d = 100, c = 4, z = 0.1)
#' @export
sar_logistic <- function(area, d, c, z) {
  d / (1 + exp(-z * area + c))
}

#' He-Legendre species-area relationship
#'
#' `S = d / (c + area^-z)`. A sigmoid that starts at zero and saturates at
#' `d / c`, very steep at small areas. Note that this is the same mathematical
#' family as [sar_morgan_mercer_flodin()] and [sar_lomolino()], only
#' reparameterised: `d/(c + A^-z) = (d/c) / (1 + (1/c) A^-z)`. The separate name
#' is kept because the literature cites it separately, but in a comparison table
#' the three will fit identically and should never be read as independent
#' evidence for "a sigmoid".
#'
#' @inheritParams sar_logistic
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references He F, Legendre P (1996) On species-area relations. *American
#'   Naturalist* 148:719-737.
#' @examples
#' sar_he_legendre(c(1, 10, 100), d = 100, c = 1, z = 1)
#' @export
sar_he_legendre <- function(area, d, c, z) {
  d / (c + area^(-z))
}

#' Chapman-Richards species-area relationship
#'
#' `S = d * (1 - exp(-z * area))^c`. A negative exponential raised to a power,
#' which turns the simple saturating curve into a sigmoid when `c > 1`.
#'
#' @inheritParams sar_logistic
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Flather CH (1996) Fitting species-accumulation functions and
#'   assessing regional land-use impacts on avian diversity. *Journal of
#'   Biogeography* 23:155-168.
#' @examples
#' sar_chapman_richards(c(1, 10, 100), d = 100, z = 0.05, c = 2)
#' @export
sar_chapman_richards <- function(area, d, z, c) {
  d * (1 - exp(-z * area))^c
}

#' Weibull-3 species-area relationship
#'
#' `S = d * (1 - exp(-c * area^z))`. The cumulative Weibull distribution with
#' three parameters: a shape parameter `z` on area as well as an asymptote `d`.
#'
#' @inheritParams sar_chapman_richards
#' @param c Rate parameter of the Weibull. Positive.
#' @param z Shape parameter: `z > 1` gives a sigmoid, `z = 1` the negative
#'   exponential, `z < 1` a convex curve. Positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Tjorve E (2003) Shapes and functions of species-area curves.
#'   *Journal of Biogeography* 30:331-351.
#' @examples
#' sar_weibull3(c(1, 10, 100), d = 100, c = 0.01, z = 1.2)
#' @export
sar_weibull3 <- function(area, d, c, z) {
  d * (1 - exp(-c * area^z))
}

#' Weibull-4 species-area relationship
#'
#' `S = d * (1 - exp(-c * area^z))^f`. The four-parameter Weibull adds an extra
#' shape exponent `f` to Weibull-3, which lets the curve start more slowly than
#' any of the three-parameter models allow.
#'
#' @inheritParams sar_weibull3
#' @param f Additional shape exponent. Positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Tjorve E (2003) Shapes and functions of species-area curves.
#'   *Journal of Biogeography* 30:331-351.
#' @examples
#' sar_weibull4(c(1, 10, 100), d = 100, c = 0.01, z = 1.2, f = 2)
#' @export
sar_weibull4 <- function(area, d, c, z, f) {
  d * (1 - exp(-c * area^z))^f
}

#' Morgan-Mercer-Flodin (Hill) species-area relationship
#'
#' `S = d / (1 + c * area^-z)`. A sigmoid with asymptote `d` that starts at
#' zero and approaches the ceiling hyperbolically: the Hill function of enzyme
#' kinetics applied to richness. This is the same curve as
#' [sar_he_legendre()] and [sar_lomolino()] under a different parameterisation
#' (`d/(1 + c A^-z)` with `c = 1/c_he` and `d = d_he/c_he`), so all three fit
#' identically and their Akaike weights are not independent.
#'
#' @inheritParams sar_he_legendre
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Morgan PH, Mercer LP, Flodin NW (1975) General model for
#'   nutritional responses of rats to amino acids. *Journal of Nutrition*
#'   105:929-935; Tjorve E (2003).
#' @examples
#' sar_morgan_mercer_flodin(c(1, 10, 100), d = 100, c = 10, z = 1.5)
#' @export
sar_morgan_mercer_flodin <- function(area, d, c, z) {
  d / (1 + c * area^(-z))
}

#' Gompertz species-area relationship
#'
#' `S = d * exp(-exp(-z * (area - c)))`. An asymmetric sigmoid: it rises faster
#' than it flattens, so it can fit richness that jumps early and then creeps
#' towards the asymptote `d`.
#'
#' @inheritParams sar_logistic
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Tjorve E (2003) Shapes and functions of species-area curves.
#'   *Journal of Biogeography* 30:331-351; Winsor CP (1932) The Gompertz curve
#'   as a growth curve. *PNAS* 18:1-8.
#' @examples
#' sar_gompertz(c(1, 10, 100), d = 100, z = 0.05, c = 20)
#' @export
sar_gompertz <- function(area, d, z, c) {
  d * exp(-exp(-z * (area - c)))
}

#' Cumulative beta-P species-area relationship
#'
#' `S = d * (1 - (1 + (area / c)^z)^-f)`. The four-parameter model with the
#' most flexible sigmoid shape of the standard set: `d` is the asymptote, `c`
#' the scale, `z` and `f` the two shape parameters. It is the most
#' parameter-hungry model here and needs the most data to be identifiable.
#'
#' @inheritParams sar_weibull4
#' @param c Scale parameter (area units). Positive.
#' @param z First shape parameter. Positive.
#' @param f Second shape parameter. Positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Tjorve E (2003) Shapes and functions of species-area curves.
#'   *Journal of Biogeography* 30:331-351.
#' @examples
#' sar_beta_p(c(1, 10, 100), d = 100, c = 10, z = 1.5, f = 2)
#' @export
sar_beta_p <- function(area, d, c, z, f) {
  d * (1 - (1 + (area / c)^z)^(-f))
}
