# Asymptotic (convex, saturating) SAR functions: S rises to a ceiling d.

#' Monod (Michaelis-Menten) species-area relationship
#'
#' `S = d * area / (c + area)`. A saturating curve: richness approaches the
#' asymptote `d`, and `c` is the area at which half of it is reached (the
#' half-saturation constant). Frequently used in the last decade because it is
#' the cheapest two-parameter model with an asymptote.
#'
#' @inheritParams sar_linear
#' @param d Asymptote: the maximum richness the curve approaches. Positive.
#' @param c Half-saturation area; positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Monod J (1950) La technique de culture continue. *Annales de
#'   l'Institut Pasteur* 79:390-410; Clench H (1979) How to make regional
#'   lists of butterflies. *Journal of the Lepidopterists' Society* 33:216-231.
#' @examples
#' sar_monod(c(1, 10, 100), d = 100, c = 10)
#' @export
sar_monod <- function(area, d, c) {
  d * area / (c + area)
}

#' Negative exponential species-area relationship
#'
#' `S = d * (1 - exp(-z * area))`. A saturating curve in linear area; it
#' reaches the asymptote `d` quickly and is the natural choice when richness
#' saturates within a narrow range of small areas.
#'
#' @inheritParams sar_monod
#' @param z Rate at which the asymptote is approached. Positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Holdridge LR, Grenke WC, Hatheway WH, et al. (1971) *Forest
#'   Environments in Tropical Life Zones*. Pergamon Press.
#' @examples
#' sar_negative_exponential(c(1, 10, 100), d = 100, z = 0.05)
#' @export
sar_negative_exponential <- function(area, d, z) {
  d * (1 - exp(-z * area))
}

#' Asymptotic regression species-area relationship
#'
#' `S = d - c * z^area`. An exponential approach to the asymptote `d` from
#' below, written as a regression with three parameters. `z` must lie in
#' `(0, 1)` for the curve to rise and saturate.
#'
#' @inheritParams sar_monod
#' @param c Difference between the asymptote and richness at area = 0. Positive.
#' @param z Decay base in `(0, 1)`; controls how fast the asymptote is reached.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Ratkowsky DA (1990) *Handbook of Nonlinear Regression Models*.
#'   Marcel Dekker.
#' @examples
#' sar_asymptotic(c(1, 10, 100), d = 100, c = 90, z = 0.9)
#' @export
sar_asymptotic <- function(area, d, c, z) {
  d - c * z^area
}

#' Rational species-area relationship
#'
#' `S = (c + z * area) / (1 + d * area)`. A three-parameter saturating curve
#' whose asymptote is `z / d`; it generalises the hyperbola and can start from
#' a non-zero richness at the origin.
#'
#' @inheritParams sar_asymptotic
#' @param z Numerator slope (species per unit area, before the denominator).
#' @param d Denominator slope; positive and non-zero.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Ratkowsky DA (1990) *Handbook of Nonlinear Regression Models*.
#'   Marcel Dekker; Tjorve E (2003) Shapes and functions of species-area
#'   curves. *Journal of Biogeography* 30:331-351.
#' @examples
#' sar_rational(c(1, 10, 100), c = 0, z = 10, d = 0.1)
#' @export
sar_rational <- function(area, c, z, d) {
  (c + z * area) / (1 + d * area)
}

#' Lomolino (sigmoid, asymptote at the origin of area) species-area relationship
#'
#' `S = d / (1 + (c / area)^log(b))`. A sigmoid curve that starts at zero, has an
#' inflection point and saturates at `d`. Written here in its numerically stable
#' form: the published `b^log(c/area)` is the same quantity as
#' `(c/area)^log(b)`. Since `(c/A)^log(b) = c^log(b) * A^-log(b)`, this is the
#' same family as [sar_morgan_mercer_flodin()] and [sar_he_legendre()]; the
#' Akaike weights of the three are not independent evidence.
#'
#' @inheritParams sar_asymptotic
#' @param b Shape parameter, positive and not 1; it sets how sharply the curve
#'   bends at the inflection point. Values above 1 give a sigmoid rise.
#' @param c Area at the inflection point. Positive.
#' @return A numeric vector the same length as `area`.
#' @family sar-forms
#' @references Lomolino MV (2000) Ecology's most general, yet protean pattern:
#'   the species-area relationship. *Journal of Biogeography* 27:17-26.
#' @examples
#' sar_lomolino(c(1, 10, 100), d = 100, b = 3, c = 10)
#' @export
sar_lomolino <- function(area, d, b, c) {
  d / (1 + exp(log(b) * log(c / area)))
}
