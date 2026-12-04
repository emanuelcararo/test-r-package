# Bundled example data. Synthetic and deterministic on purpose: no RNG, no
# licence question, and the expected fit is known in advance.

#' Small deterministic species-area dataset
#'
#' @description Twelve islands spanning five orders of magnitude of area, with
#'   richness generated from a power model (`c = 12`, `z = 0.30`) and a fixed
#'   multiplicative deviation. No random numbers are used, so every run of the
#'   examples gives the same numbers on every machine.
#' @return A data.frame with columns `area` (km2, rounded to 3 decimals) and
#'   `species` (richness, integer).
#' @details The data are synthetic and are meant for examples and tests, not
#'   for ecological inference. The power model fitted to them recovers
#'   `z` close to 0.30 because that is how they were built.
#' @examples
#' d <- sar_demo()
#' head(d)
#' fit <- sar_fit(d$area, d$species, "power")
#' coef(fit)["z"]
#' @export
sar_demo <- function() {
  area <- exp(seq(log(0.1), log(5000), length.out = 12))
  # fixed multipliers: a small, hand-set deviation instead of rnorm()
  mult <- c(0.97, 1.06, 0.94, 1.03, 1.09, 0.92,
            1.01, 0.96, 1.04, 0.99, 1.07, 0.93)
  data.frame(
    area = round(area, 3),
    species = round(12 * area^0.30 * mult)
  )
}
