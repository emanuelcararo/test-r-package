# The model registry: the single source of truth for every SAR in the package.
# Each entry carries the function, its parameter names and order, the formula
# as printed to the user, the fitting bounds, and a deterministic starting
# value generator. sar_fit(), sar_multifit(), sar_forms() and the print methods
# all read from here.

# -- start-value helpers -----------------------------------------------------

# log-log regression, the classic way to start a power model
.start_loglog <- function(area, species) {
  s <- pmax(species, 0.5)
  fit <- tryCatch(stats::lm(log(s) ~ log(area)), error = function(e) NULL)
  if (is.null(fit) || anyNA(stats::coef(fit))) {
    return(list(c = max(mean(s) / mean(area^0.3), 1e-6), z = 0.3))
  }
  cf <- unname(stats::coef(fit))
  # keep z admissible even when the regression slope is negative
  list(c = max(exp(cf[1]), 1e-6), z = min(max(cf[2], 1e-3), 5))
}

# asymptote guess: richness at the largest area, projected a little beyond it
.start_asym <- function(area, species) {
  o <- order(area)
  top <- mean(utils::tail(species[o], max(1L, ceiling(0.2 * length(species)))))
  max(top * 1.05, max(species) * 0.5, 1e-6)
}

# -- registry ----------------------------------------------------------------

.sar_registry <- function() {
  list(
    linear = list(
      params = c("b0", "b1"),
      fn = sar_linear,
      formula = "S = b0 + b1 * area",
      family = "linear", shape = "linear", asymptote = FALSE,
      lower = c(b0 = -Inf, b1 = -Inf), upper = c(b0 = Inf, b1 = Inf),
      start = function(a, s) {
        b1 <- stats::coef(stats::lm(s ~ a))[2]
        list(list(b0 = min(s) * 0.5, b1 = unname(b1)),
             list(b0 = min(s), b1 = 0.1 * max(s) / max(a)))
      },
      reference = "Connor & McCoy (1979) Am. Nat. 113:791"
    ),
    power = list(
      params = c("c", "z"),
      fn = sar_power,
      formula = "S = c * area^z",
      family = "power", shape = "convex", asymptote = FALSE,
      lower = c(c = 0, z = 1e-8), upper = c(c = Inf, z = 10),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(c = st$c, z = st$z),
             list(c = st$c * 2, z = max(st$z * 0.5, 0.05)),
             list(c = st$c / 2, z = min(st$z * 2, 5)))
      },
      reference = "Arrhenius (1921) J. Ecol. 9:95; Preston (1962) Ecology 43:185"
    ),
    power_rosenzweig = list(
      params = c("k", "c", "z"),
      fn = sar_power_rosenzweig,
      formula = "S = k + c * area^z",
      family = "power", shape = "convex", asymptote = FALSE,
      lower = c(k = -Inf, c = 0, z = 1e-8), upper = c(k = Inf, c = Inf, z = 10),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(k = min(s) * 0.5, c = st$c, z = st$z),
             list(k = 0, c = st$c, z = st$z))
      },
      reference = "Rosenzweig (1995) Species Diversity in Space and Time"
    ),
    extended_power_1 = list(
      params = c("c", "z", "d"),
      fn = sar_extended_power_1,
      formula = "S = c * area^(z * area^(-d))",
      family = "power", shape = "convex/sigmoid", asymptote = FALSE,
      lower = c(c = 0, z = 1e-8, d = -1), upper = c(c = Inf, z = 10, d = 1),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(c = st$c, z = st$z, d = 0.05),
             list(c = st$c, z = st$z, d = 0.3),
             list(c = st$c, z = st$z, d = -0.05))
      },
      reference = "Tjorve (2009) J. Biogeogr. 36:1435"
    ),
    extended_power_2 = list(
      params = c("c", "z", "d"),
      fn = sar_extended_power_2,
      formula = "S = c * area^(z - d / area)",
      family = "power", shape = "sigmoid", asymptote = FALSE,
      lower = c(c = 0, z = 1e-8, d = -1e6), upper = c(c = Inf, z = 10, d = 1e6),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(c = st$c, z = st$z, d = 0),
             list(c = st$c, z = st$z, d = stats::median(a)),
             list(c = st$c, z = st$z, d = -stats::median(a)))
      },
      reference = "Tjorve (2009) J. Biogeogr. 36:1435"
    ),
    persistence_1 = list(
      params = c("c", "z", "d"),
      fn = sar_persistence_1,
      formula = "S = c * area^z * exp(-d * area)",
      family = "power", shape = "convex with maximum", asymptote = FALSE,
      lower = c(c = 0, z = 1e-8, d = 0), upper = c(c = Inf, z = 10, d = Inf),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(c = st$c, z = st$z, d = 0.1 / stats::median(a)),
             list(c = st$c, z = st$z, d = 0),
             list(c = st$c * 10, z = st$z, d = 0.01 / stats::median(a)))
      },
      reference = "Plotkin et al. (2000) Nature 405:735"
    ),
    persistence_2 = list(
      params = c("c", "z", "d"),
      fn = sar_persistence_2,
      formula = "S = c * area^z * exp(-d / area)",
      family = "power", shape = "sigmoid", asymptote = FALSE,
      lower = c(c = 0, z = 1e-8, d = 0), upper = c(c = Inf, z = 10, d = Inf),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(c = st$c, z = st$z, d = 0.5 * stats::median(a)),
             list(c = st$c, z = st$z, d = 0.1 * stats::median(a)),
             list(c = st$c * 5, z = st$z, d = stats::median(a)))
      },
      reference = "Ulrich & Buszko (2003) Basic Appl. Ecol. 4:537"
    ),
    logarithmic = list(
      params = c("c", "z"),
      fn = sar_logarithmic,
      formula = "S = c + z * log(area)",
      family = "logarithmic", shape = "convex", asymptote = FALSE,
      lower = c(c = -Inf, z = -Inf), upper = c(c = Inf, z = Inf),
      start = function(a, s) {
        fit <- stats::lm(s ~ log(a))
        cf <- unname(stats::coef(fit))
        list(list(c = cf[1], z = cf[2]),
             list(c = min(s), z = max(diff(range(s)), 1)))
      },
      reference = "Gleason (1922) Ecology 3:158"
    ),
    kobayashi = list(
      params = c("c", "z"),
      fn = sar_kobayashi,
      formula = "S = c * log(1 + area / z)",
      family = "logarithmic", shape = "convex", asymptote = FALSE,
      lower = c(c = 1e-8, z = 1e-12), upper = c(c = Inf, z = Inf),
      start = function(a, s) {
        list(list(c = max(s), z = max(a) / 2),
             list(c = max(s) * 2, z = max(a) / 10),
             list(c = max(s) / 2, z = max(a) * 2))
      },
      reference = "Kobayashi (1975) Res. Popul. Ecol. 17:51"
    ),
    generalized_logarithmic = list(
      params = c("d", "z", "q"),
      fn = sar_generalized_logarithmic,
      formula = "ln_q(S) = d + z * log(area), p = 1 - q",
      family = "logarithmic", shape = "convex (interpolates semi-log to power)",
      asymptote = FALSE,
      lower = c(d = -Inf, z = -Inf, q = 0), upper = c(d = Inf, z = Inf, q = 1),
      start = function(a, s) {
        st <- .start_loglog(a, s)
        list(list(d = log(st$c), z = st$z, q = 0.5),
             list(d = log(st$c), z = st$z, q = 0.99),
             list(d = unname(stats::coef(stats::lm(s ~ log(a)))[1]),
                  z = unname(stats::coef(stats::lm(s ~ log(a)))[2]), q = 0.01))
      },
      reference = "Carey, Boland & Keppel (2023) Environ. Model. Assess. 28:491"
    ),
    monod = list(
      params = c("d", "c"),
      fn = sar_monod,
      formula = "S = d * area / (c + area)",
      family = "asymptotic", shape = "convex", asymptote = TRUE,
      lower = c(d = 0, c = 1e-12), upper = c(d = Inf, c = Inf),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = stats::median(a)),
             list(d = d, c = stats::median(a) / 4),
             list(d = d, c = stats::median(a) * 4))
      },
      reference = "Monod (1950); Clench (1979) J. Lepid. Soc. 33:216"
    ),
    negative_exponential = list(
      params = c("d", "z"),
      fn = sar_negative_exponential,
      formula = "S = d * (1 - exp(-z * area))",
      family = "asymptotic", shape = "convex", asymptote = TRUE,
      lower = c(d = 0, z = 1e-12), upper = c(d = Inf, z = Inf),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, z = 1.5 / max(a)),
             list(d = d, z = 0.5 / max(a)),
             list(d = d, z = 5 / max(a)))
      },
      reference = "Holdridge et al. (1971) Forest Environments in Tropical Life Zones"
    ),
    asymptotic = list(
      params = c("d", "c", "z"),
      fn = sar_asymptotic,
      formula = "S = d - c * z^area",
      family = "asymptotic", shape = "convex", asymptote = TRUE,
      lower = c(d = 0, c = 0, z = 1e-6), upper = c(d = Inf, c = Inf, z = 1 - 1e-6),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = d - min(s), z = 0.9),
             list(d = d, c = d * 0.8, z = 0.99),
             list(d = d * 1.5, c = d - min(s), z = 0.7))
      },
      reference = "Ratkowsky (1990) Handbook of Nonlinear Regression Models"
    ),
    rational = list(
      params = c("c", "z", "d"),
      fn = sar_rational,
      formula = "S = (c + z * area) / (1 + d * area)",
      family = "asymptotic", shape = "convex", asymptote = TRUE,
      lower = c(c = -Inf, z = -Inf, d = 1e-12), upper = c(c = Inf, z = Inf, d = Inf),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(c = min(s), z = d / max(a), d = 1 / max(a)),
             list(c = 0, z = d / stats::median(a), d = 1 / stats::median(a)))
      },
      reference = "Ratkowsky (1990); Tjorve (2003) J. Biogeogr. 30:331"
    ),
    lomolino = list(
      params = c("d", "b", "c"),
      fn = sar_lomolino,
      formula = "S = d / (1 + (c / area)^log(b))",
      family = "asymptotic", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, b = 1 + 1e-6, c = 1e-12), upper = c(d = Inf, b = 1e6, c = Inf),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, b = 2, c = stats::median(a)),
             list(d = d, b = 5, c = stats::median(a) / 2),
             list(d = d, b = 1.5, c = stats::median(a) * 2))
      },
      reference = "Lomolino (2000) J. Biogeogr. 27:17"
    ),
    logistic = list(
      params = c("d", "c", "z"),
      fn = sar_logistic,
      formula = "S = d / (1 + exp(-z * area + c))",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, c = -Inf, z = 1e-12), upper = c(d = Inf, c = Inf, z = Inf),
      start = function(a, s) {
        d <- .start_asym(a, s)
        m <- stats::median(a)
        list(list(d = d, c = 2, z = 4 / m),
             list(d = d, c = 0, z = 2 / m),
             list(d = d, c = 5, z = 8 / m))
      },
      reference = "Ratkowsky (1990); Tjorve (2003) J. Biogeogr. 30:331"
    ),
    he_legendre = list(
      params = c("d", "c", "z"),
      fn = sar_he_legendre,
      formula = "S = d / (c + area^(-z))",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, c = 1e-12, z = 1e-8), upper = c(d = Inf, c = Inf, z = 10),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = 1, z = 1),
             list(d = d, c = 0.1, z = 0.5),
             list(d = d, c = 10, z = 2))
      },
      reference = "He & Legendre (1996) Am. Nat. 148:719"
    ),
    chapman_richards = list(
      params = c("d", "z", "c"),
      fn = sar_chapman_richards,
      formula = "S = d * (1 - exp(-z * area))^c",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, z = 1e-12, c = 1e-6), upper = c(d = Inf, z = Inf, c = 1e3),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, z = 2 / max(a), c = 2),
             list(d = d, z = 2 / max(a), c = 1),
             list(d = d, z = 5 / max(a), c = 5))
      },
      reference = "Flather (1996) J. Biogeogr. 23:155"
    ),
    weibull3 = list(
      params = c("d", "c", "z"),
      fn = sar_weibull3,
      formula = "S = d * (1 - exp(-c * area^z))",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, c = 1e-12, z = 1e-8), upper = c(d = Inf, c = Inf, z = 10),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = 1 / max(a), z = 1),
             list(d = d, c = 0.1 / max(a), z = 1.5),
             list(d = d, c = 1 / max(a), z = 0.7))
      },
      reference = "Tjorve (2003) J. Biogeogr. 30:331"
    ),
    weibull4 = list(
      params = c("d", "c", "z", "f"),
      fn = sar_weibull4,
      formula = "S = d * (1 - exp(-c * area^z))^f",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, c = 1e-12, z = 1e-8, f = 1e-6),
      upper = c(d = Inf, c = Inf, z = 10, f = 1e3),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = 1 / max(a), z = 1, f = 2),
             list(d = d, c = 0.1 / max(a), z = 1.5, f = 1.5),
             list(d = d, c = 1 / max(a), z = 0.8, f = 3))
      },
      reference = "Tjorve (2003) J. Biogeogr. 30:331"
    ),
    morgan_mercer_flodin = list(
      params = c("d", "c", "z"),
      fn = sar_morgan_mercer_flodin,
      formula = "S = d / (1 + c * area^(-z))",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, c = 1e-12, z = 1e-8), upper = c(d = Inf, c = Inf, z = 10),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = stats::median(a), z = 1.5),
             list(d = d, c = stats::median(a) / 4, z = 1),
             list(d = d, c = stats::median(a) * 4, z = 2))
      },
      reference = "Morgan, Mercer & Flodin (1975) J. Nutr. 105:929"
    ),
    gompertz = list(
      params = c("d", "z", "c"),
      fn = sar_gompertz,
      formula = "S = d * exp(-exp(-z * (area - c)))",
      family = "sigmoid", shape = "sigmoid (asymmetric)", asymptote = TRUE,
      lower = c(d = 0, z = 1e-12, c = -Inf), upper = c(d = Inf, z = Inf, c = Inf),
      start = function(a, s) {
        d <- .start_asym(a, s)
        m <- stats::median(a)
        list(list(d = d, z = 3 / m, c = m),
             list(d = d, z = 1 / m, c = min(a)),
             list(d = d, z = 10 / m, c = max(a)))
      },
      reference = "Winsor (1932) PNAS 18:1; Tjorve (2003)"
    ),
    beta_p = list(
      params = c("d", "c", "z", "f"),
      fn = sar_beta_p,
      formula = "S = d * (1 - (1 + (area / c)^z)^(-f))",
      family = "sigmoid", shape = "sigmoid", asymptote = TRUE,
      lower = c(d = 0, c = 1e-12, z = 1e-8, f = 1e-6),
      upper = c(d = Inf, c = Inf, z = 10, f = 1e3),
      start = function(a, s) {
        d <- .start_asym(a, s)
        list(list(d = d, c = stats::median(a), z = 1.5, f = 2),
             list(d = d, c = stats::median(a) / 4, z = 1, f = 1),
             list(d = d, c = stats::median(a) * 4, z = 2, f = 4))
      },
      reference = "Tjorve (2003) J. Biogeogr. 30:331"
    )
  )
}

#' Table of the SAR models shipped in the package
#'
#' @description Returns one row per model with its number of parameters, the
#'   formula it implements, its shape family, whether it has an upper asymptote,
#'   and the primary reference. This is the registry that [sar_fit()] and
#'   [sar_multifit()] read, exposed so the model set is inspectable rather than
#'   hidden.
#' @param include_deprecated Ignored; present so future model retirements do not
#'   break callers.
#' @return A data.frame with one row per model and columns `model`, `k`,
#'   `formula`, `family`, `shape`, `asymptote`, `reference`.
#' @seealso [sar_fit()], [sar_multifit()]
#' @examples
#' forms <- sar_forms()
#' nrow(forms)
#' table(forms$family)
#' @export
sar_forms <- function(include_deprecated = FALSE) {
  reg <- .sar_registry()
  do.call(rbind, lapply(names(reg), function(nm) {
    e <- reg[[nm]]
    data.frame(
      model = nm,
      k = length(e$params),
      formula = e$formula,
      family = e$family,
      shape = e$shape,
      asymptote = e$asymptote,
      reference = e$reference,
      stringsAsFactors = FALSE
    )
  }))
}
