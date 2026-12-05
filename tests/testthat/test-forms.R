test_that("model functions return the hand-computed values", {
  A <- c(1, 10, 100)
  expect_equal(sar_power(A, c = 5, z = 0.5), c(5, 5 * 10^0.5, 50))
  expect_equal(sar_linear(A, b0 = 2, b1 = 3), c(5, 32, 302))
  expect_equal(sar_logarithmic(A, c = 10, z = 2), 10 + 2 * log(A))
  expect_equal(sar_power_rosenzweig(A, k = -1, c = 2, z = 1), c(1, 19, 199))
  expect_equal(sar_monod(c(10, 20), d = 100, c = 10), c(50, 100 * 20 / 30))
  expect_equal(sar_negative_exponential(0, d = 50, z = 1), 0)
  expect_equal(sar_asymptotic(c(0, 10), d = 100, c = 90, z = 0.5),
               c(10, 100 - 90 * 0.5^10))
  expect_equal(sar_rational(c(0, 10), c = 4, z = 2, d = 0.5), c(4, 24 / 6))
  expect_equal(sar_kobayashi(A, c = 3, z = 10), 3 * log(1 + A / 10))
  expect_equal(sar_logistic(0, d = 40, c = 0, z = 1), 20)
  expect_equal(sar_he_legendre(1, d = 40, c = 2, z = 1), 40 / 3)
  expect_equal(sar_chapman_richards(10, d = 50, z = 0.1, c = 2),
               50 * (1 - exp(-1))^2)
  expect_equal(sar_weibull3(4, d = 60, c = 0.5, z = 1), 60 * (1 - exp(-2)))
  expect_equal(sar_weibull4(4, d = 60, c = 0.5, z = 1, f = 2),
               60 * (1 - exp(-2))^2)
  expect_equal(sar_morgan_mercer_flodin(2, d = 30, c = 4, z = 2), 30 / (1 + 1))
  expect_equal(sar_gompertz(5, d = 80, z = 1, c = 5), 80 * exp(-1))
  expect_equal(sar_beta_p(10, d = 100, c = 10, z = 1, f = 2),
               100 * (1 - (1 + 1)^(-2)))
})

test_that("vectorised models keep the length of the area vector", {
  A <- c(0.5, 5, 50, 500)
  expect_length(sar_power(A, 3, 0.2), 4)
  expect_length(sar_beta_p(A, 100, 10, 1.5, 2), 4)
  expect_equal(sar_power(numeric(0), 3, 0.2), numeric(0))
})

test_that("power model is the Arrhenius log-log line", {
  A <- c(1, 10, 100, 1000)
  S <- 4 * A^0.25
  expect_equal(log(sar_power(A, 4, 0.25)), log(4) + 0.25 * log(A))
})

test_that("asymptotic models converge to d", {
  big <- 1e6
  expect_equal(sar_monod(big, d = 250, c = 1), 250, tolerance = 1e-3)
  expect_equal(sar_negative_exponential(big, d = 250, z = 1), 250, tolerance = 1e-3)
  expect_equal(sar_morgan_mercer_flodin(big, d = 250, c = 1, z = 1), 250,
               tolerance = 1e-3)
})

test_that("generalized logarithmic model reduces to Gleason at q = 0 and Arrhenius at q = 1", {
  A <- c(1, 10, 100)
  # q = 0: S = d + z log A, the Gleason semi-log model
  expect_equal(sar_generalized_logarithmic(A, d = 10, z = 12, q = 0),
               sar_logarithmic(A, c = 10, z = 12), tolerance = 1e-10)
  # q = 1: S = exp(d) * A^z, the Arrhenius power model
  expect_equal(sar_generalized_logarithmic(A, d = log(5), z = 0.3, q = 1),
               sar_power(A, c = 5, z = 0.3), tolerance = 1e-8)
})

test_that("model curves rise with area for admissible parameters", {
  A <- exp(seq(log(0.1), log(1000), length.out = 30))
  rising <- list(
    sar_power(A, 3, 0.3),
    sar_logarithmic(A, 5, 10),
    sar_kobayashi(A, 10, 10),
    sar_monod(A, 200, 5),
    sar_negative_exponential(A, 200, 0.01),
    sar_logistic(A, 200, 0, 0.01),
    sar_morgan_mercer_flodin(A, 200, 5, 1),
    sar_weibull3(A, 200, 0.01, 1),
    sar_lomolino(A, 200, 3, 5),
    sar_gompertz(A, 200, 0.02, 50)
  )
  for (y in rising) {
    expect_true(all(is.finite(y)))
    expect_true(all(diff(y) > 0))
  }
})

test_that("every model in the registry is reachable and self-consistent", {
  f <- sar_forms()
  expect_s3_class(f, "data.frame")
  expect_true(nrow(f) >= 20)
  expect_setequal(f$model, names(sarforms:::.sar_registry()))
  # every registry entry has a function whose formals match its declared params
  reg <- sarforms:::.sar_registry()
  for (nm in names(reg)) {
    e <- reg[[nm]]
    expect_true(is.function(e$fn))
    expect_equal(names(formals(e$fn))[-1], e$params)
    expect_true(all(e$params %in% names(e$lower)))
    expect_true(all(e$params %in% names(e$upper)))
    # the formula string names every parameter
    for (p in e$params) expect_true(grepl(p, e$formula, fixed = TRUE))
  }
})

test_that("the three Hill-family sigmoids are the same curve reparameterised", {
  # lomolino, he_legendre and morgan_mercer_flodin all reduce to d/(1 + c*A^-z).
  # Documented explicitly, so this test pins the claim the help pages make.
  A <- c(0.5, 5, 50, 500)
  mmf <- sar_morgan_mercer_flodin(A, d = 120, c = 30, z = 1.4)
  # d/(1 + c A^-z) = (d/c)/(1/c + A^-z): d_he = d / c and c_he = 1 / c
  he <- sar_he_legendre(A, d = 120 / 30, c = 1 / 30, z = 1.4)
  lom <- sar_lomolino(A, d = 120, b = exp(1.4), c = 30^(1 / 1.4))
  expect_equal(he, mmf, tolerance = 1e-8)
  expect_equal(lom, mmf, tolerance = 1e-8)
})

test_that("AIC matches stats::AIC on an nls fit, so it is on the standard scale", {
  d <- sar_demo()
  fit <- sar_fit(d$area, d$species, "monod")
  entry <- sarforms:::.sar_registry()[["monod"]]
  fw <- function(area, d_, c_) sarforms:::.sar_eval(entry, area, c(d = d_, c = c_))
  m <- stats::nls(S ~ fw(A, d, c), data = fit$data,
                  start = as.list(stats::coef(fit)))
  expect_equal(fit$aic, stats::AIC(m), tolerance = 1e-8)
  # AICc is the AIC plus the Burnham-Anderson correction with P = k + 1
  P <- fit$k + 1
  expect_equal(fit$aicc, fit$aic + 2 * P * (P + 1) / (fit$n - P - 1),
               tolerance = 1e-8)
})
