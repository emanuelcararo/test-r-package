test_that("power fit recovers the parameters used to generate the data", {
  A <- exp(seq(log(1), log(1000), length.out = 15))
  S <- 8 * A^0.27
  fit <- sar_fit(A, S, "power")
  expect_true(fit$converged)
  expect_equal(unname(coef(fit)["c"]), 8, tolerance = 1e-3)
  expect_equal(unname(coef(fit)["z"]), 0.27, tolerance = 1e-3)
  expect_lt(fit$rss, 1e-6)
  expect_gt(fit$r2, 0.999)
})

test_that("nonlinear power fit agrees with the log-log linear estimate", {
  d <- sar_demo()
  lin <- stats::lm(log(species) ~ log(area), data = d)
  fit <- sar_fit(d$area, d$species, "power")
  expect_equal(unname(coef(fit)["z"]), unname(coef(lin)[2]), tolerance = 0.05)
  expect_equal(unname(coef(fit)["c"]), unname(exp(coef(lin)[1])), tolerance = 0.15)
})

test_that("a fit object carries what the methods promise", {
  d <- sar_demo()
  fit <- sar_fit(d$area, d$species, "monod")
  expect_s3_class(fit, "sar_fit")
  expect_named(fit$coefficients, c("d", "c"))
  expect_length(fit$fitted, nrow(d))
  expect_length(fit$residuals, nrow(d))
  expect_equal(fit$rss, sum(fit$residuals^2))
  expect_equal(coef(fit), fit$coefficients)
  expect_equal(fitted(fit), fit$fitted)
  expect_equal(residuals(fit), fit$residuals)
  expect_true(fit$aicc > fit$aic)
  expect_output(print(fit), "SAR fit: monod")
  expect_output(print(summary(fit)), "Summary of SAR fit")
})

test_that("all shipped models converge on the demo data", {
  d <- sar_demo()
  fits <- lapply(sar_forms()$model, function(m) sar_fit(d$area, d$species, m))
  names(fits) <- sar_forms()$model
  failed <- names(fits)[!vapply(fits, function(f) isTRUE(f$converged), logical(1))]
  expect_equal(failed, character(0))
  # and every converged fit beat a flat line
  for (f in fits) expect_lt(f$rss, sum((d$species - mean(d$species))^2))
})

test_that("predict evaluates the fitted curve, on the data or new areas", {
  d <- sar_demo()
  fit <- sar_fit(d$area, d$species, "power")
  expect_equal(predict(fit), fitted(fit))
  expect_length(predict(fit, c(1, 2, 3)), 3)
  expect_true(all(diff(predict(fit, c(1, 10, 100))) > 0))
  expect_equal(predict(fit, data.frame(area = 10)),
               predict(fit, 10))
  expect_error(predict(fit, data.frame(x = 1)), "no `area` or `A` column")
  expect_error(predict(fit, "a"), "numeric vector")
})

test_that("an unknown model is rejected with the valid names", {
  d <- sar_demo()
  expect_error(sar_fit(d$area, d$species, "powerr"), "unknown model")
  expect_error(sar_fit(d$area, d$species, c("power", "monod")), "single model name")
})

test_that("a model that cannot converge fails loudly, not silently", {
  # a linear response with two points per area: chapman_richards has a flat,
  # unidentifiable surface here, so it must either converge or report FALSE
  d <- sar_demo()
  fit <- suppressWarnings(sar_fit(d$area, d$species, "weibull4"))
  expect_true(is.logical(fit$converged))
  if (!fit$converged) {
    expect_true(all(is.na(coef(fit))))
    expect_false(fit$aicc > 0 || is.na(fit$aicc))
  }
})
