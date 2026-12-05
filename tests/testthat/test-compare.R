test_that("multifit returns one ranked row per model, weights summing to 1", {
  d <- sar_demo()
  mf <- sar_multifit(d$area, d$species, models = c("power", "logarithmic", "monod"))
  expect_s3_class(mf, "sar_multifit")
  expect_equal(nrow(mf$table), 3)
  expect_equal(names(mf$table),
               c("model", "k", "rss", "aic", "aicc", "delta", "weight", "r2", "converged", "at_bound"))
  expect_equal(sum(mf$table$weight), 1)
  # sorted by AICc, best first
  expect_equal(mf$table$aicc, sort(mf$table$aicc))
  expect_equal(mf$table$delta[1], 0)
  expect_true(all(diff(mf$table$delta) >= 0))
  expect_equal(sar_best(mf), mf$table$model[1])
})

test_that("the default fits every model in the registry", {
  d <- sar_demo()
  mf <- sar_multifit(d$area, d$species)
  expect_equal(nrow(mf$table), nrow(sar_forms()))
  expect_equal(sum(mf$table$converged), nrow(mf$table))
  expect_equal(sum(mf$table$weight), 1)
  expect_length(mf$fits, nrow(mf$table))
})

test_that("delta AICc is the difference from the best model", {
  d <- sar_demo()
  mf <- sar_multifit(d$area, d$species, models = c("power", "linear"))
  expect_equal(mf$table$delta, mf$table$aicc - min(mf$table$aicc))
})

test_that("Akaike weights are the standard exp(-delta/2) share", {
  d <- sar_demo()
  mf <- sar_multifit(d$area, d$species, models = c("power", "monod", "linear"))
  w <- exp(-0.5 * mf$table$delta)
  expect_equal(mf$table$weight, w / sum(w))
})

test_that("sort_by changes the row order, not the weights", {
  d <- sar_demo()
  by_aicc <- sar_multifit(d$area, d$species, models = c("power", "logarithmic", "monod"))
  by_r2 <- sar_multifit(d$area, d$species, models = c("power", "logarithmic", "monod"),
                        sort_by = "R2")
  # sorted by r2, descending
  expect_true(all(diff(by_r2$table$r2) <= 1e-12))
  # the ranking by R2 need not agree with AICc, but the numbers must not change
  expect_equal(sort(by_aicc$table$aicc), sort(by_r2$table$aicc))
  expect_equal(sort(by_aicc$table$model), sort(by_r2$table$model))
  # sar_best still means "lowest AICc", wherever that row sits
  expect_equal(sar_best(by_r2), by_aicc$table$model[1])
  expect_error(sar_multifit(d$area, d$species, sort_by = "BIC"), "arg")
})

test_that("models that cannot be fitted get an NA row, and weights skip them", {
  A <- c(1, 10, 100, 1000, 5000)    # 5 points
  S <- c(5, 20, 50, 80, 95)
  mf <- sar_multifit(A, S, models = c("power", "beta_p"))
  expect_equal(nrow(mf$table), 2)
  bp <- mf$table[mf$table$model == "beta_p", ]
  expect_false(bp$converged)
  expect_true(is.na(bp$aicc))
  expect_true(is.na(bp$weight))
  # delta and weight are computed on the one estimable model
  pw <- mf$table[mf$table$model == "power", ]
  expect_true(pw$converged)
  expect_equal(pw$delta, 0)
  expect_equal(pw$weight, 1)
})

test_that("unknown model names are rejected", {
  d <- sar_demo()
  expect_error(sar_multifit(d$area, d$species, models = c("power", "nope")),
               "unknown model")
  expect_error(sar_multifit(d$area, d$species, models = character(0)), "character")
})

test_that("print shows the ranking and flags failures", {
  d <- sar_demo()
  mf <- sar_multifit(d$area, d$species, models = c("power", "linear"))
  expect_output(print(mf), "SAR model comparison")
  expect_output(print(mf), "ranked by AICc")
})

test_that("sar_best needs a multifit object", {
  expect_error(sar_best(list()), "sar_multifit")
})
