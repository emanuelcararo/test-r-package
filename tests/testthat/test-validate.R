test_that("sar_data returns a frame sorted by area", {
  d <- sar_data(c(100, 1, 10), c(30, 5, 12))
  expect_equal(d$A, c(1, 10, 100))
  expect_equal(d$S, c(5, 12, 30))
})

test_that("bad data stops with a message, never drops rows", {
  expect_error(sar_data(c(1, NA, 10), c(1, 2, 3)), "must be finite")
  expect_error(sar_data(c(1, 10, 10), c(1, NA, 3)), "must be finite")
  expect_error(sar_data(c(0, 1, 10), c(1, 2, 3)), "must be > 0")
  expect_error(sar_data(c(-1, 1, 10), c(1, 2, 3)), "must be > 0")
  expect_error(sar_data(c(1, 10), c(1, -2)), "must be >= 0")
  expect_error(sar_data(c(1, 2, 3), c(1, 2)), "length")
  expect_error(sar_data(c(1, 1, 1), c(1, 2, 3)), "distinct")
  expect_error(sar_data(c(1, 2, 3), c(7, 7, 7)), "identical")
  expect_error(sar_data(c(1, 2), c(1, 2)), "distinct")   # 2 points define any 2-parameter curve
  expect_error(sar_data("a", 1), "numeric")
  expect_error(sar_data(data.frame(A = 1:3, S = 1:3), 1:3), "separate numeric")
})

test_that("duplicate area-richness pairs are allowed, not an error", {
  d <- sar_data(c(1, 1, 10, 100), c(5, 5, 12, 30))
  expect_equal(nrow(d), 4)
})

test_that("a model needing more parameters than points is rejected", {
  # beta_p has 4 parameters, so 5 points cannot fit it (n must exceed k + 1)
  A <- c(1, 10, 100, 1000, 5000)
  S <- c(5, 20, 50, 80, 95)
  expect_error(sar_fit(A, S, "beta_p"), "at least 6 points")
  expect_error(sar_fit(A, S, "beta_p"), "beta_p")
})
