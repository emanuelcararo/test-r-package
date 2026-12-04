# Fitting engine: deterministic multi-start bounded nls, one fit per call.

# AIC on the residual sum of squares scale. The additive constant
# n * (1 + log(2 * pi)) is omitted: it is identical for every model fitted to
# the same data, so differences and weights are unaffected.
.sar_aic <- function(rss, n, k) {
  if (!is.finite(rss) || rss <= 0) return(NA_real_)
  n * log(rss / n) + 2 * k
}

# Small-sample correction; NA when the correction is undefined (n - k - 1 <= 0).
.sar_aicc <- function(aic, n, k) {
  if (!is.finite(aic) || n - k - 1 <= 0) return(NA_real_)
  aic + (2 * k * (k + 1)) / (n - k - 1)
}

# Evaluate a model at a parameter vector, in registry order.
.sar_eval <- function(entry, area, par) {
  do.call(entry$fn, c(list(area = area), as.list(par)))
}

# One bounded nls attempt. Returns NULL on any failure (bad start, singular
# gradient, bounds violation); the caller tries the next start.
#
# Parameters whose declared lower bound is strictly positive are fitted on the
# log scale (u = log(p)). This puts a rate of 2e-4 and a shape of 2 on the same
# scale, which is what stops PORT's relative convergence test from reporting
# "false convergence" on the narrow-parameter models.
.sar_nls_once <- function(d, entry, start) {
  params <- entry$params
  lower <- entry$lower[params]
  upper <- entry$upper[params]
  pos <- names(lower)[lower > 0]
  start <- start[params]

  # push every start strictly inside its bounds and make it finite
  for (p in params) {
    lo <- lower[[p]]
    hi <- upper[[p]]
    v <- start[[p]]
    if (!is.finite(v)) {
      v <- if (is.finite(lo)) lo * 10 else if (is.finite(hi)) hi / 10 else 1
    }
    span <- if (is.finite(lo) && is.finite(hi)) hi - lo else max(1, abs(v))
    v <- min(max(v, lo + 1e-6 * span), hi - 1e-6 * span)
    start[[p]] <- v
  }

  u0 <- start
  for (p in pos) u0[[p]] <- log(start[[p]])
  lo_u <- lower
  hi_u <- upper
  for (p in pos) {
    lo_u[[p]] <- if (is.finite(lower[[p]])) log(lower[[p]]) else -Inf
    hi_u[[p]] <- if (is.finite(upper[[p]])) log(upper[[p]]) else Inf
  }

  fw <- function(area, ...) {
    u <- list(...)
    # nls calls the model positionally, in the order the formula names them,
    # so bind the parameters by position rather than by name.
    if (length(u) != length(params)) {
      stop("internal error: model called with ", length(u), " parameters, expected ",
           length(params), call. = FALSE)
    }
    names(u) <- params
    vals <- vector("list", length(params))
    names(vals) <- params
    for (nm in params) {
      vals[[nm]] <- if (nm %in% pos) exp(u[[nm]]) else u[[nm]]
    }
    do.call(entry$fn, c(list(area = area), vals))
  }
  env <- new.env(parent = environment(entry$fn))
  env$fw <- fw
  rhs <- paste0("fw(A", if (length(params)) paste0(", ", paste(params, collapse = ", ")) else "", ")")
  fml <- stats::as.formula(paste("S ~", rhs), env = env)

  fit <- tryCatch(
    suppressWarnings(stats::nls(
      formula = fml, data = d, start = u0,
      algorithm = "port", lower = lo_u, upper = hi_u,
      control = stats::nls.control(maxiter = 500, warnOnly = FALSE)
    )),
    error = function(e) NULL
  )
  if (!is.null(fit)) {
    u <- stats::coef(fit)
    if (!anyNA(u) && all(is.finite(u))) {
      cf <- u
      for (p in pos) cf[[p]] <- exp(u[[p]])
      rss <- sum(stats::residuals(fit)^2)
      if (all(is.finite(unlist(cf))) && is.finite(rss) && rss > 0) {
        return(list(coef = unlist(cf[params]), rss = rss, engine = "nls"))
      }
    }
  }

  # Fallback: L-BFGS-B on the same log-parameterisation. nls needs a good
  # gradient; the four-parameter Weibull and beta-P often have none, but a
  # quasi-Newton minimiser still finds the least-squares minimum.
  big <- 1e10
  lo_b <- ifelse(is.finite(unlist(lo_u)), unlist(lo_u), -big)
  hi_b <- ifelse(is.finite(unlist(hi_u)), unlist(hi_u), big)
  obj <- function(par) {
    names(par) <- params
    pr <- as.list(par)
    vals <- vector("list", length(params))
    names(vals) <- params
    for (nm in params) vals[[nm]] <- if (nm %in% pos) exp(pr[[nm]]) else pr[[nm]]
    pred <- tryCatch(do.call(entry$fn, c(list(area = d$A), vals)),
                     error = function(e) rep(NA_real_, nrow(d)))
    if (anyNA(pred) || any(!is.finite(pred))) return(.Machine$double.xmax / 1e10)
    sum((d$S - pred)^2)
  }
  opt <- tryCatch(
    suppressWarnings(stats::optim(unlist(u0), obj, method = "L-BFGS-B",
                                  lower = lo_b, upper = hi_b,
                                  control = list(maxit = 1000))),
    error = function(e) NULL
  )
  if (is.null(opt) || opt$convergence != 0 || !is.finite(opt$value) || opt$value <= 0) {
    return(NULL)
  }
  u <- opt$par
  names(u) <- params
  cf <- u
  for (p in pos) cf[[p]] <- exp(u[[p]])
  if (any(!is.finite(cf))) return(NULL)
  list(coef = unlist(cf[params]), rss = unname(opt$value), engine = "lbfgsb")
}

#' Fit a species-area relationship model
#'
#' @description Fits one of the SAR models in [sar_forms()] to an area /
#'   richness pair by bounded nonlinear least squares, using a small set of
#'   deterministic starting values. The best of the converged starts (lowest
#'   residual sum of squares) is returned.
#'
#' @param area Numeric vector of areas, all > 0 and finite.
#' @param species Numeric vector of species richness, all >= 0 and finite.
#' @param model Name of the model to fit, one of `sar_forms()$model`. Defaults
#'   to the power model, the most used in the literature.
#' @return An object of class `sar_fit`, a list with elements `model`,
#'   `formula`, `coefficients`, `fitted`, `residuals`, `rss`, `n`, `k`, `aic`,
#'   `aicc`, `r2`, `converged`, `data` and `starts` (number of starts tried and
#'   how many converged).
#' @details If no starting value converges, the function does not guess: it
#'   returns `converged = FALSE` with `NA` coefficients and a warning. Use
#'   [sar_multifit()] to fit many models at once and rank them.
#' @seealso [sar_multifit()], [sar_forms()], [predict.sar_fit()]
#' @examples
#' d <- sar_demo()
#' fit <- sar_fit(d$area, d$species, model = "power")
#' coef(fit)
#' summary(fit)
#' @export
sar_fit <- function(area, species, model = "power") {
  reg <- .sar_registry()
  if (!is.character(model) || length(model) != 1L || is.na(model)) {
    stop("`model` must be a single model name; see sar_forms()$model",
         call. = FALSE)
  }
  if (!model %in% names(reg)) {
    stop(sprintf("unknown model '%s'; valid names are: %s",
                 model, paste(names(reg), collapse = ", ")), call. = FALSE)
  }
  entry <- reg[[model]]
  d <- .check_sar_data(area, species, k = length(entry$params))

  starts <- entry$start(d$A, d$S)
  fits <- lapply(starts, function(s) .sar_nls_once(d, entry, s))
  ok <- !vapply(fits, is.null, logical(1))

  if (!any(ok)) {
    warning(sprintf("model '%s' did not converge from any of %d starting values",
                    model, length(starts)), call. = FALSE)
    return(.sar_fit_object(model, entry, d, coef = NULL, rss = NA_real_,
                           converged = FALSE, n_starts = length(starts),
                           n_converged = 0L))
  }
  best <- fits[[which(ok)[which.min(vapply(fits[ok], `[[`, numeric(1), "rss"))]]]

  .sar_fit_object(model, entry, d, coef = best$coef, rss = best$rss,
                  converged = TRUE, n_starts = length(starts),
                  n_converged = sum(ok))
}

# Assemble the classed fit object from coefficients and the data.
.sar_fit_object <- function(model, entry, d, coef, rss, converged,
                            n_starts, n_converged) {
  n <- nrow(d)
  k <- length(entry$params)
  if (isTRUE(converged)) {
    fitted_vals <- .sar_eval(entry, d$A, coef)
    residuals <- d$S - fitted_vals
    tss <- sum((d$S - mean(d$S))^2)
    r2 <- if (tss > 0) 1 - rss / tss else NA_real_
    aic <- .sar_aic(rss, n, k)
    aicc <- .sar_aicc(aic, n, k)
    names(fitted_vals) <- NULL
  } else {
    coef <- stats::setNames(rep(NA_real_, k), entry$params)
    fitted_vals <- rep(NA_real_, n)
    residuals <- rep(NA_real_, n)
    r2 <- aic <- aicc <- NA_real_
  }
  out <- list(
    model = model,
    formula = entry$formula,
    coefficients = coef,
    fitted = fitted_vals,
    residuals = residuals,
    rss = rss,
    n = n,
    k = k,
    aic = aic,
    aicc = aicc,
    r2 = r2,
    converged = isTRUE(converged),
    data = d,
    starts = c(tried = n_starts, converged = n_converged)
  )
  class(out) <- "sar_fit"
  out
}

#' Methods for fitted SAR models
#'
#' @description `print()`, `summary()`, `coef()`, `fitted()` and `residuals()`
#'   methods for the `sar_fit` objects returned by [sar_fit()]. See
#'   [predict.sar_fit()] and [plot.sar_fit()] for their own methods.
#' @name sar_fit-methods
#' @param x A `sar_fit` object.
#' @param object A `sar_fit` object.
#' @param ... Ignored.
#' @return `print()` and `summary()` return their input invisibly or a
#'   `summary.sar_fit` list; `coef()`, `fitted()` and `residuals()` return
#'   numeric vectors.
NULL

#' @rdname sar_fit-methods
#' @export
print.sar_fit <- function(x, ...) {
  cat(sprintf("SAR fit: %s\n", x$model))
  cat(sprintf("  %s\n", x$formula))
  if (!isTRUE(x$converged)) {
    cat("  did not converge: no coefficient estimates (see warning)\n")
    cat(sprintf("  n = %d, starts tried = %d\n", x$n, x$starts[["tried"]]))
    return(invisible(x))
  }
  cat("  coefficients:\n")
  for (nm in names(x$coefficients)) {
    cat(sprintf("    %-3s %10.4f\n", nm, x$coefficients[[nm]]))
  }
  cat(sprintf("  n = %d, k = %d, R2 = %.4f, AICc = %.2f\n",
              x$n, x$k, x$r2, x$aicc))
  cat(sprintf("  starts tried = %d, converged = %d\n",
              x$starts[["tried"]], x$starts[["converged"]]))
  invisible(x)
}

#' @rdname sar_fit-methods
#' @export
summary.sar_fit <- function(object, ...) {
  out <- list(
    model = object$model,
    formula = object$formula,
    coefficients = object$coefficients,
    n = object$n,
    k = object$k,
    rss = object$rss,
    r2 = object$r2,
    aic = object$aic,
    aicc = object$aicc,
    converged = object$converged
  )
  class(out) <- "summary.sar_fit"
  out
}

#' @rdname sar_fit-methods
#' @export
print.summary.sar_fit <- function(x, ...) {
  cat(sprintf("Summary of SAR fit: %s\n", x$model))
  cat(sprintf("  model:    %s\n", x$formula))
  cat(sprintf("  converged: %s\n", x$converged))
  if (isTRUE(x$converged)) {
    cat(sprintf("  n = %d, k = %d\n", x$n, x$k))
    cat(sprintf("  RSS = %.4g, R2 = %.4f\n", x$rss, x$r2))
    cat(sprintf("  AIC = %.3f, AICc = %.3f\n", x$aic, x$aicc))
    cat("  coefficients:\n")
    for (nm in names(x$coefficients)) {
      cat(sprintf("    %-3s %10.4f\n", nm, x$coefficients[[nm]]))
    }
  }
  invisible(x)
}

#' @rdname sar_fit-methods
#' @export
coef.sar_fit <- function(object, ...) object$coefficients

#' @rdname sar_fit-methods
#' @export
fitted.sar_fit <- function(object, ...) object$fitted

#' @rdname sar_fit-methods
#' @export
residuals.sar_fit <- function(object, ...) object$residuals

#' Predict species richness from a fitted SAR
#'
#' @description Evaluates the fitted model at new areas, or at the areas used
#'   for fitting when `newdata` is `NULL`. Prediction outside the fitted range
#'   of area is extrapolation and is returned without a warning, because SARs
#'   are routinely extrapolated for conservation; check the curve before you
#'   trust it.
#' @param object A `sar_fit` object.
#' @param newdata Numeric vector of new areas, or a data.frame with an `area`
#'   or `A` column.
#' @param ... Ignored.
#' @return A numeric vector of predicted richness.
#' @seealso [sar_fit()]
#' @examples
#' d <- sar_demo()
#' fit <- sar_fit(d$area, d$species, "power")
#' predict(fit, c(1, 1000))
#' @export
predict.sar_fit <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    return(.sar_eval(.sar_registry()[[object$model]], object$data$A,
                     object$coefficients))
  }
  if (is.data.frame(newdata)) {
    cols <- intersect(c("area", "A"), names(newdata))
    if (!length(cols)) {
      stop("`newdata` has no `area` or `A` column", call. = FALSE)
    }
    newdata <- newdata[[cols[1]]]
  }
  if (!is.numeric(newdata)) {
    stop("`newdata` must be a numeric vector of areas", call. = FALSE)
  }
  .sar_eval(.sar_registry()[[object$model]], as.numeric(newdata),
            object$coefficients)
}

#' Plot a fitted SAR curve
#'
#' @description Diagnostic plot: observed richness against area with the fitted
#'   curve drawn over it. `log = "xy"` gives the log-log view in which the
#'   power model is a straight line. This is not a publication figure.
#' @param x A `sar_fit` object.
#' @param log Which axes to log-transform, as in [graphics::plot.default()].
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @seealso [sar_fit()]
#' @examples
#' d <- sar_demo()
#' fit <- sar_fit(d$area, d$species, "power")
#' plot(fit, log = "xy")
#' @export
plot.sar_fit <- function(x, log = "", ...) {
  graphics::plot(x$data$A, x$data$S, log = log, pch = 19, col = "grey30",
                 xlab = "Area", ylab = "Species richness", ...)
  if (isTRUE(x$converged)) {
    grid_a <- exp(seq(log(min(x$data$A)), log(max(x$data$A)), length.out = 200))
    graphics::lines(grid_a, stats::predict(x, grid_a), col = "firebrick", lwd = 2)
    graphics::title(sub = sprintf("%s (AICc = %.2f)", x$model, x$aicc))
  }
  invisible(x)
}
