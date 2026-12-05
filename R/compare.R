# Model comparison: fit a set of models and rank them on one AICc table.

#' Fit and rank several SAR models
#'
#' @description Fits every requested model to the same data and returns one
#'   table sorted by AICc, with Delta-AICc and Akaike weights. This is the
#'   workflow the SAR literature uses for model selection: fit a set of
#'   candidate shapes, then compare them on the same response.
#'
#' @param area Numeric vector of areas, all > 0 and finite.
#' @param species Numeric vector of species richness, all >= 0 and finite.
#' @param models Character vector of model names to fit. Defaults to every
#'   model in [sar_forms()].
#' @param sort_by Column to sort the table by: `"AICc"` (default), `"AIC"` or
#'   `"R2"`.
#' @return An object of class `sar_multifit`: a list with `table` (the ranked
#'   data.frame described below), `fits` (the `sar_fit` objects, named by
#'   model), `data`, and `sort_by`. The table has columns `model`, `k`, `rss`,
#'   `aic`, `aicc`, `delta`, `weight`, `r2` and `converged`.
#' @details Models that fail to converge are kept in the table with `NA`
#'   statistics and `converged = FALSE`, so a model that cannot be fitted is
#'   visible rather than silently absent. `Delta` and `weight` are computed on
#'   the estimable models only; if no model is estimable, both are `NA`.
#' @seealso [sar_fit()], [sar_best()], [sar_forms()]
#' @examples
#' d <- sar_demo()
#' mf <- sar_multifit(d$area, d$species,
#'                    models = c("power", "logarithmic", "monod"))
#' mf$table
#' sar_best(mf)
#' @export
sar_multifit <- function(area, species, models = NULL, sort_by = "AICc") {
  sort_by <- match.arg(sort_by, c("AICc", "AIC", "R2"))
  reg <- .sar_registry()
  d <- .check_sar_data(area, species, k = 1L)
  if (is.null(models)) models <- names(reg)
  if (!is.character(models) || !length(models)) {
    stop("`models` must be a character vector of model names", call. = FALSE)
  }
  unknown <- setdiff(models, names(reg))
  if (length(unknown)) {
    stop(sprintf("unknown model(s): %s; valid names are: %s",
                 paste(unknown, collapse = ", "), paste(names(reg), collapse = ", ")),
         call. = FALSE)
  }

  fits <- lapply(models, function(m) {
    # a model with more parameters than the data can support is reported, not fitted
    if (nrow(d) < length(reg[[m]]$params) + 2L) return(NULL)
    # sar_fit() turns non-convergence into a value; an error escaping from it is a
    # real bug or a contract violation, so it is NOT swallowed here
    suppressWarnings(sar_fit(d$A, d$S, model = m))
  })
  names(fits) <- models

  rows <- lapply(models, function(m) {
    f <- fits[[m]]
    if (is.null(f)) {
      return(data.frame(model = m, k = length(reg[[m]]$params), rss = NA_real_,
                        aic = NA_real_, aicc = NA_real_, r2 = NA_real_,
                        converged = FALSE, at_bound = "", stringsAsFactors = FALSE))
    }
    data.frame(model = m, k = f$k, rss = f$rss, aic = f$aic, aicc = f$aicc,
               r2 = f$r2, converged = f$converged,
               at_bound = paste(f$at_bound, collapse = ","),
               stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)

  aicc <- tab$aicc
  best <- if (all(is.na(aicc))) NA_real_ else min(aicc, na.rm = TRUE)
  tab$delta <- aicc - best
  w <- rep(NA_real_, nrow(tab))
  if (!all(is.na(tab$delta))) {
    ok <- !is.na(tab$delta)
    w[ok] <- exp(-0.5 * tab$delta[ok]) / sum(exp(-0.5 * tab$delta[ok]))
  }
  tab$weight <- w

  key <- switch(sort_by,
                AICc = tab$aicc,
                AIC = tab$aic,
                R2 = -tab$r2)
  ord <- order(key, na.last = TRUE)
  tab <- tab[ord, c("model", "k", "rss", "aic", "aicc", "delta", "weight",
                    "r2", "converged", "at_bound")]
  rownames(tab) <- NULL

  out <- list(table = tab, fits = fits[ord], data = d, sort_by = sort_by)
  class(out) <- "sar_multifit"
  out
}

#' Name the best SAR model in a comparison
#'
#' @description Returns the model with the lowest AICc, which is the first row
#'   when the table is sorted by AICc (the default) but not necessarily when it
#'   is sorted by AIC or R2. Returns `NA` if no model converged.
#' @param object A `sar_multifit` object.
#' @return A single model name, or `NA_character_`.
#' @seealso [sar_multifit()]
#' @examples
#' d <- sar_demo()
#' mf <- sar_multifit(d$area, d$species, models = c("power", "monod"))
#' sar_best(mf)
#' @export
sar_best <- function(object) {
  if (!inherits(object, "sar_multifit")) {
    stop("`object` must come from sar_multifit()", call. = FALSE)
  }
  tab <- object$table
  if (all(is.na(tab$aicc))) return(NA_character_)
  tab$model[which.min(tab$aicc)]
}

#' @rdname sar_multifit
#' @param x A `sar_multifit` object.
#' @param ... Ignored.
#' @export
print.sar_multifit <- function(x, ...) {
  tab <- x$table
  cat(sprintf("SAR model comparison: %d models, n = %d, %d converged\n",
              nrow(tab), nrow(x$data), sum(tab$converged)))
  cat(sprintf("  ranked by %s; delta and weight on estimable models only\n", x$sort_by))
  show <- data.frame(
    model = tab$model,
    k = tab$k,
    AICc = round(tab$aicc, 2),
    delta = round(tab$delta, 2),
    weight = round(tab$weight, 3),
    R2 = round(tab$r2, 3),
    converged = tab$converged,
    at_bound = tab$at_bound,
    stringsAsFactors = FALSE
  )
  print(show, row.names = FALSE)
  if (!all(tab$converged)) {
    cat("  not converged: ", paste(tab$model[!tab$converged], collapse = ", "),
        "\n", sep = "")
  }
  invisible(x)
}

#' Plot the fitted curves of a model comparison
#'
#' @description Draws the observed points and the fitted curve of every
#'   converged model, with the best model highlighted. Grey curves that sit on
#'   top of each other are the useful message: many models fit equally well.
#' @param x A `sar_multifit` object.
#' @param log Which axes to log-transform, as in [graphics::plot.default()].
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @seealso [sar_multifit()]
#' @examples
#' d <- sar_demo()
#' mf <- sar_multifit(d$area, d$species, models = c("power", "logarithmic", "monod"))
#' plot(mf, log = "xy")
#' @export
plot.sar_multifit <- function(x, log = "", ...) {
  d <- x$data
  graphics::plot(d$A, d$S, log = log, pch = 19, col = "grey30",
                 xlab = "Area", ylab = "Species richness", ...)
  grid_a <- exp(seq(log(min(d$A)), log(max(d$A)), length.out = 200))
  best <- sar_best(x)
  for (m in x$table$model) {
    f <- x$fits[[m]]
    if (is.null(f) || !isTRUE(f$converged)) next
    is_best <- identical(m, best)
    graphics::lines(grid_a, stats::predict(f, grid_a),
                    col = if (is_best) "firebrick" else "grey70",
                    lwd = if (is_best) 2 else 1)
  }
  if (!is.na(best)) {
    graphics::title(sub = sprintf("best: %s", best), cex.sub = 0.8)
  }
  invisible(x)
}
