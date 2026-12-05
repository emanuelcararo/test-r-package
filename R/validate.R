# Input validation: one path, used by every entry point. Bad data is an error,
# never a silently dropped row (ADR-003).

# Coerce and validate the area/richness pair, returning the canonical
# two-column frame sorted by area. `k` is the number of parameters of the model
# about to be fitted; it sets the minimum sample size.
# `k` is the number of parameters of the model about to be fitted; it sets the
# minimum sample size. `model` is only used to make error messages specific.
.check_sar_data <- function(area, species, k = 1L, model = NULL) {
  if (missing(area) || missing(species)) {
    stop("both `area` and `species` are required", call. = FALSE)
  }
  if (is.data.frame(area) || is.matrix(area)) {
    stop("pass `area` and `species` as separate numeric vectors, not a table; ",
         "e.g. sar_fit(area = df$A, species = df$S)", call. = FALSE)
  }
  if (!is.numeric(area) || !is.numeric(species)) {
    stop("`area` and `species` must be numeric vectors", call. = FALSE)
  }
  if (length(area) != length(species)) {
    stop(sprintf("`area` has length %d but `species` has length %d",
                 length(area), length(species)), call. = FALSE)
  }
  if (length(area) < 2L) {
    stop("at least 2 data points are needed; got ", length(area), call. = FALSE)
  }
  bad <- which(!is.finite(area))
  if (length(bad)) {
    stop("`area` must be finite; NA, NaN or Inf at position(s): ",
         paste(utils::head(bad, 10), collapse = ", "), call. = FALSE)
  }
  bad <- which(!is.finite(species))
  if (length(bad)) {
    stop("`species` must be finite; NA, NaN or Inf at position(s): ",
         paste(utils::head(bad, 10), collapse = ", "), call. = FALSE)
  }
  bad <- which(area <= 0)
  if (length(bad)) {
    stop("`area` must be > 0 (log, `area^z` and `area^-d` are undefined at 0); ",
         "offending position(s): ", paste(utils::head(bad, 10), collapse = ", "),
         call. = FALSE)
  }
  bad <- which(species < 0)
  if (length(bad)) {
    stop("`species` must be >= 0; negative richness at position(s): ",
         paste(utils::head(bad, 10), collapse = ", "), call. = FALSE)
  }
  if (length(unique(area)) < 3L) {
    stop("at least 3 distinct `area` values are needed; got ",
         length(unique(area)), call. = FALSE)
  }
  if (length(unique(species)) < 2L) {
    stop("all `species` values are identical (", species[1],
         "): there is no variation to fit", call. = FALSE)
  }
  n <- length(area)
  if (n < k + 2L) {
    stop(sprintf("%sneeds at least %d points for %d parameter%s; got %d",
                 if (is.null(model)) "the model " else sprintf("model '%s' ", model),
                 k + 2L, k, if (k == 1L) "" else "s", n), call. = FALSE)
  }
  d <- data.frame(A = as.numeric(area), S = as.numeric(species))
  d[order(d$A), , drop = FALSE]
}

#' Validate area and richness data for SAR fitting
#'
#' @description Runs the same checks [sar_fit()] runs, so a user can validate a
#'   table once and know exactly which rows are at fault. Returns the canonical
#'   two-column frame sorted by area, or stops with a message naming the
#'   offending positions. Nothing is dropped or imputed.
#' @param area Numeric vector of areas, all > 0 and finite.
#' @param species Numeric vector of species richness, all >= 0 and finite.
#' @return A data.frame with columns `A` (area, sorted ascending) and `S`
#'   (richness).
#' @seealso [sar_fit()]
#' @examples
#' sar_data(c(10, 1, 100), c(30, 12, 55))
#' try(sar_data(c(0, 1, 100), c(30, 12, 55)))
#' @export
sar_data <- function(area, species) {
  .check_sar_data(area, species, k = 1L)
}
