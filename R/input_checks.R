#' Keep the contiguous complete rows of a time series
#'
#' Rows with missing values at the start or at the end are removed with a
#' message. A missing value inside the sample is an error: removing the row
#' would join two periods that are not consecutive.
#' @keywords internal
#' @noRd
.contiguous_rows <- function(M) {
  bad <- !apply(is.finite(M), 1L, all)
  if (!any(bad)) return(rep(TRUE, nrow(M)))
  if (all(bad)) stop("Every row has a missing or infinite value.", call. = FALSE)
  ok <- which(!bad)
  inside <- which(bad)
  inside <- inside[inside > min(ok) & inside < max(ok)]
  if (length(inside)) {
    stop(sprintf(paste0("%d row(s) inside the sample have missing or infinite values (row(s) %s). ",
                        "Lags need consecutive periods; impute the values or use a sample ",
                        "without them."),
                 length(inside), paste(utils::head(inside, 10L), collapse = ", ")),
         call. = FALSE)
  }
  message(sum(bad), " row(s) with missing values at the start or end of the sample were removed.")
  !bad
}
