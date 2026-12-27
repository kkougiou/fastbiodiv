#' Plot Null-Model Diagnostics for `fastbiodiv` Objects
#'
#' S3 `plot()` method for `"biodiv_ses_functional"` delegating to
#' `fastrelief::biodiv_plot_null()` without requiring `fastrelief` as a hard
#' import.
#'
#' @param x A `"biodiv_ses_functional"` object.
#' @param ... Additional arguments forwarded to `fastrelief::biodiv_plot_null()`.
#' @return A `ggplot` object.
#' @name biodiv_null_plots
NULL

#' @rdname biodiv_null_plots
#' @method plot biodiv_ses_functional
#' @export
plot.biodiv_ses_functional <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.0.0) to plot `biodiv_ses_functional` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}
