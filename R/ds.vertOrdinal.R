#' @export
print.ds.vertOrdinal <- function(x, ...) {
  cat(sprintf("dsVert ordinal logistic regression (%d levels)\n",
              length(x$levels)))
  cat(sprintf("  N = %d\n\n", x$n_obs))
  if (!is.null(x$beta_po)) {
    cat("Proportional-odds pooled beta (BLUE across thresholds):\n")
    df <- data.frame(
      Estimate = x$beta_po,
      SE       = x$std_errors_po,
      z        = x$beta_po / x$std_errors_po,
      check.names = FALSE)
    df$p <- 2 * stats::pnorm(-abs(df$z))
    print(round(df, 5L))
    if (length(x$po_test) > 0L) {
      cat(sprintf("\nPO test (Brant-style): chi^2 = %.3f, df = %d, p = %.4g\n",
                   x$po_test$chisq, x$po_test$df, x$po_test$p_value))
      if (x$po_test$p_value < 0.05) {
        cat("  -> PO assumption MAY be violated; check per-threshold betas.\n")
      } else {
        cat("  -> PO assumption looks plausible.\n")
      }
    }
    cat("\n")
  }
  cat("Threshold parameters (per-level intercepts):\n")
  print(round(x$thresholds, 4L))
  cat("\nPer-threshold beta (rows = predictors, cols = thresholds):\n")
  print(round(x$beta, 4L))
  invisible(x)
}
