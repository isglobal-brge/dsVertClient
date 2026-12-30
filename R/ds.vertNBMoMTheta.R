#' @keywords internal
#' @export
print.ds.vertNBMoMTheta <- function(x, ...) {
  cat("dsVert negative-binomial regression (MoM-theta; Anscombe 1950 / Saha-Paul 2005 Sec.3)\n")
  cat(sprintf("  theta_MoM = %.4g  (sample n=%d, ybar=%.4g, s^2=%.4g)\n",
              x$theta_mom %||% NA_real_, x$theta_mom_n %||% NA_integer_,
              x$theta_mom_y_mean %||% NA_real_,
              x$theta_mom_y_var %||% NA_real_))
  if (isTRUE(x$theta_mom_underdispersed))
    cat("  WARNING: sample under-dispersed (s^2 <= ybar); theta_MoM undefined.\n")
  if (!is.null(x$quality$status)) {
    cat(sprintf("  Quality: %s\n", x$quality$status))
    if (length(x$quality$warnings)) {
      for (w in x$quality$warnings) cat("  - ", w, "\n", sep = "")
    }
  }
  invisible(x)
}
