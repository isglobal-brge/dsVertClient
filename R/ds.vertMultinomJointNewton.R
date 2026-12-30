#' @export
print.ds.vertMultinomJointNewton <- function(x, ...) {
  cat("dsVert joint-softmax multinomial (Ring127 Newton)\n")
  cat(sprintf("  N = %d  classes = %s  outer_iter = %d  converged = %s\n",
              x$n_obs, paste(x$classes, collapse = ","),
              x$outer_iter, x$converged))
  if (!is.null(x$quality$status)) {
    cat(sprintf("  Quality: %s\n", x$quality$status))
  }
  cat("\nCoefficients (post joint-Newton):\n")
  print(round(x$coefficients, 4))
  invisible(x)
}
