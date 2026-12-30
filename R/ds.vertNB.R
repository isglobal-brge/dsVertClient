#' @export
print.ds.vertNB <- function(x, ...) {
  cat("dsVert negative-binomial regression\n")
  cat(sprintf("N = %d, theta = %.6g, converged = %s\n", x$n_obs, x$theta, x$converged))
  print(data.frame(Estimate = x$coefficients, SE = x$std_errors,
    z = x$z_values, p = x$p_values), ...)
  invisible(x)
}
