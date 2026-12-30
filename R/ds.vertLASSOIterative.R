#' @export
print.ds.vertLASSOIter <- function(x, ...) {
  cat("dsVert LASSO path\n")
  cat(sprintf("  Family : %s\n", x$family))
  cat(sprintf("  Method : %s\n", x$method))
  cat(sprintf("  Lambda : %s\n",
              paste(sprintf("%.4g", x$lambda), collapse = " ")))
  cat(sprintf("  Solver iters : %s\n",
              paste(x$n_outer, collapse = " ")))
  m <- do.call(cbind, x$paths)
  cat("\nCoefficient path:\n")
  print(round(m, 5L))
  invisible(x)
}
