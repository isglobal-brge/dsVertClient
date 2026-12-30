#' @export
print.ds.vertOrdinalJointNewton <- function(x, ...) {
  cat("dsVert joint PO ordinal (Ring127 Newton)\n")
  cat(sprintf("  N = %d  levels = %s  outer_iter = %d  converged = %s\n",
              x$n_obs, paste(x$levels, collapse = ","),
              x$outer_iter, x$converged))
  if (!is.null(x$quality$status)) {
    cat(sprintf("  Quality: %s\n", x$quality$status))
  }
  invisible(x)
}
