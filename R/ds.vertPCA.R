#' @title Print Method for ds.pca Objects
#' @description Prints a summary of PCA results.
#' @param x A ds.pca object
#' @param ... Additional arguments (ignored)
#' @export
print.ds.pca <- function(x, ...) {
  cat("Principal Component Analysis (Privacy-Preserving)\n")
  cat("==================================================\n\n")
  cat("Observations:", x$n_obs, "\n")
  cat("Variables:", length(x$var_names), "\n")
  cat("Components:", length(x$eigenvalues), "\n\n")

  cat("Variance Explained:\n")
  df <- data.frame(
    Component = names(x$variance_pct),
    Eigenvalue = round(x$eigenvalues, 4),
    Percent = round(x$variance_pct, 2),
    Cumulative = round(x$cumulative_pct, 2)
  )
  print(df, row.names = FALSE)

  cat("\nLoadings (top variables for first 2 PCs):\n")
  if (ncol(x$loadings) >= 2) {
    top_loadings <- x$loadings[, 1:min(2, ncol(x$loadings)), drop = FALSE]
    print(round(top_loadings, 3))
  } else {
    print(round(x$loadings, 3))
  }

  invisible(x)
}
