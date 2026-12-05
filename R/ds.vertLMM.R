#' Federated Gaussian mixed model from guarded sufficient statistics
#'
#' Fits a random-intercept or correlated random-slope model by profiling the
#' Gaussian ML or REML likelihood. Group membership stays with its custodian;
#' cross-server grouped products use additive shares. The client receives
#' global Gram statistics and grouped random-design crossproducts only.
#' @param formula Fixed-effects formula over numeric columns.
#' @param data Aligned data-frame name.
#' @param cluster_col Cluster column on the outcome custodian.
#' @param random_slopes Random-slope columns on the outcome custodian.
#' @param reml Use restricted maximum likelihood.
#' @param max_iter Maximum variance-optimization iterations.
#' @param inner_iter Retained optimizer limit for distributed initialization.
#' @param tol Variance-optimization tolerance.
#' @param exact_cross_server Compute complete cross-server information.
#' @param sigma_b2_override Optional fixed random-intercept variance.
#' @param ring Fixed-point ring used for shared products.
#' @param verbose Report progress.
#' @param datasources Named DataSHIELD connections.
#' @return Fixed coefficients and their covariance, variance components,
#'   group sizes, convergence status and the likelihood criterion.
#' @export
ds.vertLMM <- function(formula, data = NULL, cluster_col,
    random_slopes = NULL, reml = TRUE, max_iter = 300L, inner_iter = 50L,
    tol = 1e-6, exact_cross_server = TRUE, sigma_b2_override = NULL,
    ring = c("ring63", "ring127"), verbose = TRUE, datasources = NULL) {
  ring <- match.arg(ring)
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  if (!isTRUE(exact_cross_server))
    stop("A mixed-model likelihood requires complete cross-server information", call. = FALSE)
  if (verbose) message("Computing guarded mixed-model sufficient statistics")
  statistics <- .dsvert_grouped_normal_statistics(formula, data, cluster_col,
    random_slopes, datasources, if (ring == "ring127") 127L else 63L)
  fit <- .dsvert_lmm_profile(statistics, reml, tol, max_iter, sigma_b2_override)
  qnames <- c("(Intercept)", random_slopes)
  dimnames(fit$random_covariance) <- list(qnames, qnames)
  fit$sigma_b2 <- fit$random_covariance[1L,1L]
  fit$Omega <- fit$random_covariance
  fit$q_random <- statistics$q
  fit$icc <- fit$sigma_b2/(fit$sigma_b2 + fit$sigma2)
  fit$n_clusters <- length(statistics$sizes)
  fit$cluster_sizes <- statistics$sizes
  fit$reml <- reml
  fit$call <- match.call()
  class(fit) <- c("ds.vertLMM", "list")
  fit
}

#' @export
print.ds.vertLMM <- function(x, ...) {
  cat("dsVert linear mixed model (random intercept)\n")
  cat(sprintf("  Clusters = %d    N = %d\n",
              x$n_clusters, sum(x$cluster_sizes)))
  cat(sprintf("  sigma^2 = %.4g    sigma_b^2 = %.4g    ICC = %.3f\n",
              x$sigma2, x$sigma_b2, x$icc))
  cat(sprintf("  Converged: %s (%d outer iters)\n",
              x$converged, x$iterations))
  cat("\nFixed effects:\n")
  z <- x$coefficients / x$std_errors
  p <- 2 * stats::pnorm(-abs(z))
  print(round(data.frame(Estimate = x$coefficients, SE = x$std_errors,
                         z = z, p = p, check.names = FALSE), 5L))
  invisible(x)
}
