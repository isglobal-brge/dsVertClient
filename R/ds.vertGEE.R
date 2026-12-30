#' @keywords internal
.ds_gee_solve_exchangeable_from_cluster_stats <- function(
    sx, sy, sxy, xx, syy, beta_start, max_iter = 100L, tol = 1e-6) {
  q <- ncol(sx)
  n_clusters <- nrow(sx)
  cluster_sizes <- as.numeric(sx[, 1L])
  if (q < 1L || n_clusters < 1L) {
    stop("empty cluster statistics", call. = FALSE)
  }
  if (any(!is.finite(cluster_sizes)) || any(cluster_sizes < 2)) {
    stop("invalid exchangeable cluster sizes", call. = FALSE)
  }
  n_obs <- sum(cluster_sizes)
  beta <- as.numeric(beta_start)
  if (length(beta) != q || any(!is.finite(beta))) {
    beta <- rep(0, q)
  }
  alpha <- 0
  lower_alpha <- -1 / (max(cluster_sizes) - 1) + 1e-6
  upper_alpha <- 0.95

  safe_solve <- function(A, b = NULL) {
    A <- (A + t(A)) / 2
    out <- tryCatch(if (is.null(b)) solve(A) else solve(A, b),
                    error = function(e) NULL)
    if (!is.null(out) && all(is.finite(out))) return(out)
    stop("exchangeable GLS system is singular", call. = FALSE)
  }

  residual_summaries <- function(beta) {
    rss <- numeric(n_clusters)
    rsum <- numeric(n_clusters)
    for (cc in seq_len(n_clusters)) {
      xxy <- xx[cc, , , drop = FALSE][1L, , ]
      rss[cc] <- syy[cc] - 2 * sum(beta * sxy[cc, ]) +
        drop(t(beta) %*% xxy %*% beta)
      rsum[cc] <- sy[cc] - sum(sx[cc, ] * beta)
    }
    rss <- pmax(rss, 0)
    list(rss = rss, rsum = rsum)
  }

  update_alpha <- function(beta) {
    rs <- residual_summaries(beta)
    phi <- sum(rs$rss) / n_obs
    if (!is.finite(phi) || phi <= 0) return(0)
    pair_num <- sum((rs$rsum^2 - rs$rss) / 2)
    pair_den <- sum(cluster_sizes * (cluster_sizes - 1) / 2) * phi
    if (!is.finite(pair_den) || pair_den <= 0) return(0)
    alpha_new <- pair_num / pair_den
    min(max(alpha_new, lower_alpha), upper_alpha)
  }

  fixed_alpha_fit <- function(alpha) {
    A <- matrix(0, q, q)
    rhs <- numeric(q)
    for (cc in seq_len(n_clusters)) {
      m <- cluster_sizes[cc]
      a <- 1 / (1 - alpha)
      b <- alpha / ((1 - alpha) * (1 - alpha + alpha * m))
      A <- A + a * xx[cc, , ] - b * tcrossprod(sx[cc, ])
      rhs <- rhs + a * sxy[cc, ] - b * sx[cc, ] * sy[cc]
    }
    list(beta = as.numeric(safe_solve(A, rhs)), A = A)
  }

  converged <- FALSE
  iter <- 0L
  for (iter in seq_len(as.integer(max_iter))) {
    beta_old <- beta
    alpha_old <- alpha
    alpha <- update_alpha(beta)
    fa <- fixed_alpha_fit(alpha)
    beta <- fa$beta
    if (max(abs(beta - beta_old), abs(alpha - alpha_old)) <= tol) {
      converged <- TRUE
      break
    }
  }
  fa <- fixed_alpha_fit(alpha)
  beta <- fa$beta
  A <- (fa$A + t(fa$A)) / 2
  bread <- safe_solve(A)

  rs <- residual_summaries(beta)
  scores <- matrix(0, nrow = n_clusters, ncol = q)
  for (cc in seq_len(n_clusters)) {
    m <- cluster_sizes[cc]
    a <- 1 / (1 - alpha)
    b <- alpha / ((1 - alpha) * (1 - alpha + alpha * m))
    rsum <- rs$rsum[cc]
    scores[cc, ] <- a * (sxy[cc, ] - xx[cc, , ] %*% beta) -
      b * sx[cc, ] * rsum
  }
  # The scale equation uses marginal Pearson residuals and N observations.
  phi <- sum(rs$rss) / n_obs
  model_cov <- as.numeric(phi) * bread
  robust_cov <- bread %*% crossprod(scores) %*% bread
  model_cov <- (model_cov + t(model_cov)) / 2
  robust_cov <- (robust_cov + t(robust_cov)) / 2

  list(beta = beta, alpha = alpha, phi = as.numeric(phi),
       model_cov = model_cov, robust_cov = robust_cov,
       iterations = as.integer(iter), converged = converged,
       scores = scores)
}

#' @export
print.ds.vertGEE <- function(x, ...) {
  cat("dsVert GEE (", x$corstr, " working correlation)\n", sep = "")
  cat(sprintf("  Family: %s   N = %d\n", x$family, x$n_obs))
  cat("\nCoefficients:\n")
  df <- data.frame(
    Estimate = x$coefficients,
    `SE (model)` = x$model_se,
    `SE (robust)` = x$robust_se,
    z = x$coefficients / x$robust_se,
    check.names = FALSE)
  df$p <- 2 * stats::pnorm(-abs(df$z))
  print(round(df, 5L))
  invisible(x)
}
