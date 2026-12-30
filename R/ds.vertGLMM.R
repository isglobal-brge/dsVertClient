#' @export
print.ds.vertGLMM <- function(x, ...) {
  cat("dsVert binomial GLMM-PQL (aggregate weighted LMM)\n")
  n_obs <- if (!is.null(x$n_obs)) x$n_obs else sum(x$cluster_sizes %||% 0L)
  cat(sprintf("  Clusters = %d    N = %d\n",
              x$n_clusters, n_obs))
  cat(sprintf("  sigma_b^2 = %.4g    ICC (latent) = %.3f\n",
              x$sigma_b2, x$icc))
  cat(sprintf("  Converged: %s (%d outer iters)\n",
              x$converged, x$iterations))
  if (!is.null(x$quality$status)) {
    cat(sprintf("  Quality: %s\n", x$quality$status))
    if (length(x$quality$warnings)) {
      for (w in x$quality$warnings) cat("  - ", w, "\n", sep = "")
    }
  }
  cat("\nFixed effects (log-odds):\n")
  z <- x$coefficients / x$std_errors
  print(round(data.frame(
    Estimate = x$coefficients, SE = x$std_errors,
    z = z, p = 2 * stats::pnorm(-abs(z)),
    check.names = FALSE), 5L))
  invisible(x)
}

#' @keywords internal
.ds_glmm_safe_solve <- function(a, b) {
  out <- tryCatch(
    solve(a, b),
    error = function(e) qr.solve(a + diag(1e-10, nrow(a)), b))
  as.numeric(out)
}

#' @keywords internal
.ds_glmm_pql_solve_components <- function(comp,
                                          tau_bounds = c(1e-12, 1e6)) {
  cols <- comp$columns
  xwx <- as.matrix(comp$xwx)
  xwz <- as.numeric(comp$xwz)
  q <- as.matrix(comp$q_by_cluster)
  zsum <- as.numeric(comp$zsum_by_cluster)
  wz2 <- as.numeric(comp$wz2_by_cluster)
  s <- as.numeric(comp$s_by_cluster)
  sizes <- as.integer(comp$cluster_sizes)
  active <- sizes > 0L & is.finite(s) & s > 1e-10 &
    is.finite(zsum) & is.finite(wz2)
  if (sum(active) < 2L) {
    stop("PQL aggregate solve needs at least two active clusters",
         call. = FALSE)
  }
  q <- q[active, , drop = FALSE]
  zsum <- zsum[active]
  wz2 <- wz2[active]
  s <- s[active]
  n <- sum(sizes[active])
  p <- length(cols)

  stats_for_tau <- function(tau) {
    denom <- 1 / tau + s
    a <- xwx
    rhs <- xwz
    for (ii in seq_along(denom)) {
      qi <- q[ii, ]
      a <- a - tcrossprod(qi) / denom[ii]
      rhs <- rhs - qi * zsum[ii] / denom[ii]
    }
    beta <- .ds_glmm_safe_solve(a, rhs)
    quad <- as.numeric(crossprod(beta, xwx %*% beta))
    r_v0_r <- sum(wz2) - 2 * sum(beta * xwz) + quad
    adj <- numeric(length(denom))
    for (ii in seq_along(denom)) {
      zi <- zsum[ii] - sum(q[ii, ] * beta)
      adj[ii] <- zi^2 / denom[ii]
    }
    r_v0_r <- max(r_v0_r - sum(adj), 1e-12)
    phi <- max(r_v0_r / n, 1e-12)
    nll <- n * log(phi) + sum(log1p(tau * s)) + r_v0_r / phi
    list(beta = beta, covariance = phi * solve(a), phi = phi,
         r_v0_r = r_v0_r, nll = nll)
  }

  objective <- function(log_tau) stats_for_tau(exp(log_tau))$nll
  opt <- optimize(objective, interval = log(tau_bounds))
  tau <- exp(opt$minimum)
  fit <- stats_for_tau(tau)
  beta <- fit$beta
  names(beta) <- cols
  list(beta_std = beta,
       covariance = fit$covariance,
       sigma_b2 = fit$phi * tau,
       phi = fit$phi,
       tau = tau,
       nll = fit$nll,
       active = active,
       optimizer = opt)
}

