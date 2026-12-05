#' Negative-binomial regression on vertically partitioned data
#'
#' Alternates the NB2 beta score and full-regression dispersion score. Per-row
#' means and weights stay in additive shares. The client receives only the
#' aggregate score, information and dispersion derivatives.
#' @param formula Model formula.
#' @param data Aligned data-frame symbol.
#' @param theta Optional fixed positive dispersion.
#' @param joint Update dispersion jointly with beta when theta is omitted.
#' @param theta_max_iter Maximum dispersion steps per beta update.
#' @param theta_tol Relative dispersion tolerance.
#' @param verbose Print progress.
#' @param datasources Named DataSHIELD connections.
#' @param ... Additional fitting arguments.
#' @return A fitted negative-binomial model with coefficients and covariance.
#' @export
ds.vertNB <- function(formula, data = NULL, theta = NULL, joint = TRUE,
                      theta_max_iter = 25L, theta_tol = 1e-6,
                      verbose = TRUE, datasources = NULL, ...) {
  ds.vertNBFullRegTheta(formula, data = data, theta = theta, joint = joint,
    theta_max_iter = theta_max_iter, theta_tol = theta_tol,
    verbose = verbose, datasources = datasources, ...)
}

.dsvert_nb_initial <- function(formula, data, theta, datasources, ...) {
  arguments <- list(...)
  arguments$compute_se <- FALSE
  arguments$compute_deviance <- FALSE
  arguments$lambda <- 0
  arguments$verbose <- FALSE
  fit <- do.call(ds.vertGLM, c(list(formula = formula, data = data,
    family = "poisson", datasources = datasources), arguments))
  y <- .ds_gee_extract_lhs(formula)
  site <- .ds_gee_find_server_holding(datasources, names(datasources), data, y)
  moments <- .dsvert_aggregate_strict(datasources[site],
    call(name = "dsvertLocalMomentsDS", data_name = data, variable = y),
    operation = "negative-binomial initialization")[[site]]
  variance <- moments$sd^2
  initial <- if (is.null(theta)) max(.1, moments$mean^2 /
    max(variance - moments$mean, 1e-6)) else theta
  list(coefficients = fit$coefficients, std_errors = rep(NA_real_, length(fit$coefficients)),
    theta = initial, y_mean = moments$mean, y_var = variance, n_obs = fit$n_obs,
    poisson_fit = fit, family = "negbin", call = match.call())
}

#' @export
print.ds.vertNB <- function(x, ...) {
  cat("dsVert negative-binomial regression\n")
  cat(sprintf("N = %d, theta = %.6g, converged = %s\n", x$n_obs, x$theta, x$converged))
  print(data.frame(Estimate = x$coefficients, SE = x$std_errors,
    z = x$z_values, p = x$p_values), ...)
  invisible(x)
}
