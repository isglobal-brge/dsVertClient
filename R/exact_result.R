# Internal reader for the proposed final-only exact-fit schema. No public fit
# route calls this until the authenticated server-side fit protocol is ready.
# A client-side schema check cannot authorize a disclosure on a server.
.dsvert_validate_exact_result <- function(value, family, coefficient_names) {
  fail <- function() stop("Invalid final model result", call. = FALSE)
  families <- c("gaussian", "binomial", "poisson", "negative_binomial",
    "ordinal", "multinomial", "ridge", "lasso", "lmm", "glmm", "gee", "cox")
  keys <- c("schema", "family", "coefficients", "std_errors", "covariance",
    "fit_statistics", "convergence")
  named_exactly <- function(x, expected) {
    !is.null(names(x)) && !anyDuplicated(names(x)) &&
      length(x) == length(expected) && setequal(names(x), expected)
  }
  if (!is.character(family) || length(family) != 1L || !family %in% families ||
      !is.character(coefficient_names) || !length(coefficient_names) ||
      anyNA(coefficient_names) || any(!nzchar(coefficient_names)) ||
      anyDuplicated(coefficient_names) || !is.list(value) ||
      !named_exactly(value, keys) ||
      !identical(value$schema, "dsvert-exact-result-v1") ||
      !identical(value$family, family)) fail()
  p <- length(coefficient_names)
  vector_ok <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) == p &&
      identical(names(x), coefficient_names) && all(is.finite(x))
  }
  covariance <- value$covariance
  if (!vector_ok(value$coefficients) || !vector_ok(value$std_errors) ||
      any(value$std_errors < 0) || !is.numeric(covariance) ||
      !is.matrix(covariance) || !identical(dim(covariance), c(p, p)) ||
      !identical(dimnames(covariance), list(coefficient_names, coefficient_names)) ||
      any(!is.finite(covariance)) || any(diag(covariance) < 0) ||
      !isTRUE(all.equal(unname(covariance), unname(t(covariance)),
        tolerance = 1e-10, check.attributes = FALSE)) ||
      !isTRUE(all.equal(as.numeric(value$std_errors), sqrt(as.numeric(diag(covariance))),
        tolerance = 1e-10, check.attributes = FALSE))) fail()
  allowed_statistics <- c("nobs", "df.residual", "deviance", "logLik", "AIC", "dispersion")
  statistics <- value$fit_statistics
  convergence <- value$convergence
  if (!is.numeric(statistics) || is.null(names(statistics)) ||
      anyDuplicated(names(statistics)) ||
      any(!names(statistics) %in% allowed_statistics) || any(!is.finite(statistics)) ||
      !is.list(convergence) || !named_exactly(convergence, c("converged", "iterations")) ||
      !is.logical(convergence$converged) || length(convergence$converged) != 1L ||
      is.na(convergence$converged) || !is.numeric(convergence$iterations) ||
      length(convergence$iterations) != 1L || !is.finite(convergence$iterations) ||
      convergence$iterations < 0 || convergence$iterations > .Machine$integer.max ||
      convergence$iterations != floor(convergence$iterations)) fail()
  # Never copy model objects or arbitrary attributes into analyst-visible output.
  list(schema = "dsvert-exact-result-v1", family = as.character(family),
    coefficients = stats::setNames(as.numeric(value$coefficients), coefficient_names),
    std_errors = stats::setNames(as.numeric(value$std_errors), coefficient_names),
    covariance = matrix(as.numeric(covariance), p, p,
      dimnames = list(coefficient_names, coefficient_names)),
    fit_statistics = stats::setNames(as.numeric(statistics), as.character(names(statistics))),
    convergence = list(converged = as.logical(convergence$converged),
      iterations = as.integer(convergence$iterations)))
}
