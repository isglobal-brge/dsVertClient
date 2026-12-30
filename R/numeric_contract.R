.dsvert_numeric_condition <- function(class, message, certificate = NULL,
                                      reason = NULL) {
  structure(
    list(message = message, call = NULL, certificate = certificate,
         reason = reason),
    class = c(class, "dsvert_numeric_condition", "error", "condition")
  )
}

.dsvert_non_identifiable <- function(message, reason = "singular_information",
                                     certificate = NULL) {
  if (!is.null(certificate)) {
    certificate$status <- "non_identifiable"
    certificate$estimability_status <- "non_identifiable"
    certificate$estimability_reason <- reason
    certificate$estimability_evaluated <- TRUE
    certificate$certificate_phase <- "identifiability_failed"
    certificate$numerically_certified <- FALSE
  }
  .dsvert_numeric_condition(
    "non_identifiable", message, certificate = certificate, reason = reason)
}

.dsvert_stop_non_identifiable <- function(message,
                                           reason = "singular_information",
                                           certificate = NULL) {
  stop(.dsvert_non_identifiable(
    message, reason = reason, certificate = certificate))
}

.dsvert_solve_identifiable <- function(a, b = NULL, context = "model",
                                       reason = "singular_information_matrix",
                                       tol = sqrt(.Machine$double.eps),
                                       symmetric = FALSE,
                                       certificate = NULL) {
  a <- as.matrix(a)
  if (!is.numeric(a) || length(dim(a)) != 2L || nrow(a) != ncol(a) ||
      nrow(a) < 1L || any(!is.finite(a))) {
    .dsvert_stop_non_identifiable(
      paste0(context, " has a malformed or non-finite information matrix."),
      reason = "non_finite_information_matrix", certificate = certificate)
  }
  if (!is.null(b) && (!is.numeric(b) || any(!is.finite(b)) ||
                      NROW(b) != nrow(a))) {
    .dsvert_stop_non_identifiable(
      paste0(context, " has a malformed or non-finite score vector."),
      reason = "non_finite_score", certificate = certificate)
  }
  if (isTRUE(symmetric)) {
    a <- (a + t(a)) / 2
    eigenvalues <- tryCatch(
      eigen(a, symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) NULL)
    scale <- if (is.null(eigenvalues)) NA_real_ else max(abs(eigenvalues))
    if (is.null(eigenvalues) || any(!is.finite(eigenvalues)) ||
        !is.finite(scale) || scale <= 0 || min(eigenvalues) <= tol * scale) {
      .dsvert_stop_non_identifiable(
        paste0(context, " is not identifiable: its information matrix is ",
               "not positive definite. No ridge, Firth, or pseudoinverse ",
               "fallback was applied."),
        reason = reason, certificate = certificate)
    }
  }
  rank <- qr(a, tol = tol)$rank
  if (rank < ncol(a)) {
    .dsvert_stop_non_identifiable(
      paste0(context, " is not identifiable: its information matrix has ",
             "rank ", rank, " of ", ncol(a),
             ". No ridge, Firth, or pseudoinverse fallback was applied."),
      reason = reason, certificate = certificate)
  }
  out <- tryCatch(
    if (is.null(b)) solve(a) else solve(a, b),
    error = function(e) NULL)
  if (is.null(out) || any(!is.finite(out))) {
    .dsvert_stop_non_identifiable(
      paste0(context, " is not identifiable: its information system could ",
             "not be solved. No ridge, Firth, or pseudoinverse fallback ",
             "was applied."),
      reason = reason, certificate = certificate)
  }
  out
}

