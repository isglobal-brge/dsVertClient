#' Gaussian mixed models with three or more custodians
#' @inheritParams ds.vertLMM
#' @param rho_lo,rho_hi Compatibility arguments retained for existing callers.
#' @param max_outer Maximum variance-optimization iterations.
#' @return A fitted mixed model with guarded sufficient statistics.
#' @export
ds.vertLMM.k3 <- function(formula, data, cluster_col,
    rho_lo = 0.001, rho_hi = 0.999, tol = 1e-6, max_outer = 300L,
    ring = c("ring63", "ring127"), verbose = TRUE, datasources = NULL) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  if (length(datasources) < 3L) stop("At least three custodians are required", call. = FALSE)
  ds.vertLMM(formula, data, cluster_col, tol = tol, max_iter = max_outer,
    ring = match.arg(ring), verbose = verbose, datasources = datasources)
}

#' @export
print.ds.vertLMM.k3 <- function(x, ...) print.ds.vertLMM(x, ...)
