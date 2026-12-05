test_that("PQL working coefficients and covariance match a dense likelihood", {
  set.seed(81)
  n <- 72L; g <- rep(seq_len(12L), each = 6L)
  X <- cbind(1, rnorm(n)); colnames(X) <- c("(Intercept)", "x")
  w <- runif(n, .1, .25)
  z <- as.numeric(X %*% c(.2, -.4)) + rnorm(12L)[g] + rnorm(n) / sqrt(w)
  sums <- function(v) as.numeric(rowsum(v, g))
  comp <- list(columns = colnames(X), xwx = crossprod(X, X * w),
    xwz = as.numeric(crossprod(X, w * z)), q_by_cluster = rowsum(X * w, g),
    zsum_by_cluster = sums(w * z), wz2_by_cluster = sums(w * z^2),
    s_by_cluster = sums(w), cluster_sizes = rep(6L, 12L))
  fit <- .ds_glmm_pql_solve_components(comp)
  Z <- model.matrix(~ factor(g) - 1)
  evaluate <- function(log_tau) {
    V <- diag(1 / w) + exp(log_tau) * tcrossprod(Z)
    inv <- solve(V); information <- crossprod(X, inv %*% X)
    beta <- solve(information, crossprod(X, inv %*% z))
    residual <- z - X %*% beta
    phi <- as.numeric(crossprod(residual, inv %*% residual)) / n
    list(beta = drop(beta), covariance = phi * solve(information), phi = phi,
      value = n * log(phi) + as.numeric(determinant(V, logarithm = TRUE)$modulus))
  }
  optimum <- optimize(function(x) evaluate(x)$value, log(c(1e-12, 1e6)))
  reference <- evaluate(optimum$minimum)
  expect_equal(unname(fit$beta_std), unname(reference$beta), tolerance = 1e-5)
  expect_equal(unname(fit$covariance), unname(reference$covariance), tolerance = 1e-5)
  expect_equal(fit$phi, reference$phi, tolerance = 1e-5)
  expect_false(any(c("b_hat", "random_effects", "blups") %in% names(fit)))
})
