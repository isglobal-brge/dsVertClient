test_that("guarded sufficient statistics recover Gaussian mixed-model likelihoods", {
  skip_if_not_installed("lme4")
  set.seed(851)
  n <- 300L; id <- factor(rep(seq_len(20L), each = 15L))
  x <- rnorm(n); z <- rnorm(n)
  b <- rnorm(20L, sd = .7); slope <- rnorm(20L, sd = .3)
  y <- .2 + .4*x - .2*z + b[id] + slope[id]*x + rnorm(n, sd = .4)
  X <- cbind("(Intercept)" = 1, x = x, z = z)
  for (q in 1:2) for (reml in c(FALSE, TRUE)) {
    Z <- if (q == 1L) matrix(1,n,1) else cbind(1,x)
    groups <- split(seq_len(n),id)
    moments <- list(XtX = crossprod(X), Xty = drop(crossprod(X,y)),
      yty = sum(y*y), n = n, sizes = lengths(groups), q = q,
      ZtZ = lapply(groups, function(ix) crossprod(Z[ix,,drop=FALSE])),
      ZtXy = lapply(groups, function(ix) crossprod(Z[ix,,drop=FALSE], cbind(X,y)[ix,,drop=FALSE])),
      coefficient_names = colnames(X))
    fit <- .dsvert_lmm_profile(moments, reml = reml, tol = 1e-10, max_iter = 1000L)
    reference <- if (q == 1L) lme4::lmer(y ~ x + z + (1|id), REML = reml)
      else lme4::lmer(y ~ x + z + (1+x|id), REML = reml)
    expect_true(fit$converged)
    expect_equal(unname(fit$coefficients), unname(lme4::fixef(reference)), tolerance = 2e-5)
    expect_equal(unname(fit$std_errors), unname(sqrt(diag(as.matrix(stats::vcov(reference))))), tolerance = 2e-5)
    expect_equal(fit$sigma2, sigma(reference)^2, tolerance = 2e-5)
    expect_equal(as.numeric(fit$random_covariance), as.numeric(lme4::VarCorr(reference)[[1L]]), tolerance = 2e-4, ignore_attr = TRUE)
  }
})
