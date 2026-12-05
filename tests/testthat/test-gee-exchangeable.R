test_that("Gaussian exchangeable equations match geepack with unequal groups", {
  skip_if_not_installed("geepack")
  set.seed(1264)
  for (sizes in list(rep(6L, 4L), c(5L, 7L, 8L, 4L))) {
    group <- rep(seq_along(sizes), sizes)
    n <- length(group)
    x1 <- rnorm(n, sd = .3); x2 <- rnorm(n, sd = .3)
    y <- .1 + .6*x1 - .3*x2 + rnorm(n, sd = .3)
    data <- data.frame(y, x1, x2, group)
    X <- model.matrix(~x1+x2, data)
    p <- ncol(X)
    xx <- array(0, c(length(sizes), p, p))
    for (g in seq_along(sizes)) xx[g,,] <- crossprod(X[group == g,,drop = FALSE])
    reference <- geepack::geeglm(y~x1+x2, id=group, data=data,
      corstr="exchangeable", control=geepack::geese.control(1e-10, 100L))
    got <- .ds_gee_solve_exchangeable_from_cluster_stats(
      rowsum(X, group), drop(rowsum(y, group)), rowsum(X*y, group), xx,
      drop(rowsum(y*y, group)), coef(lm(y~x1+x2, data)), tol=1e-10)
    expect_true(got$converged)
    expect_equal(got$beta, unname(coef(reference)), tolerance=1e-8)
    expect_equal(got$alpha, unname(reference$geese$alpha), tolerance=1e-8)
    expect_equal(got$phi, unname(reference$geese$gamma), tolerance=1e-8)
    expect_equal(got$robust_cov, unname(vcov(reference)), tolerance=1e-8)
    expect_equal(got$model_cov, unname(reference$geese$vbeta.naiv), tolerance=1e-8)
  }
})

test_that("singular exchangeable information is refused", {
  expect_error(.ds_gee_solve_exchangeable_from_cluster_stats(
    sx=matrix(3, 3, 2), sy=c(1,2,3), sxy=matrix(1,3,2),
    xx=array(3,c(3,2,2)), syy=c(4,5,6), beta_start=c(0,0)), "singular")
})
