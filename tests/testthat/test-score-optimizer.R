# Plaintext numerical tests exercise the optimizer independently of transport.
# Protected federation fixtures are in tests/step2c-{poisson,logistic}.R.
test_that("score-only BFGS agrees with weighted, offset GLMs", {
  set.seed(2826)
  d <- data.frame(x = rnorm(180), z = rnorm(180), w = rep(1:3, 60),
                  offset = rnorm(180, sd = .1))
  x <- model.matrix(~ x + z, d)
  for (family in c("poisson", "binomial")) {
    eta <- drop(x %*% c(.1, .2, -.3)) + d$offset
    y <- if (family == "poisson") rpois(nrow(d), exp(eta)) else
      rbinom(nrow(d), 1, plogis(eta))
    evaluate <- function(beta) {
      eta <- drop(x %*% beta) + d$offset
      mu <- if (family == "poisson") exp(eta) else plogis(eta)
      value <- if (family == "poisson") sum(d$w * (mu - y * eta)) else
        sum(d$w * (pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta))
      list(value = value, gradient = drop(crossprod(x, d$w * (mu-y))),
           error = rep(0, ncol(x)+1L))
    }
    got <- .vert_bfgs(evaluate, setNames(rep(0, ncol(x)), colnames(x)),
                      colSums(x*x*d$w), tolerance = 1e-10,
                      curvature = if(family=="poisson") weighted.mean(y,d$w) else
                        weighted.mean(y,d$w)*(1-weighted.mean(y,d$w)))
    expected <- glm(y ~ x + z, d, weights = w, offset = offset,
                    family = family, control = glm.control(epsilon = 1e-12))
    expect_true(got$converged)
    expect_equal(unname(got$coefficients), unname(coef(expected)), tolerance = 1e-8)
    expect_lt(max(abs(got$evaluation$gradient) / sqrt(colSums(x*x*d$w))), 1e-10)
    expect_true(got$trials >= got$iterations-1L)
  }
})

test_that("an exhausted score iteration budget is reported", {
  evaluate <- function(b) list(value = sum((b-2)^4), gradient = 4*(b-2)^3,
                               error = rep(0, length(b)+1L))
  got <- .vert_bfgs(evaluate, c(a = 0, b = 1), c(1,1), maxit = 1L)
  expect_false(got$converged)
})
