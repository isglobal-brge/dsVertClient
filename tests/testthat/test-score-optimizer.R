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

test_that("full-Gram score-only optimization handles cross-owner correlation", {
  source(test_path('..','step2k-logistic-fixture.R'),local=TRUE)
  for(correlated in c(FALSE,TRUE)) {
    d<-step2k_logistic_fixture(correlated=correlated)
    x<-cbind(1,d$x);y<-d$y;gram<-crossprod(x);curvature<-mean(y)*(1-mean(y))
    evaluate<-function(beta) {
      eta<-drop(x%*%beta)
      list(value=sum(pmax(eta,0)+log1p(exp(-abs(eta)))-y*eta),
        gradient=drop(crossprod(x,plogis(eta)-y)),error=rep(0,ncol(x)+1L))
    }
    start<-c(qlogis(mean(y)),rep(0,ncol(d$x)))
    old<-.vert_bfgs(evaluate,start,diag(gram),curvature=curvature)
    paid<-0L
    score<-function(beta) {paid<<-paid+1L;out<-evaluate(beta);out$value<-NA_real_;out}
    got<-.vert_bfgs(score,start,diag(gram),curvature=curvature,
      initial_inverse=.vert_inverse(gram)/curvature,initial_evaluation=evaluate(start),slope_only=TRUE,
      stop_test=function(beta,e,h)2*max(rowSums(abs(h)))*sqrt(sum(e$gradient^2))<=2e-9)
    ref<-glm.fit(x,y,family=binomial(),control=glm.control(epsilon=1e-14))$coefficients
    expect_true(got$converged)
    expect_lt(max(abs(got$coefficients-ref)),1e-8)
    expect_lt(paid,old$trials+1L)
    if(correlated) {
      expect_equal(mean(y),.1008)
      expect_gte(old$trials+1L,40L)
      expect_lte(paid,12L)
    }
  }
})

test_that("a terminal score candidate reaches the certificate despite its error floor", {
  evaluate<-function(beta)list(value=NA_real_,gradient=beta-c(1,2),error=c(0,1e-6,1e-6))
  # At the exact solution the positive uncertainty cannot prove a negative
  # endpoint slope. It must not cause forty futile protected backtracks.
  got<-.vert_bfgs(evaluate,c(0,0),c(1,1),slope_only=TRUE,
    stop_test=function(beta,e,h)sqrt(sum(e$gradient^2))<1e-9)
  expect_true(got$converged)
  expect_equal(got$coefficients,c(1,2))
  expect_equal(got$trials,1L)
})

test_that('near-root score contraction accepts a useful slight overshoot', {
  h<-matrix(c(2,.2,.2,1),2);calls<-0L
  evaluate<-function(b) {
    calls<<-calls+1L
    list(value=NA_real_,gradient=drop(h%*%b),error=c(0,1e-16,1e-16))
  }
  fit<-.vert_bfgs(evaluate,c(1e-5,-2e-5),diag(h),initial_inverse=1.01*solve(h),slope_only=TRUE,
    stop_test=function(b,z,h)max(abs(z$gradient))<1e-12)
  expect_true(fit$converged)
  expect_lt(max(abs(fit$coefficients)),1e-12)
  expect_lte(calls,5L)
})

test_that('certified score contraction can be used above the near-root threshold', {
  evaluate<-function(b)list(value=NA_real_,gradient=b,error=c(0,.1))
  limited<-.vert_bfgs(evaluate,100,1,initial_inverse=matrix(1.01),slope_only=TRUE,maxit=4L)
  contracted<-.vert_bfgs(evaluate,100,1,initial_inverse=matrix(1.01),slope_only=TRUE,
    contraction_limit=Inf,maxit=4L)
  expect_false(limited$converged)
  expect_true(contracted$converged)
  expect_equal(contracted$coefficients,0,tolerance=1e-12)
  expect_lte(contracted$trials,2L)
  # A small point estimate alone cannot authorize contraction when the error
  # intervals do not establish that the fixed scaled score has decreased.
  unresolved<-function(b)list(value=NA_real_,gradient=b,error=c(0,100))
  expect_error(.vert_bfgs(unresolved,100,1,initial_inverse=matrix(1.01),slope_only=TRUE,
    contraction_limit=Inf,maxit=4L),'protected score line search did not converge')
})
