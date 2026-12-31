test_that("the pooled ordinal analytic covariance agrees with MASS with weights and offsets", {
  source(test_path('..','catalogue-reference.R'),local=TRUE)
  set.seed(9272)
  d<-data.frame(x=rnorm(400),z=rnorm(400),o=rnorm(400,sd=.1),w=sample(1:2,400,TRUE))
  d$y<-ordered(findInterval(.2*d$x-.3*d$z+d$o+rlogis(400),c(-.7,.8))+1L)
  for(formula in list(y~x+z,y~x+z+offset(o))) {
    fit<-catalogue_polr_reference(formula,d,weights=d$w)
    analytic<-fit$catalogue.covariance;class(fit)<-'polr'
    expect_lt(max(abs(analytic-stats::vcov(fit))),1e-8)
    expect_gt(min(eigen(analytic,symmetric=TRUE,only.values=TRUE)$values),0)
  }
})
