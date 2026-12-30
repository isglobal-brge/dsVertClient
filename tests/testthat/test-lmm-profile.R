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

test_that("the profiled lmer certificate bounds the fit and refuses a tighter tolerance", {
  set.seed(851)
  n <- 300L; id <- factor(rep(seq_len(20L), each = 15L))
  x <- rnorm(n); z <- rnorm(n)
  b <- rnorm(20L, sd = .7); slope <- rnorm(20L, sd = .3)
  y <- .2 + .4*x - .2*z + b[id] + slope[id]*x + rnorm(n, sd = .4)
  X <- cbind("(Intercept)" = 1, x = x, z = z);groups <- split(seq_len(n),id)
  for (q in 1:2) for (reml in c(FALSE, TRUE)) {
    Z <- if (q == 1L) matrix(1,n,1) else cbind(1,x)
    moments <- list(XtX = crossprod(X), Xty = drop(crossprod(X,y)), yty = sum(y*y), n = n, sizes = lengths(groups), q = q,
      ZtZ = lapply(groups, function(ix) crossprod(Z[ix,,drop=FALSE])),
      ZtXy = lapply(groups, function(ix) crossprod(Z[ix,,drop=FALSE], cbind(X,y)[ix,,drop=FALSE])),
      coefficient_names = colnames(X))
    # Errors as released at about 52 fractional bits.
    e <- 1e-15;scaled <- function(f)list(XtX=f*abs(moments$XtX),Xty=f*abs(moments$Xty),yty=f*moments$yty,
      ZtZ=lapply(moments$ZtZ,function(m)f*abs(m)),ZtXy=lapply(moments$ZtXy,function(m)f*abs(m)))
    fit <- .dsvert_lmm_profile(moments, reml = reml, tol = 1e-12, max_iter = 1000L)
    certificate <- .vert_lmm_certificate(moments, fit, reml, scaled(e))
    expect_true(certificate$valid)
    expect_lt(certificate$coef, 1e-8);expect_lt(certificate$se, 1e-8)
    # The certified curvature is the criterion's: the score is the gradient.
    expect_lt(max(abs(.vert_lmm_gradient(moments, fit$theta, reml))), 1e-8)
    expect_false(.vert_lmm_certificate(moments, fit, reml, scaled(e), goal = certificate$coef/2)$valid)
    expect_false(.vert_lmm_certificate(moments, fit, reml, scaled(1e-9))$valid)
  }
})

test_that("the profile score is the criterion's gradient, complex steps included", {
  set.seed(852);n<-120L;id<-rep(1:8,each=15);x<-rnorm(n);y<-.3+.5*x+rnorm(8)[id]+rnorm(8,sd=.4)[id]*x+rnorm(n)
  X<-cbind(1,x);Z<-cbind(1,x);groups<-split(seq_len(n),id)
  s<-list(XtX=crossprod(X),Xty=drop(crossprod(X,y)),yty=sum(y^2),n=n,sizes=lengths(groups),q=2L,
    ZtZ=lapply(groups,function(ix)crossprod(Z[ix,,drop=FALSE])),ZtXy=lapply(groups,function(ix)crossprod(Z[ix,,drop=FALSE],cbind(X,y)[ix,,drop=FALSE])))
  L<-matrix(c(.8,.1,0,.3),2);index<-which(lower.tri(L,diag=TRUE))
  criterion<-function(L,reml){z<-.vert_lmm_pieces(s,L);df<-n-if(reml)2 else 0
    logdet<-sum(vapply(z$groups,function(g)log(1/det(g$Hi)),numeric(1)))
    df*log(2*pi*z$rss/df)+df+logdet+if(reml)log(det(z$A)) else 0}
  for(reml in c(FALSE,TRUE)) {
    numeric<-vapply(index,function(j){h<-1e-5;a<-b<-L;a[j]<-a[j]+h;b[j]<-b[j]-h;(criterion(a,reml)-criterion(b,reml))/(2*h)},numeric(1))
    expect_equal(.vert_lmm_gradient(s,L,reml)[index],numeric,tolerance=1e-6)
    E<-matrix(0,2,2);E[index[3]]<-1;h<-1e-20
    step<-Im(.vert_lmm_gradient(s,L+1i*h*E,reml)[index])/h
    second<-(.vert_lmm_gradient(s,L+1e-6*E,reml)[index]-.vert_lmm_gradient(s,L-1e-6*E,reml)[index])/2e-6
    expect_equal(step,second,tolerance=1e-6)
  }
})
