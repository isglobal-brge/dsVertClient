test_that("mixed-model controls are checked before remote preparation", {
  expect_error(ds.vert.lmer(y~x+(1|g),"D",control=list(maxit=0)),"positive integer")
  expect_error(ds.vert.lmer(y~x+(1|g),"D",control=list(tol=NA_real_)),"tol must be positive")
  expect_error(ds.vert.lmer(y~x+(1|g),"D",control=list(unknown=1)),"Supported mixed-model controls")
})

test_that("an exhausted variance root search cannot claim convergence", {
  set.seed(9164);g<-rep(seq_len(4),each=20);y<-rep(c(-3,-1,1,3),each=20)+rnorm(80)
  s<-list(XtX=matrix(80,1),Xty=sum(y),yty=sum(y*y),n=80,sizes=rep(20,4),q=1,
    ZtZ=rep(list(matrix(20,1)),4),ZtXy=lapply(1:4,function(i)matrix(c(20,sum(y[g==i])),1)),
    coefficient_names="(Intercept)")
  expect_error(.dsvert_lmm_profile(s,tol=1e-12,max_iter=1),"_NOT_ converged")
})
