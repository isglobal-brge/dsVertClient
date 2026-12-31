test_that("moment proposals remain optimizer inputs for different covariate distributions", {
  set.seed(9217)
  for(heavy in c(FALSE,TRUE)) {
    n<-400L;x<-matrix(if(heavy)rt(n*3L,5) else rnorm(n*3L),n,3L)
    colnames(x)<-paste0('x',1:3);X<-cbind(1,x)
    y<-rbinom(n,1,plogis(.1+drop(x%*%c(.2,-.3,.15))))
    all<-cbind(y=y,x);center<-colMeans(all)
    m<-list(mass=n,center=center,scatter=crossprod(sweep(all,2,center)))
    proposal<-.vert_binomial_proposal(m,'y',colnames(x))
    expect_true(is.list(proposal))
    expect_gt(min(eigen(proposal$inverse,symmetric=TRUE,only.values=TRUE)$values),0)
    evaluate<-function(beta)list(value=NA_real_,gradient=drop(crossprod(X,plogis(drop(X%*%beta))-y)),error=rep(0,5))
    fit<-.vert_bfgs(evaluate,proposal$start,colSums(X^2),initial_inverse=proposal$inverse,slope_only=TRUE,
      stop_test=function(beta,z,h)2*max(rowSums(abs(h)))*sqrt(sum(z$gradient^2))<1e-10)
    ref<-glm.fit(X,y,family=binomial(),control=glm.control(epsilon=1e-15,maxit=100))
    expect_true(fit$converged)
    expect_lt(max(abs(fit$coefficients-ref$coefficients)),1e-8)
  }
})

test_that("unsuitable moment proposals fall back without restricting the model", {
  m<-list(mass=100,center=c(y=.5,x=0),scatter=matrix(c(25,0,0,0),2,dimnames=list(c('y','x'),c('y','x'))))
  expect_null(.vert_binomial_proposal(m,'y','x'))
  m$scatter['x','x']<-100
  expect_null(.vert_binomial_proposal(m,'y','x'))
  m$scatter['y','x']<-m$scatter['x','y']<-49
  expect_null(.vert_binomial_proposal(m,'y','x'))
})
test_that('Gaussian working information uses only released moments and stays a proposal', {
  center<-c(x=2,z=-3);S<-matrix(c(2,.3,.3,1),2,dimnames=list(names(center),names(center)))
  m<-list(mass=100,center=center,scatter=100*S);b<-c(.1,.2,-.3)
  H<-.vert_gaussian_information(m,names(center),b,function(eta)rep(.25,length(eta)))
  expected<-100*rbind(c(1,center),cbind(center,S+tcrossprod(center)))*.25
  expect_equal(unname(H),unname(expected),tolerance=1e-12)
  expect_true(all(eigen(.vert_gaussian_information(m,names(center),b,function(eta)2*plogis(eta-log(2))),symmetric=TRUE)$values>0))
  expect_null(.vert_gaussian_information(m,names(center),rep(0,3),plogis))
  expect_null(.vert_gaussian_information(m,names(center),b,function(eta)rep(Inf,length(eta))))
})
