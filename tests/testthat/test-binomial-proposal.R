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
