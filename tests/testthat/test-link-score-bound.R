test_that('shared link errors stay inside their admitted-moment ellipsoid', {
  set.seed(7381);n<-120L;X<-cbind(1,matrix(rnorm(n*4),n,4));w<-runif(n,.5,2)
  colnames(X)<-c('(Intercept)',paste0('x',1:4));pred<-colnames(X)[-1]
  d<-cbind(y=rnorm(n),X[,-1]);mass<-sum(w);center<-colSums(d*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(d,2,center)*sqrt(w)))
  attr(m,'raw.error')<-list(mass=1e-12,first=setNames(rep(1e-12,5),colnames(d)),
    second=matrix(1e-12,5,5,dimnames=list(colnames(d),colnames(d))))
  for(intercept in c(FALSE,TRUE)) {
    x<-if(intercept)X else X[,-1];A<-solve(crossprod(x,x*w))
    error<-1e-7;bound<-.vert_glm_link_radius(m,A,pred,intercept,error)
    for(i in 1:20) {
      delta<-runif(n,-error,error)
      expect_lte(sqrt(sum((A%*%crossprod(x,w*delta))^2)),bound)
    }
    # A singular vector exercises the Euclidean operator direction, with
    # its scale reduced to satisfy every per-row bound.
    delta<-svd(A%*%t(x*sqrt(w)))$v[,1];delta<-delta*error/max(abs(delta/sqrt(w)))
    expect_lte(sqrt(sum((A%*%crossprod(x,sqrt(w)*delta))^2)),bound)
  }
  attr(m,'raw.error')<-NULL
  expect_identical(.vert_glm_link_radius(m,diag(5),pred,TRUE,1e-7),Inf)
})

test_that('shared link bounds include perturbed released raw moments', {
  set.seed(7383);n<-90L;X<-cbind(1,matrix(rnorm(n*3),n,3));w<-runif(n,.7,1.3)
  colnames(X)<-c('(Intercept)',paste0('x',1:3));pred<-colnames(X)[-1]
  d<-cbind(y=rnorm(n),X[,-1]);mass<-sum(w);first<-colSums(d*w);second<-crossprod(d,d*w)
  E<-matrix(1e-3,4,4,dimnames=list(colnames(d),colnames(d)));A<-solve(crossprod(X,X*w))
  for(i in 1:15) {
    perturbed_mass<-mass+runif(1,-1e-3,1e-3);f<-first+runif(4,-1e-3,1e-3)
    noise<-matrix(runif(16,-1e-3,1e-3),4);noise<-(noise+t(noise))/2
    c<-f/perturbed_mass;m<-.vert_moments(n,perturbed_mass,c,second+noise-perturbed_mass*outer(c,c))
    attr(m,'raw.error')<-list(mass=1e-3,first=setNames(rep(1e-3,4),colnames(d)),second=E)
    error<-1e-7;bound<-.vert_glm_link_radius(m,A,pred,TRUE,error)
    delta<-runif(n,-error,error)
    expect_lte(sqrt(sum((A%*%crossprod(X,w*delta))^2)),bound)
  }
})

test_that('the sharpened score ball covers roots with shared link noise', {
  set.seed(7382);n<-160L;X<-cbind(1,matrix(rnorm(n*3),n,3))
  colnames(X)<-c('(Intercept)',paste0('x',1:3));pred<-colnames(X)[-1]
  beta<-c(.1,.2,-.3,.15);y<-plogis(drop(X%*%beta));d<-cbind(y=y,X[,-1])
  center<-colMeans(d);m<-.vert_moments(n,n,center,crossprod(sweep(d,2,center)))
  attr(m,'raw.error')<-list(mass=1e-13,first=setNames(rep(1e-13,4),colnames(d)),
    second=matrix(1e-13,4,4,dimnames=list(colnames(d),colnames(d))))
  scale<-colSums(X^2);L<-max(sqrt(rowSums(X^2)));error<-2e-12
  for(size in c(1e-4,1e-8,1e-10))for(i in 1:10) {
    b<-beta+runif(4,-size,size);mu<-plogis(drop(X%*%b));h<-crossprod(X,X*(mu*(1-mu)))
    noise<-runif(n,-error,error);quant<-runif(4,-1e-13,1e-13)
    g<-drop(crossprod(X,mu-y+noise))+quant;qe<-abs(quant)+1e-13
    se<-qe+sqrt(n*scale)*error
    old<-.vert_glm_certificate(m,h,solve(h),g,se,rep(1e-12,10),'y',pred,TRUE,L)
    z<-.vert_glm_certificate(m,h,solve(h),g,se,rep(1e-12,10),'y',pred,TRUE,L,
      score_link=list(error=error,quantization=qe))
    expect_lte(sqrt(sum((b-beta)^2)),z$coef)
    expect_lte(z$coef,old$coef)
    if(size==1e-10)expect_true(z$valid)
  }
})
