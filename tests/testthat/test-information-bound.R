test_that("local Gram bounds cover full-design row-weight perturbations", {
  set.seed(319)
  for(n in c(31L,1000L))for(p in c(2L,9L)) {
    x<-matrix(rnorm(n*p),n,p);colnames(x)<-paste0("x",seq_len(p))
    x[,1]<-x[,1]+5
    owner<-rep(c("A","B","C"),length.out=p)
    center<-colMeans(x);scatter<-crossprod(sweep(x,2,center))
    # Cross-owner blocks are absent in the score-base producer.
    for(i in seq_len(p))for(j in seq_len(p))if(owner[i]!=owner[j])scatter[i,j]<-0
    m<-list(n=n,mass=n,center=center,scatter=scatter)
    attr(m,"prepared")<-list(A=list(),B=list(),C=list())
    columns<-c(list(list(name="y",site="A")),lapply(seq_len(p),function(i)list(name=colnames(x)[i],site=owner[i])))
    for(intercept in c(FALSE,TRUE)) {
      design<-if(intercept)cbind(1,x) else x
      bound<-.vert_design_gram_bound(m,columns,intercept)
      expect_gte(bound,max(eigen(crossprod(design),symmetric=TRUE,only.values=TRUE)$values))
      delta<-runif(n,-1e-5,1e-5)
      perturbation<-crossprod(design,delta*design)
      expect_gte(1e-5*bound,max(abs(eigen(perturbation,symmetric=TRUE,only.values=TRUE)$values)))
    }
    attr(m,"raw.error")<-list()
    expect_null(.vert_design_gram_bound(m,columns,TRUE))
  }
})

test_that("full affine moments bound row-weight perturbations with raw-total errors", {
  set.seed(7391)
  for(p in c(2L,9L))for(location in c(0,20)) {
    n<-150L;x<-matrix(rnorm(n*p),n,p)+location;colnames(x)<-paste0('x',seq_len(p))
    w<-runif(n,.5,2);d<-cbind(y=rnorm(n),x);mass<-sum(w);first<-colSums(d*w);second<-crossprod(d,d*w)
    second<-(second+t(second))/2
    columns<-c(list(list(name='y',site='A')),lapply(colnames(x),function(name)list(name=name,site='joint')))
    for(i in 1:5) {
      mr<-mass+runif(1,-1e-4,1e-4);fr<-first+runif(p+1L,-1e-4,1e-4)
      noise<-matrix(runif((p+1L)^2,-1e-4,1e-4),p+1L);noise<-(noise+t(noise))/2
      center<-fr/mr;m<-.vert_moments(n,mr,center,second+noise-mr*outer(center,center))
      attr(m,'raw.error')<-list(mass=1e-4,first=setNames(rep(1e-4,p+1L),colnames(d)),
        second=matrix(1e-4,p+1L,p+1L,dimnames=list(colnames(d),colnames(d))))
      for(intercept in c(FALSE,TRUE)) {
        X<-if(intercept)cbind(1,x) else x
        bound<-.vert_design_gram_bound(m,columns,intercept)
        expect_gte(bound,max(eigen(crossprod(X,X*w),symmetric=TRUE,only.values=TRUE)$values))
        delta<-runif(n,-1e-5,1e-5)
        change<-crossprod(X,X*(w*delta))
        expect_gte(1e-5*bound,max(abs(eigen(change,symmetric=TRUE,only.values=TRUE)$values)))
      }
    }
    class(m)<-'vert_score_moments'
    expect_null(.vert_design_gram_bound(m,columns,TRUE))
  }
})

test_that("a spectral information bound covers diagonal covariance changes", {
  set.seed(943);n<-1000L
  x<-cbind(1,matrix(rnorm(n*4),n,4));y<-rnorm(n)
  data<-cbind(y=y,x[,-1]);colnames(data)<-c("y",paste0("x",1:4))
  m<-list(n=n,mass=n,center=colMeans(data),scatter=crossprod(scale(data,scale=FALSE)))
  attr(m,"quantization")<-0;attr(m,"weight_min")<-1
  truth<-.25*crossprod(x);delta<-1e-10
  h<-truth+crossprod(x,x*runif(n,-delta,delta))
  inverse<-solve(h)
  bound<-delta*max(rowSums(abs(crossprod(x))))
  z<-.vert_glm_certificate(m,h,inverse,rep(0,5),rep(0,5),rep(0,15),
    "y",paste0("x",1:4),TRUE,max(sqrt(rowSums(x*x))),bound)
  expect_true(z$valid)
  expect_gte(z$se,max(abs(sqrt(diag(inverse))-sqrt(diag(solve(truth))))))
})

test_that("coefficient balls propagate each variance in Loewner order", {
  set.seed(732);n<-200L
  x<-cbind(1,matrix(rnorm(n*4),n,4));x[,3]<-.8*x[,2]+.2*x[,3]
  b<-c(.1,.2,-.1,.15,-.2);truth<-plogis(drop(x%*%b))
  data<-cbind(y=truth,x[,-1]);colnames(data)<-c("y",paste0("x",1:4))
  m<-list(n=n,mass=n,center=colMeans(data),scatter=crossprod(scale(data,scale=FALSE)))
  attr(m,"quantization")<-0;attr(m,"weight_min")<-1
  for(shift in c(0,1e-12,1e-11))for(weight_error in c(0,1e-13)) {
    mu<-plogis(drop(x%*%(b+shift)))
    h<-crossprod(x*sqrt(mu*(1-mu)));inverse<-solve(h)
    gradient<-drop(crossprod(x,mu-truth))
    z<-.vert_glm_certificate(m,h,inverse,gradient,rep(1e-14,5),rep(1e-13,15),
      "y",paste0("x",1:4),TRUE,max(sqrt(rowSums(x*x))),weight_error=weight_error,
      residual_mass=sum(sqrt(rowSums(x*x))))
    target<-crossprod(x*sqrt(truth*(1-truth)/(1+weight_error)))
    expect_gte(z$se,max(abs(sqrt(diag(inverse))-sqrt(diag(solve(target))))))
    expect_gte(z$coef,sqrt(5)*shift)
  }
})

test_that("the information proposal reserves an SE budget", {
  for(s in c(.01,1,100))for(multiplier in c(1,4)) {
    inverse<-s*matrix(c(2,.2,.2,1),2)
    budget<-.vert_information_budget(inverse,goal=1e-8*multiplier)
    norm<-max(rowSums(abs(inverse)));delta<-norm^2*budget/(1-norm*budget)
    bound<-delta/(sqrt(min(diag(inverse)))+sqrt(min(diag(inverse))-delta))
    expect_gt(budget,0);expect_lt(bound,1e-8*multiplier/8)
  }
})
test_that("the solved score certifies a root without the worst curvature in every direction", {
  set.seed(127);n<-200L;x<-cbind(1,.1*rnorm(n),10*rnorm(n));truth<-c(.1,.2,-.1)
  y<-plogis(drop(x%*%truth));data<-cbind(y=y,x=x[,2],z=x[,3])
  center<-colMeans(data);m<-.vert_moments(n,n,center,crossprod(sweep(data,2,center)))
  attr(m,'raw.error')<-list(first=setNames(numeric(3),colnames(data)),second=matrix(0,3,3,dimnames=list(colnames(data),colnames(data))))
  for(step in c(1e-11,4e-12,1e-12)) {
    b<-truth+c(0,0,step);mu<-plogis(drop(x%*%b))
    gradient<-drop(crossprod(x,mu-y));h<-crossprod(x,x*(mu*(1-mu)));inverse<-solve(h)
    error<-rep(1e-12,3)
    z<-.vert_glm_certificate(m,h,inverse,gradient,error,0,'y',c('x','z'),TRUE,
      row_bound=max(sqrt(rowSums(x^2))))
    expect_true(z$valid)
    expect_lte(sqrt(sum((b-truth)^2)),z$coef)
    old<-2*max(rowSums(abs(inverse)))*sqrt(sum((abs(gradient)+error)^2))
    expect_lt(z$coef,old/10)
  }
})
