lasso_mock <- function(d,family,offset=TRUE) {
  n<-nrow(d);x<-model.matrix(~x1+x2+x3,d);y<-d$y;w<-d$w;o<-if(offset)d$o else rep(0,n)
  all<-cbind(y=y,as.matrix(d[c('x1','x2','x3')]));mass<-sum(w);center<-colSums(all*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(all,2,center)*sqrt(w)))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  attr(m,'traffic')<-traffic;attr(m,'profiles')<-list();attr(m,'quantization')<-0
  formula<-if(offset)y~x1+x2+x3+offset(o) else y~x1+x2+x3
  base<-list(moments=m,recipe=list(terms=terms(formula)),columns=lapply(colnames(all),function(name)list(name=name,site='A')),
    model='test',plan=list(session='test',n=n),prepared=list())
  score<-function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
    eta<-drop(x%*%coefficients)+o
    mu<-if(family=='binomial')plogis(eta) else exp(eta)
    if(kind=='constants')value<-if(family=='binomial')c(0,sum(w*y*o)) else
      c(sum(w*ifelse(y==0,0,y*log(y))),sum(w*lgamma(y+1)),0,sum(w*y*o),sum(w*exp(o))) else
    value<-switch(kind,
      score=c(if(family=='binomial')sum(w*log1p(exp(eta))) else sum(w*mu),drop(crossprod(x,w*mu))),
      information={v<-if(family=='binomial')mu*(1-mu) else mu;h<-crossprod(x*sqrt(w*v));unlist(lapply(1:4,function(i)h[i,seq_len(i)]))})
    fe<-if(family=='binomial'&&kind!='constants')setNames(rep(0,if(kind=='score')2L else 1L),if(kind=='score')c('mean','softplus') else 'information') else numeric()
    list(value=value,error=rep(0,length(value)),function_error=fe,traffic=traffic,profiles=list())
  }
  list(base=base,score=score,formula=formula)
}

test_that("binomial and Poisson lasso agree with tightly converged glmnet", {
  skip_if_not_installed("glmnet")
  set.seed(808);n<-600L
  d<-data.frame(x1=rnorm(n),x2=rnorm(n),x3=rnorm(n),o=rnorm(n,sd=.1),w=sample(1:3,n,replace=TRUE))
  d$x2<-.6*d$x1+.8*d$x2
  for(family in c('binomial','poisson'))for(offset in c(FALSE,TRUE)) {
    eta<-.2+.5*d$x1-.4*d$x2+.05*d$x3+if(offset)d$o else 0
    d$y<-if(family=='binomial')rbinom(n,1,plogis(eta)) else rpois(n,exp(eta))
    mock<-lasso_mock(d,family,offset);conns<-list(A='a',B='b')
    testthat::local_mocked_bindings(
      .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)mock$base,.vert_request=function(...)list(),
      .vert_model_call=function(conns,data,model,action,request=list(),...) {
        if(action=='bands')return(setNames(rep(list(list(radius=8,predictor_error=0,design_radius=8)),2),c('A','B')))
        if(action=='series')return(list(A=list(series=list())))
        list()
      },.vert_score_pass=mock$score,.package='dsVertClient')
    lambda<-c(.08,.02,.004)
    fit<-.vert_penalized_shape(.vert_lasso(mock$formula,'D',get(family)(),lambda,TRUE,'w',NULL,if(offset)'o' else NULL,list(),conns,'na.omit'),get(family)(),lambda)
    x<-as.matrix(d[c('x1','x2','x3')])
    ref<-glmnet::glmnet(x,d$y,family=family,weights=d$w,offset=if(offset)d$o else NULL,lambda=lambda,standardize=TRUE,
      control=list(thresh=1e-20,maxit=1e7))
    expect_equal(unname(fit$coefficients),unname(as.matrix(coef(ref))),tolerance=1e-8)
    expect_equal(unname(fit$dev.ratio),unname(ref$dev.ratio),tolerance=1e-8)
    expect_equal(fit$nulldev,ref$nulldev,tolerance=1e-8)
    expect_identical(unname(fit$df),unname(ref$df))
    expect_true(all(fit$coefficient.error<=1e-8))
    # Independent KKT check on the pooled rows at every lambda.
    xs<-sqrt(colSums(d$w*sweep(x,2,colSums(d$w*x)/sum(d$w))^2)/sum(d$w))
    for(k in seq_along(lambda)) {
      b<-fit$coefficients[,k];eta<-drop(cbind(1,x)%*%b)+if(offset)d$o else 0
      mu<-if(family=='binomial')plogis(eta) else exp(eta)
      g<-colSums(d$w*(mu-d$y)*cbind(1,x))/sum(d$w)
      expect_lt(abs(g[1]),1e-8)
      active<-b[-1]!=0
      expect_lt(max(c(0,abs(g[-1][active]/xs[active]+lambda[k]*sign(b[-1][active])))),1e-8)
      expect_true(all(abs(g[-1][!active]/xs[!active])<=lambda[k]+1e-8))
    }
  }
})

test_that("the lasso subgradient bound and quadratic step are exact on small cases", {
  r<-.vert_lasso_residual(c(0,.5,0,-1),c(.3,-1.2,.4,2.5),rep(.01,4),c(0,1,1,2),rep(.001,4))
  expect_equal(r,c(.31,.211,0,.511))
  h<-matrix(c(2,.3,.3,1),2);a<-c(-1,.2);c<-c(0,.5)
  z<-.vert_lasso_quadratic(a,h,c,c(0,0))
  objective<-function(z)sum(a*z)+drop(z%*%h%*%z)/2+sum(c*abs(z))
  expect_lte(objective(z),min(apply(expand.grid(seq(-1,1,.01),seq(-1,1,.01)),1,objective))+1e-12)
  expect_error(ds.vert.lasso(y~x,"D",lambda=.1,family=stats::Gamma()),"gaussian, binomial")
})
