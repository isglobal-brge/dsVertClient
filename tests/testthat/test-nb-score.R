test_that("joint NB score and inference agree with MASS", {
  set.seed(614);n<-1000L
  d<-data.frame(x=rnorm(n),z=rnorm(n),w=runif(n,.5,2),o=rnorm(n,sd=.1))
  d$z<-.7*d$x+sqrt(1-.7^2)*d$z
  d$y<-rnbinom(n,mu=exp(.2+.3*d$x-.2*d$z+d$o),size=2)
  x<-model.matrix(~x+z,d);y<-d$y;w<-d$w;p<-ncol(x)
  all<-as.matrix(d[c('y','x','z')]);mass<-sum(w);center<-colSums(all*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(all,2,center)*sqrt(w)))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  attr(m,'traffic')<-traffic;attr(m,'profiles')<-list();attr(m,'weight_min')<-min(w)
  base<-list(moments=m,recipe=list(terms=terms(y~x+z+offset(o))),
    columns=lapply(c('y','x','z'),function(name)list(name=name)),model='test',plan=list(session='test',n=n))
  conns<-list(A='a',B='b')
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)base,.vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(list(A=list(radius=4,design_radius=8),B=list(radius=4,design_radius=8)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },
    .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
      t<-approximation$theta;eta<-drop(x%*%coefficients)+d$o;q<-plogis(eta-log(t));sp<-log1p(exp(eta)/t)
      pack<-function(h)unlist(lapply(seq_len(p),function(i)h[i,seq_len(i)]))
      value<-if(kind=='score')c(sum(w*(y+t)*sp),drop(crossprod(x,w*(y+t)*q)),
        sum(w*sp),sum(w*(y+t)*q),sum(w*(lgamma(y+t)-lgamma(t)-lgamma(y+1))),
        sum(w*(digamma(t)-digamma(y+t))),0,sum(w*y*d$o),
        sum(w*((y+t)*log1p(y/t)-ifelse(y==0,0,y*log(y/t))-lgamma(y+t)+lgamma(t)+lgamma(y+1)))) else
        c(pack(crossprod(x,x*(w*(y+t)*q*(1-q)))),pack(crossprod(x,x*(w*q))),
          drop(crossprod(x,w*q)),drop(crossprod(x,w*(y+t)*q*(1-q))),
          sum(w*(y+t)*q*(1-q)),sum(w*q),sum(w*(trigamma(t)-trigamma(y+t))))
      list(value=value,error=rep(0,length(value)),function_error=c(mean=0,softplus=0,information=0),traffic=traffic,profiles=list())
    },.package='dsVertClient')
  fit<-.vert_nb(y~x+z+offset(o),'D','w',NULL,NULL,list(),conns,'na.omit')
  ref<-MASS::glm.nb(y~x+z+offset(o),data=d,weights=w,control=glm.control(epsilon=1e-13,maxit=100))
  # theta.ml's default stopping tolerance is independent of glm.control.
  # Recompute its conditional information at a tightly converged theta.
  ref$SE.theta<-unname(attr(MASS::theta.ml(d$y,fitted(ref),weights=d$w,limit=100,eps=1e-12),"SE"))
  expect_equal(coef(fit),coef(ref),tolerance=1e-8)
  expect_equal(fit$theta,ref$theta,tolerance=1e-8)
  expect_equal(fit$SE.theta,ref$SE.theta,tolerance=1e-8)
  expect_equal(fit$se,sqrt(diag(vcov(ref))),tolerance=1e-8)
  expect_equal(fit$deviance,ref$deviance,tolerance=1e-8)
  expect_equal(fit$null.deviance,ref$null.deviance,tolerance=1e-8)
  expect_equal(as.numeric(logLik(fit)),as.numeric(logLik(ref)),tolerance=1e-8)
})
