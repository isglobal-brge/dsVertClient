test_that("NB dispersion information drift covers the joint parameter ball", {
  set.seed(614);n<-80L;x<-cbind(1,rnorm(n));y<-rpois(n,3);w<-runif(n,.5,2)
  radius<-max(sqrt(rowSums(x^2)));b<-c(-.4,.7)
  information<-function(beta,theta) {
    p<-plogis(drop(x%*%beta)-log(theta))
    first<-vapply(y,function(count)if(count)sum((theta/(theta+seq_len(count)-1))^2) else 0,numeric(1))
    sum(w*(first-theta*p^2-y*(1-p)^2))
  }
  for(theta in c(.3,1,7))for(r in c(1e-5,.1,.4)) {
    bound<-.vert_nb_theta_drift(theta,sum(w),sum(w*y),radius,r)
    before<-information(b,theta)
    for(i in seq_len(12L)) {
      delta<-rnorm(3);delta<-delta*r/sqrt(sum(delta^2))
      after<-information(b+delta[1:2],theta*exp(delta[3]))
      expect_lte(abs(after-before),bound)
    }
  }
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,0),0)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,Inf),Inf)
})

test_that("NB inference and real factor error bounds agree with MASS", {
  skip_if_not_installed("dsVert")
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
  srv<-function(name)getFromNamespace(name,"dsVert")
  col<-function(name,site,id)list(name=name,site=site,factors=list(list(id=id,site=site,code=1L,column=1L)))
  plan<-list(formula="y~x+z+offset(o)",keys=list(A="A",B="B"),parameters=3L,
    columns=list(col("y","A","e1"),col("x","A","e2"),col("z","B","e3")),weight=list(id="e5",site="B",code=1L,column=1L))
  parents<-setNames(lapply(c("A","B"),function(site) {
    a<-new.env(parent=emptyenv());a$id<-"test";a$n<-n;a$site<-site;a$family<-"negative.binomial";a$done<-1:2;a$plan<-plan
    values<-if(site=="A")list(e1=y,e2=d$x) else list(e3=d$z,e4=d$o,e5=w)
    a$expressions<-lapply(values,function(v)list(one=matrix(v,ncol=1),two=matrix(v,ncol=1)))
    a$roles<-if(site=="A")list(e1="response",e2="predictor") else list(e3="predictor",e4="offset",e5="weight")
    a
  }),c("A","B"))
  # Synthetic plaintext totals isolate the consumer; certified factors and their
  # runtime error budgets are the real server implementation.
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)base,.vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(lapply(parents[names(conns)],function(a)srv('.model_score_bands')(a,request)))
      if(action=='series')return(list(A=srv('.model_score_series')(parents$A,request)))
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
      request<-c(list(coefficients=coefficients,kind=kind),approximation)
      parts<-lapply(parents,function(a)srv('.model_link_factors')(a,request,srv('.model_link_predictor')(a,request),names(approximation$series)))
      fe<-vapply(names(approximation$series),function(fun) {
        a<-parts[[1]];b<-parts[[2]];aa<-a$amplitudes[[fun]];ab<-b$amplitudes[[fun]];ea<-a$errors[[fun]];eb<-b$errors[[fun]]
        a$approximation[[fun]]+sum(ea*ab+eb*aa+ea*eb+12*.Machine$double.eps*(aa+ea)*(ab+eb))
      },numeric(1))
      list(value=value,error=rep(1e-8*2^(44-fraction),length(value)),function_error=fe,traffic=traffic,profiles=list())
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
