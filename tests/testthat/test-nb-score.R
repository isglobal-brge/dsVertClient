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
      split<-.vert_nb_theta_drift(theta,sum(w),sum(w*y),radius,r,
        sqrt(sum(delta[1:2]^2)),abs(delta[3]))
      expect_lte(abs(after-before),split)
      expect_lte(split,bound)
      sharp<-.vert_nb_theta_drift(theta,sum(w),sum(w*y),radius,r,
        sqrt(sum(delta[1:2]^2)),abs(delta[3]),sum(w*rowSums(x^2)),sum(w*y^2),
        sum(w*plogis(drop(x%*%b)-log(theta))))
      expect_lte(abs(after-before),sharp)
      expect_lte(sharp,split*(1+128*.Machine$double.eps))
    }
  }
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,0),0)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,Inf),Inf)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,1,-1,0),Inf)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,1,1,Inf),Inf)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,1,0,0),0)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,1,design_square=-1,response_square=1),Inf)
  expect_identical(.vert_nb_theta_drift(1,80,240,radius,1,probability_sum=-1),Inf)
})

test_that('NB drift uses upper enclosures of admitted design and response squares', {
  set.seed(7392);n<-120L;x<-cbind(1,matrix(rnorm(n*3),n,3));w<-runif(n,.5,2);y<-rpois(n,3)
  d<-cbind(y=y,x[,-1]);colnames(d)<-c('y',paste0('x',1:3));mass<-sum(w);first<-colSums(d*w)
  second<-crossprod(d*sqrt(w));e<-1e-4;mr<-mass-e/2;fr<-first-e/2
  center<-fr/mr;m<-.vert_moments(n,mr,center,second-e/2-mr*outer(center,center))
  attr(m,'raw.error')<-list(mass=e,first=setNames(rep(e,4),colnames(d)),second=matrix(e,4,4,dimnames=list(colnames(d),colnames(d))))
  for(intercept in c(FALSE,TRUE)) {
    z<-.vert_nb_squares(m,'y',colnames(d)[-1],intercept)
    X<-if(intercept)x else x[,-1]
    expect_gte(z$design,sum(w*rowSums(X^2)))
    expect_gte(z$response,sum(w*y^2))
  }
  class(m)<-'vert_score_moments';expect_identical(.vert_nb_squares(m,'y',colnames(d)[-1],TRUE),list(design=NULL,response=NULL))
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

test_that('theta information drift is covered on the whole parameter ball', {
  set.seed(282);n<-50L;X<-cbind(1,matrix(rnorm(2*n),n,2));y<-rnbinom(n,mu=2,size=1.5);w<-runif(n,.5,2)
  beta<-c(.2,.3,-.1);theta<-1.7;B<-max(sqrt(rowSums(X^2)))
  information<-function(b,t) {
    mu<-exp(drop(X%*%b));D<-sum(w*(trigamma(t)-trigamma(y+t)))
    A<-sum(w*(y/(t+mu)^2+mu^2/(t*(t+mu)^2)))
    c(D=D,I=D-A)
  }
  point<-information(beta,theta)
  for(radius in c(1e-7,1e-4,.03)) {
    error<-.vert_nb_theta_error(point['D'],1e-12,point['I'],1e-12,B,radius)
    for(j in 1:50) {
      d<-rnorm(4);d<-radius*d/sqrt(sum(d^2))
      shifted<-information(beta+d[1:3],theta*exp(d[4]))
      expect_lte(abs(shifted['I']-point['I']),error)
      split<-.vert_nb_theta_error(point['D'],1e-12,point['I'],1e-12,B,abs(d[4]),sqrt(sum(d[1:3]^2)))
      expect_lte(abs(shifted['I']-point['I']),split)
    }
  }
  expect_identical(.vert_nb_theta_error(1,0,1,0,1,Inf),Inf)
})

test_that('constant NB link totals reuse only the admitted moments', {
  set.seed(378);n<-80L;x<-matrix(rnorm(2*n),n,2);y<-rnbinom(n,mu=2,size=2);X<-cbind(1,x)
  d<-cbind(y=y,x1=x[,1],x2=x[,2]);center<-colMeans(d)
  m<-.vert_moments(n,n,center,crossprod(sweep(d,2,center)))
  theta<-2;b<-c(.3,0,0);q<-plogis(b[1]-log(theta));sp<-log1p(exp(b[1])/theta)
  local<-list('7'=sum(lgamma(y+theta)-lgamma(theta)-lgamma(y+1)),
    '8'=sum(digamma(theta)-digamma(y+theta)),'9'=0,'10'=0,
    '11'=sum((y+theta)*log1p(y/theta)-ifelse(y==0,0,y*log(y/theta))-lgamma(y+theta)+lgamma(theta)+lgamma(y+1)))
  prepared<-list(A=list(local_values=local,local_errors=lapply(local,function(z)1e-12),constant_factors=list(mean=list(q),softplus=list(sp))),
    B=list(constant_factors=list(mean=list(1),softplus=list(1))),C=list(constant_factors=list(mean=list(1),softplus=list(1))))
  base<-list(plan=list(family='negative.binomial',offsets=list()),moments=m,
    columns=lapply(colnames(d),function(name)list(name=name)))
  z<-.vert_row3_nb_constant(base,b,list(theta=theta),prepared)
  expected<-c(sum(y+theta)*sp,drop(crossprod(X,(y+theta)*q)),n*sp,sum(y+theta)*q,unlist(local))
  expect_equal(z$value,unname(expected),tolerance=1e-12)
  expect_true(all(z$error>=0))
  # Released affine moments can be rounded independently. Their complete
  # component enclosures must survive the constant-link shortcut.
  first<-colSums(d);second<-crossprod(d)
  for(j in seq_len(30L)) {
    mass<-n+runif(1,-1e-5,1e-5);sf<-first+runif(3,-1e-5,1e-5)
    sg<-second+matrix(runif(9,-1e-4,1e-4),3)
    perturbed<-list(n=n,mass=mass,center=sf/mass,scatter=sg-tcrossprod(sf)/mass)
    attr(perturbed,'raw.error')<-list(mass=1e-5,first=setNames(rep(1e-5,3),names(first)),
      second=matrix(1e-4,3,3,dimnames=dimnames(second)))
    base$moments<-perturbed
    bounded<-.vert_row3_nb_constant(base,b,list(theta=theta),prepared)
    expect_true(all(abs(bounded$value-expected)<=bounded$error))
  }
  expect_null(.vert_row3_nb_constant(base,c(.3,.1,0),list(theta=theta),prepared))
  base$plan$offsets<-list(list(id='offset',site='A'))
  expect_null(.vert_row3_nb_constant(base,b,list(theta=theta),prepared))
})
test_that('parameter enclosures preserve anisotropic errors inside the root ball', {
  set.seed(3172)
  for(j in 1:50) {
    x<-matrix(rnorm(16),4);h<-crossprod(x)+diag(c(.1,1,2,4));delta<-rnorm(4)*c(1e-9,1e-8,1e-7,1e-6)
    shift<-matrix(rnorm(16),4)*1e-8;shift<-(shift+t(shift))/2;used<-h+shift
    noise<-rnorm(4)*1e-12;g<-drop(h%*%delta)+noise
    ge<-abs(noise)+32*.Machine$double.eps*drop(abs(h)%*%abs(delta))
    bound<-.vert_nb_parameter_error(used,solve(used),g,ge,max(rowSums(abs(shift))),0,2*sqrt(sum(delta^2)))
    expect_true(all(abs(delta)<=bound))
  }
  for(a in c(-1e-5,1e-8,1e-5)) {
    h<-matrix(1+.6*a,1)
    bound<-.vert_nb_parameter_error(h,solve(h),a+.3*a^2,1e-18,0,.6,2*abs(a))
    expect_gte(bound,abs(a))
  }
  expect_identical(.vert_nb_parameter_error(diag(2),diag(2),c(0,0),c(0,0),0,1,Inf),rep(Inf,2))
})
test_that('saturated NB likelihood drift is bounded on the log-dispersion interval', {
  y<-c(0,1,2,7,30);w<-c(.5,2,1,.8,1.3)
  saturated<-function(theta)sum(w*((y+theta)*log1p(y/theta)-ifelse(y==0,0,y*log(y/theta))-
    lgamma(y+theta)+lgamma(theta)+lgamma(y+1)))
  for(theta in c(.1,2,100))for(delta in c(-.02,-1e-5,1e-5,.02)) {
    difference<-abs(saturated(theta*exp(delta))-saturated(theta))
    expect_lte(difference,sum(w*y)*abs(delta)+1e-10)
  }
})
test_that('joint NB information charges every dispersion multiplier', {
  for(p in c(1L,3L,5L))for(theta in c(.01,2,1e4)) {
    np<-p*(p+1L)/2L;k<-2L*np
    e<-numeric(k+2L*p+3L);e[k+seq_len(p)]<-seq_len(p)
    bound<-.vert_nb_information_error(e,p,theta,0,0,1,c(mean=0,information=0),0,0)
    perturbation<-matrix(0,p+1L,p+1L)
    perturbation[p+1L,seq_len(p)]<-theta*seq_len(p)
    perturbation[seq_len(p),p+1L]<-theta*seq_len(p)
    expect_lte(max(rowSums(abs(perturbation))),bound)
    e[]<-0;e[k+2L*p+2L]<-1
    expect_gte(.vert_nb_information_error(e,p,theta,0,0,1,c(mean=0,information=0),0,0),2*theta)
    e[]<-0;e[k+2L*p+3L]<-1
    expect_gte(.vert_nb_information_error(e,p,theta,0,0,1,c(mean=0,information=0),0,0),theta^2)
  }
})

test_that('negative-binomial starts use only released log-linear moments', {
  center<-c(y=2,x=3,z=-4);covariance<-matrix(c(1,.2,.2,2),2)
  beta<-c(.2,-.1);variance<-drop(t(beta)%*%covariance%*%beta)
  scatter<-matrix(0,3,3,dimnames=list(names(center),names(center)))
  scatter[-1,-1]<-covariance*300;scatter[-1,1]<-scatter[1,-1]<-drop(covariance%*%beta)*600
  scatter[1,1]<-300*(2+4*(1.5*exp(variance)-1))
  m<-list(mass=300,center=center,scatter=scatter)
  z<-.vert_nb_proposal(m,'y',c('x','z'))
  expect_equal(unname(z$beta),unname(c(log(2)-sum(center[-1]*beta)-variance/2,beta)),tolerance=1e-14)
  expect_equal(z$theta,2,tolerance=1e-14)
  m$scatter[-1,-1]<-0
  expect_null(.vert_nb_proposal(m,'y',c('x','z')))
})

test_that('a rejected three-owner NB precision proposal restores the former sequence', {
  set.seed(6142);n<-250L;d<-data.frame(x=rnorm(n),z=rnorm(n))
  d$y<-rnbinom(n,mu=exp(.2+.3*d$x-.2*d$z),size=2)
  X<-model.matrix(~x+z,d);y<-d$y;p<-ncol(X);all<-as.matrix(d[c('y','x','z')])
  center<-colMeans(all);m<-.vert_moments(n,n,center,crossprod(sweep(all,2,center)))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0);attr(m,'traffic')<-traffic;attr(m,'profiles')<-list()
  base<-list(moments=m,recipe=list(terms=terms(y~x+z)),columns=lapply(colnames(all),function(name)list(name=name)),
    model='test',plan=list(session='test',n=n,offsets=list()),prepared=list())
  conns<-list(A='a',B='b',C='c');admitted<-fractions<-tolerances<-numeric();information<-0L
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,
    .vert_protected_moments=function(...) {admitted<<-c(admitted,list(...)$fraction);base},
    .vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(setNames(rep(list(list(radius=1,design_radius=5,predictor_error=0)),3),names(conns)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },.vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
      t<-approximation$theta;mu<-exp(drop(X%*%coefficients));q<-mu/(t+mu);sp<-log1p(mu/t)
      pack<-function(h)unlist(lapply(seq_len(p),function(i)h[i,seq_len(i)]))
      if(kind=='score') {
        value<-c(sum((y+t)*sp),drop(crossprod(X,(y+t)*q)),sum(sp),sum((y+t)*q),
          sum(lgamma(y+t)-lgamma(t)-lgamma(y+1)),sum(digamma(t)-digamma(y+t)),0,0,
          sum((y+t)*log1p(y/t)-ifelse(y==0,0,y*log(y/t))-lgamma(y+t)+lgamma(t)+lgamma(y+1)))
        fe<-c(mean=0,softplus=0)
        if(approximation$tolerance<=1e-12){fractions<<-c(fractions,fraction);tolerances<<-c(tolerances,approximation$tolerance)}
        error<-rep(1e-13,length(value))
      } else {
        information<<-information+1L
        value<-c(pack(crossprod(X,X*((y+t)*q*(1-q)))),pack(crossprod(X,X*q)),drop(crossprod(X,q)),
          drop(crossprod(X,(y+t)*q*(1-q))),sum((y+t)*q*(1-q)),sum(q),sum(trigamma(t)-trigamma(y+t)))
        fe<-c(mean=0,information=0);error<-rep(if(information==1L)1e-3 else 1e-13,length(value))
      }
      list(value=value,error=error,function_error=fe,traffic=traffic,profiles=list())
    },.package='dsVertClient')
  fit<-suppressMessages(.vert_nb(y~x+z,'D',NULL,NULL,NULL,list(),conns,'na.omit'))
  ref<-MASS::glm.nb(y~x+z,d,control=glm.control(epsilon=1e-15,maxit=200))
  expect_equal(admitted[1:2],c(52,56));expect_true(all(c(50,56)%in%fractions))
  expect_true(all(c(1e-12,1e-14)%in%tolerances));expect_gte(information,2L)
  expect_lt(max(abs(coef(fit)-coef(ref))),1e-8);expect_lt(abs(fit$theta-ref$theta),1e-8)
  expect_true(all(c(fit$score.error,fit$se.error,fit$theta.error,fit$theta.se.error)<=1e-8))
})
