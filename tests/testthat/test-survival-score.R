survival_reference <- function(d,breaks,formula) {
  Surv<-survival::Surv
  pp<-survival::survSplit(Surv(time,event)~.,data=d,cut=breaks,episode="period")
  pp$period<-factor(pp$period)
  glm(formula,family=binomial,data=pp,weights=w,control=glm.control(epsilon=1e-15,maxit=100))
}

survival_mock <- function(d,breaks,intercept=TRUE,link="logit") {
  n<-nrow(d);period<-1L+findInterval(d$time,breaks,left.open=TRUE);k<-max(period);w<-d$w
  x<-model.matrix(~x+z,d);risk<-sapply(seq_len(k),function(j)as.numeric(period>=j))
  death<-sapply(seq_len(k),function(j)as.numeric(period==j&d$event==1))
  all<-cbind(event=d$event,as.matrix(d[c('x','z')]));mass<-sum(w);center<-colSums(all*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(all,2,center)*sqrt(w)))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0);attr(m,'traffic')<-traffic;attr(m,'profiles')<-list()
  base<-list(moments=m,recipe=list(terms=terms(event~x+z+offset(o))),columns=lapply(colnames(all),function(name)list(name=name)),
    model='test',plan=list(session='test',n=n,periods=k),prepared=list())
  score<-function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
    if(kind=='constants') {
      value<-c(colSums(w*death),colSums(w*risk),sum(period),drop(crossprod(x,w*d$event)),rep(0,length(conns)-1L),sum(w*d$event*d$o))
      fe<-numeric()
    } else if(link=="cloglog") {
      eta<-drop(x%*%coefficients)+d$o;alpha<-unlist(approximation$periods)
      u<-exp(sapply(alpha,function(a)a+eta));E<-expm1(u);exact<-w*(risk-death)*u
      block<-function(curvature) {
        h<-crossprod(x[,-1],x[,-1]*rowSums(curvature))
        c(unlist(lapply(seq_len(ncol(h)),function(i)h[i,seq_len(i)])),unlist(lapply(seq_len(k),function(j)drop(crossprod(x,curvature[,j])))))
      }
      value<-switch(kind,
        gradient=c(unlist(lapply(seq_len(k),function(j)drop(crossprod(x,exact[,j])))),
          unlist(lapply(seq_len(k),function(j)drop(crossprod(x,w*death[,j]*u[,j]/E[,j]))))),
        objective=c(colSums(exact),colSums(w*death*(-log(-expm1(-u))))),
        information=block(w*risk*u^2/E),
        observed=c(block(w*risk*u^2/E),block(exact+w*death*u*((u-1)*exp(u)+1)/E^2)))
      if(kind=='gradient'&&isTRUE(approximation$gradient_sum)) {
        v<-matrix(value,ncol=2L*k)
        v<-v[,seq_len(k),drop=FALSE]-v[,k+seq_len(k),drop=FALSE]
        value<-c(rowSums(v[-1,,drop=FALSE]),v[1,])
      }
      funs<-switch(kind,gradient='cmean',objective='csoftplus',information='cinformation',observed=c('cinformation','cobserved'))
      fe<-setNames(rep(0,k*length(funs)),paste0(rep(funs,each=k),seq_len(k)))
    } else {
      eta<-drop(x%*%coefficients)+d$o;alpha<-unlist(approximation$periods)
      v<-sapply(alpha,function(a)a+eta);q<-plogis(v)
      value<-switch(kind,
        gradient=unlist(lapply(seq_len(k),function(j)drop(crossprod(x,w*risk[,j]*q[,j])))),
        objective=colSums(w*risk*(pmax(v,0)+log1p(exp(-abs(v))))),
        information={
          curvature<-w*risk*q*(1-q);h<-crossprod(x[,-1],x[,-1]*rowSums(curvature))
          c(unlist(lapply(seq_len(ncol(h)),function(i)h[i,seq_len(i)])),unlist(lapply(seq_len(k),function(j)drop(crossprod(x,curvature[,j])))))
        })
      if(kind=='gradient'&&length(conns)==3L) {
        v<-matrix(value,ncol=k);value<-c(v[1,],rowSums(v[-1,,drop=FALSE]))
      }
      fun<-switch(kind,gradient='mean',objective='softplus',information='information')
      fe<-setNames(rep(0,k),paste0(fun,seq_len(k)))
    }
    list(value=value,error=rep(0,length(value)),function_error=fe,traffic=traffic,profiles=list())
  }
  list(base=base,score=score,k=k)
}

test_that("discrete-time survival matches glm on survSplit person-period rows", {
  set.seed(731);n<-800L
  d<-data.frame(x=rnorm(n),z=rnorm(n),o=rnorm(n,sd=.1),w=sample(1:2,n,replace=TRUE))
  d$z<-.6*d$x+.8*d$z
  d$time<-pmax(.05,round(rexp(n,exp(-.8+.4*d$x-.3*d$z+d$o)),2));d$event<-rbinom(n,1,.75)
  breaks<-c(.4,1,2.2)
  for(owners in 2:3)for(intercept in c(TRUE,FALSE)) {
    mock<-survival_mock(d,breaks);conns<-as.list(setNames(letters[seq_len(owners)],LETTERS[seq_len(owners)]));k<-mock$k
    testthat::local_mocked_bindings(
      .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)mock$base,.vert_request=function(...)list(),
      .vert_model_call=function(conns,data,model,action,request=list(),...) {
        if(action=='bands')return(setNames(rep(list(list(radius=as.list(rep(8,k)),predictor_error=as.list(rep(0,k)),design_radius=8)),owners),names(conns)))
        if(action=='series')return(list(A=list(series=list())))
        list()
      },.vert_score_pass=mock$score,.package='dsVertClient')
    formula<-if(intercept)survival::Surv(time,event)~x+z+offset(o) else survival::Surv(time,event)~0+x+z+offset(o)
    fit<-.vert_survival(formula,'D',breaks,'w',NULL,NULL,list(),conns,'na.omit')
    ref<-survival_reference(d,breaks,if(intercept)event~period+x+z+offset(o) else event~0+period+x+z+offset(o))
    expect_equal(unname(coef(fit)),unname(coef(ref)),tolerance=1e-8)
    expect_equal(unname(fit$se),unname(sqrt(diag(vcov(ref)))),tolerance=1e-8)
    expect_equal(fit$deviance,deviance(ref),tolerance=1e-10)
    expect_equal(fit$null.deviance,ref$null.deviance,tolerance=1e-10)
    expect_equal(fit$aic,AIC(ref),tolerance=1e-10)
    expect_equal(fit$df.residual,ref$df.residual);expect_equal(fit$df.null,ref$df.null)
    expect_equal(nobs(fit),nobs(ref))
    expect_identical(names(coef(fit))[seq_len(k)],if(intercept)c("(Intercept)",paste0("period",2:k)) else paste0("period",1:k))
  }
})

# glm's Fisher scoring stops short for cloglog; Newton steps on the observed
# information reach the maximum likelihood solution.
cloglog_reference <- function(d,breaks,formula) {
  Surv<-survival::Surv
  pp<-survival::survSplit(Surv(time,event)~.,data=d,cut=breaks,episode="period");pp$period<-factor(pp$period)
  ref<-glm(formula,family=binomial("cloglog"),data=pp,weights=w,control=glm.control(epsilon=1e-15,maxit=100))
  X<-model.matrix(ref);y<-ref$y;w<-ref$prior.weights;o<-if(is.null(ref$offset))0 else ref$offset;b<-coef(ref)
  for(iteration in 1:20) {
    u<-exp(drop(X%*%b)+o);E<-expm1(u)
    step<-solve(crossprod(X,X*(w*ifelse(y==1,u*((u-1)*exp(u)+1)/E^2,u))),drop(crossprod(X,w*ifelse(y==1,-u/E,u))))
    b<-b-step;if(max(abs(step))<1e-14)break
  }
  u<-exp(drop(X%*%b)+o)
  list(coefficients=b,se=sqrt(diag(solve(crossprod(X,X*(w*u^2/expm1(u)))))),X=X,y=y,w=w,o=o)
}

test_that("cloglog survival certifies its coefficients with the observed information", {
  set.seed(733);n<-600L
  d<-data.frame(x=rnorm(n),z=rnorm(n),o=rnorm(n,sd=.1),w=sample(1:2,n,replace=TRUE))
  d$z<-.6*d$x+.8*d$z
  d$time<-pmax(.05,round(rexp(n,exp(-.6+.4*d$x-.3*d$z+d$o)),2));d$event<-rbinom(n,1,.8)
  breaks<-c(.5,1.2)
  for(owners in 2:3) {
  mock<-survival_mock(d,breaks,link="cloglog");conns<-as.list(setNames(letters[seq_len(owners)],LETTERS[seq_len(owners)]));k<-mock$k
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)mock$base,.vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(setNames(rep(list(list(radius=as.list(rep(8,k)),predictor_error=as.list(rep(0,k)),design_radius=8)),owners),names(conns)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },.vert_score_pass=mock$score,.package='dsVertClient')
  fit<-.vert_survival(survival::Surv(time,event)~x+z+offset(o),'D',breaks,'w',NULL,NULL,list(),conns,'na.omit',link="cloglog")
  ref<-cloglog_reference(d,breaks,event~period+x+z+offset(o))
  expect_lt(max(abs(coef(fit)-ref$coefficients)),1e-8)
  expect_lt(max(abs(fit$se-ref$se)),1e-8)
  expect_lte(fit$score.error,1e-8);expect_lte(fit$se.error,1e-8)
  }
})

test_that("the cloglog certificate refuses a tolerance tighter than its radius", {
  set.seed(734);n<-400L
  d<-data.frame(x=rnorm(n),o=0,w=1);d$time<-pmax(.05,round(rexp(n,exp(-.5+.5*d$x)),2));d$event<-rbinom(n,1,.7)
  ref<-cloglog_reference(d,c(.6,1.5),event~0+period+x)
  X<-ref$X;y<-ref$y;w<-ref$w;u<-exp(drop(X%*%ref$coefficients));E<-expm1(u)
  # Coefficients ordered as the client's (slopes, then period effects).
  X<-X[,c(ncol(X),seq_len(ncol(X)-1L))];k<-ncol(X)-1L
  fisher<-crossprod(X,X*(w*u^2/E));observed<-crossprod(X,X*(w*ifelse(y==1,u*((u-1)*exp(u)+1)/E^2,u)))
  gradient<-drop(crossprod(X,w*ifelse(y==1,-u/E,u)))
  zero<-0*fisher;mass<-abs(crossprod(abs(X),abs(X)*w))
  certify<-function(goal,gradient_error=rep(1e-12,length(gradient)))
    .vert_cloglog_certificate(fisher,solve(fisher),gradient,gradient_error,zero+1e-12,max(rowSums(mass)),
      observed,solve(observed),zero+1e-12,sqrt(max(rowSums(X^2))),mass,1e-15,k,goal=goal)
  z<-certify(1e-8);expect_true(z$valid);expect_lt(z$coef,1e-8)
  expect_false(certify(z$coef/2)$valid)
  # A score error the curvature cannot absorb is refused as well.
  expect_false(certify(1e-8,rep(1e-3,length(gradient)))$valid)
})

test_that("survival formulas and breaks are checked before computing", {
  expect_error(.vert_surv_formula(y~x),"Surv")
  expect_identical(.vert_surv_formula(survival::Surv(t,e)~x)$time,"t")
  z<-.vert_surv_formula(Surv(t,e)~0+x);expect_false(z$intercept);expect_identical(attr(terms(z$formula),"intercept"),1L)
  expect_identical(deparse(z$formula[[2]]),"e")
  conns<-list(A=structure(list(),class="mock"),B=structure(list(),class="mock"))
  expect_error(ds.vert.survglm(Surv(t,e)~x,"D",breaks=c(2,1),datasources=conns),"increasing")
  expect_error(ds.vert.survglm(Surv(t,e)~x,"D",breaks=c(1,2),datasources=conns["A"]),"two or three owners")
})
