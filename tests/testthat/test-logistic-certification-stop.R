test_that("coarse score uncertainty is refined before buying information", {
  for(owners in 2:3) {
  for(retry_objective in if(owners==3L)c(FALSE,TRUE) else FALSE) {
  source(test_path('..','step2k-logistic-fixture.R'),local=TRUE)
  d<-step2k_logistic_fixture();x<-cbind(1,d$x);y<-d$y;n<-nrow(x);p<-ncol(x)
  formula<-reformulate(colnames(d$x),response='y');all<-cbind(y=y,d$x)
  center<-colMeans(all);scatter<-crossprod(sweep(all,2,center))
  m<-dsVertClient:::.vert_moments(n,n,center,scatter)
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  attr(m,'traffic')<-traffic;attr(m,'profiles')<-list();attr(m,'quantization')<-1e-8
  attr(m,'weight_min')<-1;attr(m,'prepared')<-list(A=list(),B=list())
  cols<-lapply(seq_len(ncol(all)),function(i)list(name=colnames(all)[i],site=if(i<=11)'A' else 'B'))
  base<-list(moments=m,recipe=list(terms=terms(formula)),columns=cols,model='model-test',plan=list(session='test',n=n))
  passes<-character();precision<-budget<-targets<-numeric();conns<-list(A='a',B='b',C='c')[seq_len(owners)]
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,
    .vert_protected_moments=function(...)base,
    .vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(setNames(rep(list(list(radius=4,design_radius=16)),owners),names(conns)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },
    .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
      passes<<-c(passes,kind);precision<<-c(precision,fraction);budget<<-c(budget,approximation$tolerance)
      targets<<-c(targets,if(is.null(approximation$quantization_target))NA_real_ else approximation$quantization_target)
      eta<-drop(x%*%coefficients);mu<-plogis(eta)
      value<-switch(kind,gradient=drop(crossprod(x,mu)),
        objective=sum(pmax(eta,0)+log1p(exp(-abs(eta)))),
        information={h<-crossprod(x,x*(mu*(1-mu)));unlist(lapply(seq_len(p),function(i)h[i,seq_len(i)]))})
      error<-rep(if(kind=='gradient')1e-7 else 1e-9,length(value))
      if(kind=='objective'&&retry_objective&&approximation$tolerance>1e-11)error[]<-1
      list(value=value,error=error,function_error=setNames(rep(approximation$tolerance,3),c('mean','softplus','information')),
        function_rounding=c(mean=1e-15,softplus=1e-15,information=1e-15),traffic=traffic,profiles=list())
    },.package='dsVertClient')
  fit<-dsVertClient:::.vert_binomial(formula,'D',NULL,NULL,NULL,list(),conns)
  reference<-glm.fit(x,y,family=binomial(),control=glm.control(epsilon=1e-14))$coefficients
  expect_lt(max(abs(coef(fit)-reference)),1e-8)
  expect_lte(sum(passes=='gradient'),if(owners==2L)10L else 12L)
  expect_lte(sum(passes=='information'),2L)
  expect_equal(sum(passes=='objective'),if(retry_objective)2L else 1L)
  if(owners==3L) {
    coarse<-passes=='gradient'&precision<48L
    expect_true(any(coarse))
    expect_true(all(is.finite(targets[coarse])&targets[coarse]>0))
    expect_true(all(precision[passes=='gradient'&budget<=1e-11]>=48L))
    expect_equal(precision[which(passes=='objective')[1L]],32L)
    if(retry_objective) {
      expect_equal(tail(precision,1L),48L)
      expect_lte(tail(budget,1L),1e-11)
    }
  }
  }
  }
})

test_that("logistic proposals preserve precise, affine and weighted certificates", {
  original_certificate<-.vert_glm_certificate
  for(scenario in c("precise","affine","weighted","covariance")) {
  covariance_refusals<-0L
  precise<-scenario=="precise";weighted<-scenario=="weighted"
  set.seed(9271);n<-300L;X<-cbind(1,x=rnorm(n),z=rnorm(n))
  y<-rbinom(n,1,plogis(drop(X%*%c(.1,.3,-.2))))
  w<-if(weighted)runif(n,1,2) else rep(1,n);mass<-sum(w)
  all<-cbind(y=y,X[,-1]);center<-colSums(all*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(all,2,center)*sqrt(w)))
  if(!precise)attr(m,"raw.error")<-list(mass=1e-15,first=setNames(rep(1e-14,3),colnames(all)),
    second=matrix(1e-14,3,3,dimnames=list(colnames(all),colnames(all))))
  if(weighted) {
    attr(m,"ipw.design.radius")<-4;attr(m,"ipw.error")<-1e-15
    attr(m,"ipw.square")<-c(value=mass*3,error=1e-12)
  }
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  attr(m,'traffic')<-traffic;attr(m,'profiles')<-list();attr(m,'quantization')<-1e-16
  attr(m,'weight_min')<-1
  conns<-list(A='a',B='b',C='c');formula<-y~x+z
  base<-list(moments=m,recipe=list(terms=terms(formula)),model='test',
    plan=list(session='test',n=n,offsets=list()),
    columns=lapply(seq_len(3L),function(j)list(name=colnames(all)[j],site=names(conns)[j])))
  information<-objective<-list()
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)base,.vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(setNames(rep(list(list(radius=2,design_radius=4,predictor_error=0)),3),names(conns)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },
    .vert_glm_certificate=function(...) {
      args<-list(...);z<-do.call(original_certificate,args)
      if(scenario=="covariance"&&length(information)==1L&&args$information_link$error>2e-16) {
        expect_true(z$valid);expect_lte(z$coef,1e-8);expect_lte(z$se,1e-8)
        covariance_refusals<<-covariance_refusals+1L
        if(is.null(z$reported))z$covariance<-1.1e-8 else z$reported$covariance.error<-1.1e-8
      }
      z
    },
    .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
      eta<-drop(X%*%coefficients);mu<-plogis(eta)
      value<-switch(kind,gradient=drop(crossprod(X,w*mu)),objective=sum(w*(pmax(eta,0)+log1p(exp(-abs(eta))))),
        information={h<-crossprod(X,X*(w*mu*(1-mu)));unlist(lapply(1:3,function(i)h[i,seq_len(i)]))})
      error<-rep(1e-14,length(value));fe<-approximation$tolerance
      if(kind=='information') {
        information[[length(information)+1L]]<<-c(fraction=fraction,tolerance=fe,target=approximation$quantization_target)
        if(length(information)==1L&&scenario!="covariance")fe<-.001
      }
      if(kind=='objective') {
        objective[[length(objective)+1L]]<<-c(fraction=fraction,tolerance=fe)
        if(length(objective)==1L)error[]<-1
      }
      list(value=value,error=error,function_error=setNames(rep(fe,3),c('mean','information','softplus')),
        function_rounding=c(mean=1e-16,information=1e-16,softplus=1e-16),traffic=traffic,profiles=list())
    },.package='dsVertClient')
  goal<-if(precise)3e-12 else 1e-8;full<-if(precise)56 else 48
  options<-list(precise=precise);if(weighted)options$ipw<-list(radius=1e-13)
  fit<-.vert_binomial(formula,'D',NULL,NULL,NULL,list(certificate_goal=goal),conns,model_options=options)
  reference<-suppressWarnings(glm.fit(X,y,weights=w,family=binomial(),control=glm.control(epsilon=1e-15,maxit=100)))
  expect_lte(max(abs(coef(fit)-coef(reference))),fit$score.error)
  expect_lte(fit$score.error,goal);expect_lte(fit$se.error,1e-8)
  expect_gte(length(information),2L);expect_equal(information[[1L]]['fraction'],c(fraction=32))
  expect_gt(information[[1L]]['tolerance'],1e-14);expect_gt(information[[1L]]['target'],0)
  expect_equal(information[[2L]]['fraction'],c(fraction=full))
  expect_length(objective,2L);expect_equal(objective[[1L]]['fraction'],c(fraction=32))
  expect_equal(objective[[2L]]['fraction'],c(fraction=full))
  expect_lte(fit$deviance.error,1e-8*max(1,fit$deviance))
  expect_lte(fit$covariance.error,1e-8)
  if(scenario=="covariance")expect_gt(covariance_refusals,0L)
  }
})
