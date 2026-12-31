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
