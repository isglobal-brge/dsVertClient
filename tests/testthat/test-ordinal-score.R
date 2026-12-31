test_that("joint ordinal slopes, every cutpoint and inference agree with polr", {
  for(owners in 2:3) {
  source(test_path('..','catalogue-reference.R'),local=TRUE)
  set.seed(917);n<-1000L
  d<-data.frame(x=rnorm(n),z=rnorm(n),o=rnorm(n,sd=.1),w=runif(n,.7,1.3))
  d$z<-.6*d$x+.8*d$z
  d$y<-ordered(findInterval(.3*d$x-.25*d$z+d$o+rlogis(n),c(-2.2,.3,1.5))+1L)
  y<-as.integer(d$y);w<-d$w;x<-model.matrix(~x+z,d);k<-nlevels(d$y)-1L;p<-ncol(x)-1L
  all<-cbind(y=y,as.matrix(d[c('x','z')]));mass<-sum(w);center<-colSums(all*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(all,2,center)*sqrt(w)))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0);attr(m,'traffic')<-traffic;attr(m,'profiles')<-list()
  base<-list(moments=m,recipe=list(terms=terms(y~x+z+offset(o))),columns=lapply(colnames(all),function(name)list(name=name)),
    model='test',plan=list(session='test',n=n,levels=as.list(levels(d$y))))
  conns<-as.list(setNames(letters[seq_len(owners)],LETTERS[seq_len(owners)]));budgets<-numeric()
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)base,.vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(setNames(rep(list(list(radius=as.list(rep(4,k)),predictor_error=as.list(rep(0,k)),design_radius=8)),owners),names(conns)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },
    .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
      if(kind=='constants') {
        value<-c(vapply(seq_len(k+1),function(j)sum(w*(y==j)),numeric(1)),drop(crossprod(x,w*(y<=k))),rep(0,owners-1L),sum(w*(y<=k)*d$o))
        fe<-numeric()
      } else {
        if(kind=='gradient')budgets<<-c(budgets,approximation$tolerance)
        eta<-drop(x%*%coefficients)+d$o;cuts<-unlist(approximation$cutpoints)
        v<-sapply(cuts,function(a)a-eta);q<-plogis(v)
        active<-sapply(seq_len(k),function(j)as.numeric(y==j|y==j+1))
        value<-switch(kind,
          gradient=unlist(lapply(seq_len(k),function(j)drop(crossprod(x,w*active[,j]*q[,j])))),
          objective=colSums(w*active*(pmax(v,0)+log1p(exp(-abs(v))))),
          information={
            curvature<-w*active*q*(1-q);h<-crossprod(x[,-1],x[,-1]*rowSums(curvature))
            c(unlist(lapply(seq_len(p),function(i)h[i,seq_len(i)])),unlist(lapply(seq_len(k),function(j)drop(crossprod(x,curvature[,j])))))
          })
        fun<-switch(kind,gradient='mean',objective='softplus',information='information')
        fe<-setNames(rep(0,k),paste0(fun,seq_len(k)))
      }
      list(value=value,error=rep(0,length(value)),function_error=fe,traffic=traffic,profiles=list())
    },.package='dsVertClient')
  fit<-.vert_ordinal(y~x+z+offset(o),'D','w',NULL,NULL,list(),conns,'na.omit')
  ref<-withCallingHandlers(catalogue_polr_reference(y~x+z+offset(o),d,weights=w),warning=function(w) {
    if(grepl('non-integer #successes',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning')
  })
  expect_equal(coef(fit),coef(ref),tolerance=1e-8)
  expect_equal(fit$zeta,ref$zeta,tolerance=1e-8)
  expect_equal(fit$se,sqrt(diag(vcov(ref))),tolerance=1e-8)
  expect_equal(fit$deviance,ref$deviance,tolerance=1e-8)
  expect_equal(as.numeric(logLik(fit)),as.numeric(logLik(ref)),tolerance=1e-8)
  expect_equal(fit$df.residual,ref$df.residual,tolerance=1e-8)
  expect_equal(nobs(fit),nobs(ref),tolerance=1e-8)
  expect_lte(tail(budgets,1),1e-14)
  if(owners==3L)expect_gt(budgets[1],1e-14)
  }
})
