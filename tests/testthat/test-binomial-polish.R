test_that('Newton transport encloses scores, information, roots and covariance', {
  set.seed(947)
  for(p in c(2L,5L))for(location in c(0,20))for(private in c(FALSE,TRUE))for(weighted in c(FALSE,TRUE)) {
    n<-180L;X<-cbind(1,matrix(rnorm(n*p),n,p));colnames(X)<-c('(Intercept)',paste0('x',seq_len(p)))
    y<-rbinom(n,1,plogis(drop(X%*%c(.1,rep(.2,p)))))
    keep<-if(private)seq_len(n)%%7!=0&seq_len(n)%%11!=0&seq_len(n)%%13!=0 else rep(TRUE,n)
    w<-if(weighted)runif(n,.6,2) else rep(1,n);w<-w*keep
    uncertainty<-if(weighted)1e-12 else 0;exact_w<-w*(1+.9*uncertainty*sin(seq_len(n)))
    fit<-suppressWarnings(glm.fit(X,y,weights=w,family=binomial(),control=glm.control(epsilon=1e-15,maxit=200)))
    reference<-suppressWarnings(glm.fit(X,y,weights=exact_w,family=binomial(),control=glm.control(epsilon=1e-15,maxit=200)))
    beta<-fit$coefficients+2e-10*sin(seq_len(p+1L));mu<-plogis(drop(X%*%beta))
    eg<-2e-13;eh<-1e-9;qg<-rep(2e-12,p+1L);qh<-matrix(3e-10,p+1L,p+1L)
    h<-crossprod(X,X*(w*(mu*(1-mu)+.8*eh*sin(seq_len(n)))))+
      .5*qh*cos(outer(seq_len(p+1L),seq_len(p+1L),'+'))
    gradient<-drop(crossprod(X,w*(mu-y+.8*eg*cos(seq_len(n)))))+.5*qg*sin(seq_len(p+1L))
    A<-solve(h);G<-crossprod(X,X*w);D<-cbind(y=y,X[,-1,drop=FALSE]);mass<-sum(w)
    center<-colSums(D*w)/mass;m<-.vert_moments(sum(keep),mass,center,crossprod(D,D*w)-mass*outer(center,center))
    attr(m,'raw.error')<-list(mass=1e-11,first=setNames(rep(1e-11,p+1L),colnames(D)),
      second=matrix(1e-11,p+1L,p+1L,dimnames=list(colnames(D),colnames(D))))
    attr(m,'weight_min')<-min(w[w>0]);attr(m,'coordinates')<-list(
      center=setNames(c(0,rep(location,p)),colnames(D)),scale=setNames(rep(1,p+1L),colnames(D)))
    triangle<-function(z)unlist(lapply(seq_len(nrow(z)),function(i)z[i,seq_len(i)]),use.names=FALSE)
    args<-list(m=m,h=h,inverse=A,beta=beta,gradient=gradient,
      score_error=qg+eg*sqrt(mass*diag(G)),score_link=list(error=eg,quantization=qg),
      information_link=list(error=eh,quantization=triangle(qh)),predictors=colnames(X)[-1],intercept=TRUE,
      row_bound=max(sqrt(rowSums(X^2))))
    z<-do.call(.vert_binomial_polish,args);expect_false(is.null(z))
    # This witness is independent of the row-norm enclosure.
    args$eta_bound<-max(abs(X%*%z$step))*(1+128*.Machine$double.eps)
    tighter<-do.call(.vert_binomial_polish,args);expect_lte(tighter$radius,z$radius)
    for(result in list(z,tighter)) {
      new_mu<-plogis(drop(X%*%result$coefficients));true_g<-drop(crossprod(X,w*(new_mu-y)))
      true_h<-crossprod(X,X*(w*new_mu*(1-new_mu)))
      raw<-.vert_raw_gram(m,colnames(X)[-1],TRUE);upper<-diag(raw$value)+diag(raw$error)
      entry<-qh+result$information_link$error*sqrt(outer(upper,upper))
      expect_true(all(abs(true_g-result$gradient)<=result$error))
      expect_true(all(abs(true_h-h)<=entry))
      cert<-.vert_glm_certificate(m,h,A,result$gradient,result$error,triangle(entry),'y',colnames(X)[-1],TRUE,
        args$row_bound,information_norm=(p+1L)*max(qh)+max(rowSums(abs(raw$value)+raw$error))*result$information_link$error,
        weight_error=uncertainty,residual_mass=sum(w*abs(y-new_mu)*sqrt(rowSums(X^2))),
        coefficients=result$coefficients,score_link=result$score_link,information_link=result$information_link)
      target_mu<-plogis(drop(X%*%reference$coefficients))
      V<-solve(crossprod(X,X*(exact_w*target_mu*(1-target_mu))));T<-.vert_coordinate_matrix(m,names(beta))
      expect_true(all(is.finite(c(cert$coef,cert$se,cert$covariance))))
      expect_lte(sqrt(sum((reference$coefficients-result$coefficients)^2)),cert$coef)
      expect_lte(max(abs(sqrt(diag(V))-sqrt(diag(A)))),cert$se)
      expect_lte(norm(V-A,'2'),cert$covariance)
      expect_lte(max(abs(T%*%(reference$coefficients-result$coefficients))),cert$reported$coef)
      expect_lte(max(abs(sqrt(diag(T%*%V%*%t(T)))-sqrt(diag(T%*%A%*%t(T))))),cert$reported$se)
      expect_lte(max(abs(T%*%(V-A)%*%t(T))),cert$reported$covariance.error)
    }
    if(p==2L&&location==0&&!private&&!weighted) {
      bad<-args;attr(bad$m,'raw.error')<-NULL;expect_null(do.call(.vert_binomial_polish,bad))
      bad<-args;bad$eta_bound<- -1;expect_null(do.call(.vert_binomial_polish,bad))
      bad<-args;bad$score_link$quantization[1]<- -1;expect_null(do.call(.vert_binomial_polish,bad))
      bad<-args;bad$eta_bound<-NULL;bad$gradient[]<-1e5;expect_null(do.call(.vert_binomial_polish,bad))
    }
  }
})

test_that('only a fully certified correction replaces the optimizer point', {
  set.seed(1037);n<-300L;X<-cbind(1,matrix(rnorm(n*5L),n,5L));colnames(X)<-c('(Intercept)',paste0('x',1:5))
  y<-rbinom(n,1,plogis(drop(X%*%c(.1,.4,-.3,.2,.1,.3))))
  D<-cbind(y=y,X[,-1]);center<-colMeans(D);m<-.vert_moments(n,n,center,crossprod(sweep(D,2,center)))
  attr(m,'raw.error')<-list(mass=1e-13,first=setNames(rep(1e-13,6),colnames(D)),
    second=matrix(1e-13,6,6,dimnames=list(colnames(D),colnames(D))))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  attr(m,'traffic')<-traffic;attr(m,'profiles')<-list();attr(m,'quantization')<-1e-16;attr(m,'weight_min')<-1
  formula<-y~x1+x2+x3+x4+x5;conns<-list(A='a',B='b',C='c');owners<-c('A','A','B','C','A','B')
  base<-list(moments=m,recipe=list(terms=terms(formula)),model='test',plan=list(session='test',n=n,family='binomial'),
    columns=lapply(seq_len(6L),function(j)list(name=colnames(D)[j],site=owners[j])))
  original_polish<-.vert_binomial_polish;original_bfgs<-.vert_bfgs
  for(reject in c(FALSE,TRUE)) {
    starts<-corrections<-list();gradients<-0L
    testthat::local_mocked_bindings(
      .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)base,.vert_request=function(...)list(),
      .vert_model_call=function(conns,data,model,action,request=list(),...) {
        if(action=='series')return(list(A=list(series=list())))
        if(action=='bands')return(setNames(lapply(names(conns),function(site) {
          local<-X[,owners==site,drop=FALSE]
          list(radius=max(abs(local%*%unlist(request$coefficients)[owners==site])),
            design_radius=max(sqrt(rowSums(local^2))),predictor_error=0)
        }),names(conns)))
        list()
      },
      .vert_bfgs=function(evaluate,start,...) {starts[[length(starts)+1L]]<<-start;original_bfgs(evaluate,start,...)},
      .vert_binomial_polish=function(...) {
        z<-original_polish(...);corrections[[length(corrections)+1L]]<<-list(point=list(...)[[4L]],result=z)
        if(reject&&!is.null(z))z$information_link$error<-1
        z
      },
      .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
        eta<-drop(X%*%coefficients);mu<-plogis(eta)
        if(kind=='gradient')gradients<<-gradients+1L
        value<-switch(kind,gradient=drop(crossprod(X,mu)),objective=sum(pmax(eta,0)+log1p(exp(-abs(eta)))),
          information={h<-crossprod(X,X*(mu*(1-mu)));unlist(lapply(1:6,function(i)h[i,seq_len(i)]))})
        list(value=value,error=rep(1e-13,length(value)),
          function_error=setNames(rep(.1*approximation$tolerance,3),c('mean','information','softplus')),
          function_rounding=c(mean=1e-16,information=1e-16,softplus=1e-16),traffic=traffic,profiles=list())
      },.package='dsVertClient')
    run<-function().vert_binomial(formula,'D',NULL,NULL,NULL,list(certificate_goal=3e-12),conns,
      model_options=list(precise=TRUE,fraction=52L,tolerance=1e-13))
    if(!reject)expect_message(fit<-run(),'Certifying the Newton correction',fixed=TRUE) else fit<-suppressMessages(run())
    reference<-glm.fit(X,y,family=binomial(),control=glm.control(epsilon=1e-15,maxit=200))
    expect_lte(max(abs(coef(fit)-coef(reference))),fit$score.error)
    expect_lte(fit$score.error,3e-12);expect_lte(fit$se.error,1e-8);expect_lte(fit$covariance.error,1e-8)
    expect_gt(length(corrections),0L)
    if(reject) {
      expect_gte(length(starts),2L)
      expect_identical(starts[[2L]],corrections[[1L]]$point)
      expect_false(isTRUE(all.equal(starts[[2L]],corrections[[1L]]$result$coefficients,tolerance=0)))
    }
  }
})
