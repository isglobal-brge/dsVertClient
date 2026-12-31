# Three-owner comparisons with plain R. Rscript tests/catalogue-three.R FAMILY N OUTPUT_DIRECTORY
# FAMILY: gaussian, poisson, inference, lmer, gee, poisson-lasso, tables (more as they are added).
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);root<-args[3]
P<-if(length(args)>3L)as.integer(args[4]) else 5L
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261300+n)
p<-max(5L,P);x<-matrix(rnorm(n*p),n,p)%*%chol(.5^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$g<-factor(sample(rep(1:8,length.out=n)));d$o<-rnorm(n,sd=.1);d$w<-sample(1:2,n,replace=TRUE)
x[,-seq_len(P)]<-0;eta<-.2+drop(x%*%c(.5,-.4,.3,0,.2,rep(0,p-5L)))
d$y<-eta+rnorm(8,sd=.6)[d$g]+rnorm(n);d$count<-rpois(n,exp(eta-.3+d$o));d$bin<-rbinom(n,1,plogis(eta-.2))
owners<-list(A=c('id','y','count','bin',paste0('x',seq.int(1L,P,by=3L)),'g'),
  B=c('id',if(P>=2L)paste0('x',seq.int(2L,P,by=3L)),'o','w'),
  C=c('id',if(P>=3L)paste0('x',seq.int(3L,P,by=3L))))
f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),root)
alignment_start<-proc.time()[3]
invisible(ds.vert.align('D',id='id',datasources=f$conns))
writeLines(jsonlite::toJSON(list(seconds=unname(proc.time()[3]-alignment_start),bytes=f$metrics$bytes,
  calls=f$metrics$calls),auto_unbox=TRUE,pretty=TRUE),file.path(root,'alignment.json'))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
tight<-glm.control(epsilon=1e-15,maxit=200);rhs<-paste0('x',seq_len(P));errors<-bounds<-c();start<-proc.time()[3]
checkpoint<- -Inf
f$metrics$observe<-function(...) {
  now<-proc.time()[3]
  if(now-checkpoint>=10) {
    checkpoint<<-now
    write.csv(data.frame(seconds=now-start,bytes=f$metrics$bytes,calls=f$metrics$calls),
      file.path(root,'progress.csv'),row.names=FALSE)
  }
}
if(family=='binomial') {
  original_pass<-getFromNamespace('.vert_score_pass','dsVertClient');passes<-list()
  testthat::local_mocked_bindings(.vert_score_pass=function(...) {
    args<-list(...);t0<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls
    saveRDS(list(coefficients=if(is.null(args$coefficients))args[[2]] else args$coefficients,
      kind=if(is.null(args$kind))args[[3]] else args$kind),file.path(root,'last-parameters.rds'))
    z<-original_pass(...);pr<-z$profiles[[length(z$profiles)]]
    passes[[length(passes)+1L]]<<-data.frame(kind=if(is.null(args$kind))args[[3]] else args$kind,
      seconds=proc.time()[3]-t0,bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls,
      preparation_seconds=if(is.null(z$preparation_seconds))NA_real_ else z$preparation_seconds,
      ring=pr$n,lanes=length(pr$t),fraction=pr$fraction)
    write.csv(do.call(rbind,passes),file.path(root,'passes.csv'),row.names=FALSE);z
  },.package='dsVertClient',.env=globalenv())
}
exact_covariance<-function(g){x<-model.matrix(g);mu<-fitted(g);v<-switch(g$family$family,binomial=mu*(1-mu),poisson=mu,gaussian=NULL)
  if(is.null(v))return(vcov(g));solve(crossprod(x*sqrt(g$prior.weights*v)))}
exact_se<-function(g)sqrt(diag(exact_covariance(g)))
compare_glm<-function(fit,ref,tag) {
  errors[paste0(tag,'_coef')]<<-max(abs(coef(fit)-coef(ref)))
  errors[paste0(tag,'_se')]<<-max(abs(fit$se-exact_se(ref)))
  errors[paste0(tag,'_covariance')]<<-max(abs(vcov(fit)-exact_covariance(ref)))
  errors[paste0(tag,'_deviance')]<<-abs(fit$deviance-deviance(ref))/max(1,deviance(ref))
}
if(family%in%c('gaussian','poisson','binomial')) {
  response<-switch(family,gaussian='y',poisson='count',binomial='bin')
  form<-reformulate(c(rhs,if(family=='poisson')'offset(o)'),response)
  ref<-glm(form,family,d,weights=if(family!='binomial')w else NULL,control=tight)
  # DSVERT_START_NEAR=1 starts a logistic fit 1e-6 from R's coefficients; the
  # returned fit and its certificate do not depend on the path.
  fit<-if(family=='binomial'&&nzchar(Sys.getenv('DSVERT_START_NEAR')))
    dsVertClient:::.vert_binomial(form,'D',NULL,NULL,NULL,list(),f$conns,'na.omit',model_options=list(start=coef(ref)+1e-6)) else
    ds.vert.glm(form,'D',family=family,weights=if(family!='binomial')'w',datasources=f$conns)
  compare_glm(fit,ref,family)
  if(family=='binomial') {
    stopifnot(fit$score.error<=1e-8,fit$se.error<=1e-8,fit$deviance.error<=1e-8*max(1,abs(fit$deviance)))
    stopifnot(errors['binomial_coef']<=fit$score.error,errors['binomial_se']<=fit$se.error,
      abs(fit$deviance-deviance(ref))<=fit$deviance.error)
    if(!is.null(fit$covariance.error))stopifnot(errors['binomial_covariance']<=fit$covariance.error,fit$covariance.error<=1e-8)
    bounds[c('binomial_bound_coef','binomial_bound_se','binomial_bound_deviance')]<-
      c(fit$score.error,fit$se.error,fit$deviance.error/max(1,deviance(ref)))
    if(!is.null(fit$covariance.error))bounds['binomial_bound_covariance']<-fit$covariance.error
    if(n==200L&&P==5L&&!nzchar(Sys.getenv('DSVERT_START_NEAR')))stopifnot(fit$information.passes==1L)
    saveRDS(fit,file.path(root,'fit.rds'))
    saveRDS(ref,file.path(root,'reference.rds'))
    print(c(coefficient_bound=fit$score.error,se_bound=fit$se.error,deviance_bound=fit$deviance.error,
      score_evaluations=fit$score.evaluations,information_passes=fit$information.passes))
  }
}
if(family=='inference') {
  for(fam in c('gaussian','poisson')) {
    response<-if(fam=='gaussian')'y' else 'count'
    small<-reformulate(c('x1','x2'),response);large<-reformulate(rhs,response)
    f1<-ds.vert.glm(small,'D',family=fam,datasources=f$conns);f2<-ds.vert.glm(large,'D',family=fam,datasources=f$conns)
    r1<-glm(small,fam,d,control=tight);r2<-glm(large,fam,d,control=tight)
    a<-anova(f1,f2);ra<-anova(r1,r2)
    errors[paste0(fam,'_anova')]<-max(abs(unlist(a[2,-1])-unlist(ra[2,-1]))/pmax(1,abs(unlist(ra[2,-1]))))
    errors[paste0(fam,'_confint')]<-max(abs(ds.vert.confint(f2)-confint.default(r2)))
    w<-ds.vert.wald(f2,c('x3','x5'));b<-coef(r2)[c('x3','x5')];v<-vcov(r2)[c('x3','x5'),c('x3','x5')]
    errors[paste0(fam,'_wald')]<-abs(w$statistic-drop(t(b)%*%solve(v,b)))/max(1,w$statistic)
  }
}
if(family=='gee') {
  r<-d[order(d$g),]
  for(corstr in c('independence','exchangeable')) {
    fit<-ds.vert.geeglm(y~x1+x2+x3+x4+x5,data='D',id='g',corstr=corstr,datasources=f$conns)
    ref<-geepack::geeglm(y~x1+x2+x3+x4+x5,id=g,data=r,corstr=corstr,control=geepack::geese.control(epsilon=1e-15,maxit=1000))
    errors[paste0(corstr,'_coef')]<-max(abs(coef(fit)-coef(ref)))
    errors[paste0(corstr,'_se')]<-max(abs(fit$se-sqrt(diag(vcov(ref)))))
    if(corstr=='exchangeable')errors['alpha']<-abs(fit$geese$alpha-ref$geese$alpha)
    bounds[paste0(corstr,c('_bound_coef','_bound_se'))]<-c(fit$coef.error,fit$se.error)
  }
}
if(family=='poisson-lasso') {
  # One lambda, no weights or offset (the Poisson GLM check covers those): three-owner
  # chain passes take about 35 s each, so a default path exceeds the 15-minute test cap.
  form<-reformulate(rhs,'count')
  fit<-ds.vert.lasso(form,'D',lambda=.05,family='poisson',datasources=f$conns)
  ref<-glmnet::glmnet(x,d$count,family='poisson',lambda=.05,control=list(thresh=1e-20,maxit=1e7))
  errors['coef']<-max(abs(fit$coefficients-as.matrix(coef(ref))));errors['dev_ratio']<-max(abs(fit$dev.ratio-ref$dev.ratio))
}
if(family=='tables') {
  d$smoke<-factor(ifelse(d$x1>0,'yes','no'));d$case<-factor(ifelse(d$y>median(d$y),'case','control'))
  d$site<-factor(d$g%in%1:4,labels=c('north','south'))
  owners2<-list(A=c('id','smoke','site'),B=c('id','case'),C=c('id','x3'))
  f$cleanup();f<-step1_fixture(lapply(owners2,function(v)d[sample.int(n),v]),root)
  invisible(ds.vert.align('D',id='id',datasources=f$conns))
  t1<-ds.vert.table('smoke','site',data='D',datasources=f$conns)
  errors['one_owner_table']<-max(abs(unclass(t1)-unclass(table(d$smoke,d$site))))
  refused<-tryCatch({ds.vert.table('smoke','case',data='D',datasources=f$conns);FALSE},
    error=function(e)grepl('keeps small cells hidden',conditionMessage(e)))
  errors['cross_owner_refused']<-as.numeric(!refused)
}
if(family=='lmer') {
  form<-y~x1+x2+x3+x4+x5+(1|g)
  source('tests/step2d-reference.R')
  for(reml in c(TRUE,FALSE)) {
    fit<-ds.vert.lmer(form,'D',REML=reml,datasources=f$conns);ref<-reference_intercept(form,d,REML=reml)
    tag<-if(reml)'reml' else 'ml'
    errors[paste0(tag,'_coef')]<-max(abs(coef(fit)-lme4::fixef(ref)))
    errors[paste0(tag,'_se')]<-max(abs(fit$se-sqrt(diag(as.matrix(vcov(ref))))))
    errors[paste0(tag,'_loglik')]<-abs(as.numeric(logLik(fit))-as.numeric(logLik(ref)))/max(1,abs(as.numeric(logLik(ref))))
    bounds[paste0(tag,c('_bound_coef','_bound_se'))]<-c(fit$coef.error,fit$se.error)
  }
}
elapsed<-proc.time()[3]-start
result<-data.frame(family=paste('three',family),n=n,p=p,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors))
if(length(bounds))result<-cbind(result,as.data.frame(t(bounds)))
if(family=='binomial') {
  result$owners<-3L;result$variant<-'centred'
  result$score_evaluations<-fit$score.evaluations;result$information_passes<-fit$information.passes
}
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(length(errors)>0,all(errors<=1e-8));f$cleanup();cat('PASS: three-owner',family,'against R\n')
