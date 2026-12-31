# Rscript tests/catalogue-row3-private.R FAMILY N OUT
# Full ordinary-start fits with subsets and missing observations at every owner.
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);root<-args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R');source('tests/catalogue-reference.R')
set.seed(20261800+n)
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),a=runif(n));eta<-.1+.25*d$x1-.2*d$x2
d$t<-rbinom(n,1,plogis(eta));d$y<-switch(family,nb=rnbinom(n,mu=exp(eta),size=2),
  ordinal=ordered(findInterval(eta+rlogis(n),c(-.7,.9))+1L),ipw=.2+.4*d$t+.2*d$x1+rnorm(n),rbinom(n,1,plogis(eta)))
if(family%in%c('survival','cloglog')) {
  failure<-rexp(n,exp(-.6+.2*d$x1-.2*d$x2));censor<-runif(n,.5,4)
  d$time<-pmax(.001,round(pmin(failure,censor),3));d$y<-as.numeric(failure<=censor)
}
d$y[seq.int(5L,n,by=31L)]<-NA;d$x1[seq.int(7L,n,by=29L)]<-NA;d$x2[seq.int(11L,n,by=23L)]<-NA
subset<-'a > .04 & x1 > -2 & x2 < 2'
keep<-complete.cases(d)&d$a>.04&d$x1> -2&d$x2<2;cc<-d[keep,]
owners<-list(A=c('id','y','t','a',if('time'%in%names(d))'time'),B=c('id','x1'),C=c('id','x2'))
f<-step1_fixture(lapply(owners,function(cols)d[sample.int(n),cols,drop=FALSE]),root)
alignment_start<-proc.time()[3]
invisible(ds.vert.align('D',id='id',datasources=f$conns))
writeLines(jsonlite::toJSON(list(seconds=unname(proc.time()[3]-alignment_start),bytes=f$metrics$bytes,
  calls=f$metrics$calls),auto_unbox=TRUE,pretty=TRUE),file.path(root,'alignment.json'))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3];checkpoint<- -Inf
f$metrics$observe<-function(...) {
  now<-proc.time()[3]
  if(now-checkpoint>=10) {
    checkpoint<<-now
    write.csv(data.frame(seconds=now-start,bytes=f$metrics$bytes,calls=f$metrics$calls),file.path(root,'progress.csv'),row.names=FALSE)
  }
}
original<-getFromNamespace('.vert_score_pass','dsVertClient');passes<-list()
testthat::local_mocked_bindings(.vert_score_pass=function(...) {
  a<-list(...);t0<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls;z<-original(...)
  passes[[length(passes)+1L]]<<-data.frame(kind=if(is.null(a$kind))a[[3]] else a$kind,seconds=proc.time()[3]-t0,
    bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls)
  write.csv(do.call(rbind,passes),file.path(root,'passes.csv'),row.names=FALSE);z
},.package='dsVertClient',.env=globalenv())
tight<-glm.control(epsilon=1e-15,maxit=200);errors<-bounds<-numeric()
propensity_fit<-propensity_reference<-NULL
if(family=='binomial') {
  fit<-ds.vert.glm(y~x1+x2,'D',family='binomial',subset=subset,datasources=f$conns)
  ref<-glm(y~x1+x2,binomial,cc,control=tight)
} else if(family=='nb') {
  fit<-ds.vert.glm.nb(y~x1+x2,'D',subset=subset,datasources=f$conns);ref<-catalogue_nb_reference(y~x1+x2,cc)
  errors<-c(theta=abs(fit$theta-ref$theta),theta_se=abs(fit$SE.theta-ref$SE.theta));bounds<-c(theta=fit$theta.error,theta_se=fit$theta.se.error)
} else if(family=='ordinal') {
  fit<-ds.vert.polr(y~x1+x2,'D',subset=subset,datasources=f$conns);ref<-catalogue_polr_reference(y~x1+x2,cc)
  errors<-c(cutpoints=max(abs(fit$zeta-ref$zeta)));bounds<-c(cutpoints=fit$score.error)
} else if(family%in%c('survival','cloglog')) {
  link<-if(family=='cloglog')'cloglog' else 'logit'
  fit<-ds.vert.survglm(Surv(time,y)~x1+x2,'D',breaks=1,link=link,subset=subset,datasources=f$conns)
  Surv<-survival::Surv;pp<-survival::survSplit(Surv(time,y)~.,data=cc,cut=1,episode='period');pp$period<-factor(pp$period)
  ref<-if(link=='cloglog')catalogue_cloglog_reference(y~period+x1+x2,pp) else glm(y~period+x1+x2,binomial(link),pp,control=tight)
  errors<-c(person_periods=abs(fit$nobs-nrow(pp)))
} else if(family%in%c('ipw','ipw-binomial')) {
  outcome_family<-if(family=='ipw-binomial')binomial() else gaussian()
  fit<-ds.vert.ipw(y~t+x1,t~x1+x2,'D',family=outcome_family,subset=subset,datasources=f$conns)
  ps<-glm(t~x1+x2,binomial,cc,control=tight);mu<-fitted(ps);cc$w<-ifelse(cc$t==1,1/mu,1/(1-mu))
  ref<-suppressWarnings(glm(y~t+x1,outcome_family,cc,weights=w,control=tight))
  propensity_fit<-fit$propensity;propensity_reference<-ps
  ps_se<-sqrt(diag(solve(crossprod(model.matrix(ps)*sqrt(mu*(1-mu))))))
  errors<-c(propensity=max(abs(coef(propensity_fit)-coef(ps))),propensity_se=max(abs(propensity_fit$se-ps_se)),
    propensity_deviance=abs(propensity_fit$deviance-ps$deviance)/max(1,abs(ps$deviance)))
  bounds<-c(propensity=propensity_fit$score.error,propensity_se=propensity_fit$se.error,
    propensity_deviance=propensity_fit$deviance.error/max(1,abs(ps$deviance)))
  fit<-fit$outcome
  if(family=='ipw') {
    errors<-c(errors,aic=abs(fit$aic-ref$aic)/max(1,abs(ref$aic)))
    bounds<-c(bounds,aic=fit$aic.error/max(1,abs(ref$aic)))
  } else stopifnot(is.na(fit$aic))
} else if(family=='lasso') {
  fit<-ds.vert.lasso(y~x1+x2,'D',family='binomial',lambda=.02,subset=subset,datasources=f$conns)
  ref<-glmnet::glmnet(as.matrix(cc[c('x1','x2')]),cc$y,family='binomial',lambda=.02,
    control=list(thresh=1e-20,maxit=1000000))
  reference_deviance<-ref$nulldev*(1-ref$dev.ratio)
  errors<-c(coef=max(abs(fit$coefficients-as.matrix(coef(ref)))),
    deviance=max(abs(fit$deviance-reference_deviance)/pmax(1,abs(reference_deviance))),
    deviance_ratio=max(abs(fit$dev.ratio-ref$dev.ratio)),rows=abs(fit$nobs-nrow(cc)))
  bounds<-c(coef=max(fit$coefficient.error),deviance=max(fit$deviance.error/pmax(1,abs(reference_deviance))))
} else stop('Unknown family')
if(family!='lasso') {
  se<-if(inherits(ref,'glm')&&ref$family$family=='binomial') {
    eta<-ref$linear.predictors;mu<-fitted(ref);w<-ref$prior.weights*ref$family$mu.eta(eta)^2/ref$family$variance(mu)
    sqrt(diag(solve(crossprod(model.matrix(ref)*sqrt(w)))))
  } else sqrt(diag(vcov(ref)))
  errors<-c(errors,coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-se)),deviance=abs(fit$deviance-ref$deviance)/max(1,abs(ref$deviance)))
  bounds<-c(bounds,coef=fit$score.error,se=fit$se.error,deviance=fit$deviance.error/max(1,abs(ref$deviance)))
  if(!family%in%c('survival','cloglog'))errors<-c(errors,rows=abs(fit$nobs-nrow(cc)))
}
bounds<-setNames(as.numeric(bounds),vapply(strsplit(names(bounds),'.',fixed=TRUE),`[[`,character(1),1L))
result<-data.frame(family=family,n=n,admitted=nrow(cc),p=2,seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls,
  t(errors),setNames(as.list(bounds),paste0('bound_',names(bounds))))
print(result);write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
saveRDS(list(fit=fit,reference=ref,propensity=propensity_fit,propensity_reference=propensity_reference,
  errors=errors,bounds=bounds),file.path(root,'fit.rds'))
stopifnot(all(errors<=1e-8),all(bounds<=1e-8),all(errors[names(bounds)]<=bounds));f$cleanup();cat('PASS: private three-owner',family,'fit against R\n')
