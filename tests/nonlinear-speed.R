# Rscript tests/nonlinear-speed.R FAMILY N OUT P OWNERS [uncentred|private]
# Optional DSVERT_BENCH_CACHE replays exactly matching verified public totals
# between externally bounded invocations; sum every resources/segment record.
run_benchmark<-function() {
a<-commandArgs(TRUE);family<-a[1];n<-as.integer(a[2]);root<-a[3];p<-as.integer(a[4]);nsites<-as.integer(a[5])
variant<-if(length(a)>5L)a[6] else 'centred';stopifnot(nsites%in%2:3,p>=2L,n>p)
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root)
source('tests/step1-fixture.R');source('tests/catalogue-reference.R')
set.seed(20262100+n);X<-matrix(rnorm(n*p),n,p);rhs<-paste0('x',seq_len(p));colnames(X)<-rhs
location<-if(variant=='uncentred')rep(c(50,200,3,100,27),length.out=p) else rep(0,p)
units<-if(variant=='uncentred')rep(c(10,40,2,20,4),length.out=p) else rep(1,p)
d<-data.frame(id=seq_len(n),sweep(sweep(X,2,units,'*'),2,location,'+'))
eta<-.1+drop(X%*%rep(c(.25,-.2,.1,0,.1),length.out=p));d$t<-rbinom(n,1,plogis(eta))
d$y<-switch(family,nb=rnbinom(n,mu=exp(eta),size=2),ordinal=ordered(findInterval(eta+rlogis(n),c(-.7,.9))+1L),
 ipw=.2+.4*d$t+.2*X[,1]+rnorm(n),rbinom(n,1,plogis(eta)))
if(family%in%c('survival','cloglog')) {
 failure<-rexp(n,exp(-.6+eta));censor<-runif(n,.5,4)
 d$time<-pmax(.001,round(pmin(failure,censor),3));d$y<-as.numeric(failure<=censor)
}
subset<-NULL
if(variant=='private') {
 for(j in seq_len(p))d[[rhs[j]]][seq.int(j+3L,n,by=31L+j)]<-NA_real_
 d$y[seq.int(5L,n,by=37L)]<-NA;subset<-'x1 > -2 & x2 < 2'
}
keep<-complete.cases(d);if(!is.null(subset))keep<-keep&!is.na(d$x1)&!is.na(d$x2)&d$x1> -2&d$x2<2
cc<-d[keep,];form<-reformulate(rhs,'y')
owners<-setNames(lapply(seq_len(nsites),function(j)c('id',if(j==1L)c('y','t',if('time'%in%names(d))'time'),
 if(j<=p)rhs[seq.int(j,p,by=nsites)] else character())),LETTERS[seq_len(nsites)])
cache_root<-Sys.getenv('DSVERT_BENCH_CACHE');cached<-nzchar(cache_root)
services<-if(cached)file.path(cache_root,'services') else root
f<-step1_fixture(lapply(owners,function(cols)d[cols]),services)
completed<-FALSE;invocation_started<-proc.time()[3]
stage<-'matching';last_progress<-invocation_started
f$metrics$observe<-function(...) {
 now<-proc.time()[3]
 if(now-last_progress>=10) {
  writeLines(jsonlite::toJSON(list(stage=stage,seconds=unname(now-invocation_started),bytes=f$metrics$bytes,calls=f$metrics$calls),
   auto_unbox=TRUE),file.path(root,'progress.json'))
  last_progress<<-now
 }
}
tryCatch({
 alignment_started<-proc.time()[3];ticket<-file.path(cache_root,'alignment.rds')
 aligned<-if(cached&&file.exists(ticket))ds.vert.align(readRDS(ticket),datasources=f$conns) else ds.vert.align('D',id='id',datasources=f$conns)
 if(cached)saveRDS(aligned,ticket)
 write.csv(data.frame(seconds=proc.time()[3]-alignment_started,bytes=f$metrics$bytes,calls=f$metrics$calls),file.path(root,'alignment.csv'),row.names=FALSE)
 for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
 stage<-'fit'
 start<-proc.time()[3]
 if(cached) {
  cache_code<-readLines('tests/row3-cache.R')
  cache_code<-sub('testthat::local_mocked_bindings(','cache_bindings<-list(',cache_code,fixed=TRUE)
  cache_code<-sub("},.package='dsVertClient',.env=globalenv())",'})',cache_code,fixed=TRUE)
  cache_code<-cache_code[!grepl('stopifnot(identical(environment',cache_code,fixed=TRUE)]
  eval(parse(text=cache_code),envir=environment())
  cache_namespace<-asNamespace('dsVertClient')
  cache_originals<-mget(names(cache_bindings),envir=cache_namespace,inherits=FALSE)
  replace_cache_bindings<-function(bindings)for(name in names(bindings)) {
    unlockBinding(name,cache_namespace);assign(name,bindings[[name]],cache_namespace);lockBinding(name,cache_namespace)
  }
  replace_cache_bindings(cache_bindings)
  on.exit(replace_cache_bindings(cache_originals),add=TRUE)
  stopifnot(identical(environment(getFromNamespace('.vert_score_pass','dsVertClient')),environment()))
 }
 tight<-glm.control(epsilon=1e-15,maxit=200);errors<-bounds<-numeric();propensity<-NULL
 if(family=='binomial') {
  fit<-ds.vert.glm(form,'D',family='binomial',subset=subset,datasources=f$conns);ref<-glm(form,binomial,cc,control=tight)
 } else if(family=='nb') {
  fit<-ds.vert.nb(form,'D',subset=subset,datasources=f$conns);ref<-catalogue_nb_reference(form,cc)
  errors<-c(theta=abs(fit$theta-ref$theta),theta_se=abs(fit$SE.theta-ref$SE.theta));bounds<-c(theta=fit$theta.error,theta_se=fit$theta.se.error)
 } else if(family=='ordinal') {
  fit<-ds.vert.polr(form,'D',subset=subset,datasources=f$conns)
  scaled<-cc;scaled[rhs]<-sweep(sweep(as.matrix(cc[rhs]),2,location,'-'),2,units,'/')
  ref<-catalogue_polr_reference(form,scaled);k<-length(ref$zeta)
  J<-diag(c(1/units,rep(1,k)));J[p+seq_len(k),seq_len(p)]<-rep(location/units,each=k)
  rb<-drop(J%*%c(coef(ref),ref$zeta));V<-J%*%vcov(ref)%*%t(J)
  errors<-c(cutpoints=max(abs(fit$zeta-rb[-seq_len(p)])));bounds<-c(cutpoints=fit$score.error)
 } else if(family%in%c('survival','cloglog')) {
  link<-if(family=='cloglog')'cloglog' else 'logit'
  fit<-ds.vert.survglm(reformulate(rhs,'Surv(time,y)'),'D',breaks=1,link=link,subset=subset,datasources=f$conns)
  Surv<-survival::Surv;pp<-survival::survSplit(Surv(time,y)~.,data=cc,cut=1,episode='period');pp$period<-factor(pp$period)
  formula<-reformulate(c('period',rhs),'y')
  ref<-if(link=='cloglog')catalogue_cloglog_reference(formula,pp) else glm(formula,binomial,pp,control=tight)
  errors<-c(rows=abs(fit$nobs-nrow(pp)))
 } else if(family%in%c('ipw','ipw-binomial')) {
  outcome_predictors<-if(p==2L)tail(rhs,-1L) else head(rhs,-1L)
  outcome<-reformulate(c('t',outcome_predictors),'y');treatment<-reformulate(rhs,'t');fam<-if(family=='ipw')gaussian() else binomial()
  allfit<-ds.vert.ipw(outcome,treatment,'D',family=fam,subset=subset,datasources=f$conns)
  propensity<-allfit$propensity;fit<-allfit$outcome
  ps<-glm(treatment,binomial,cc,control=tight);mu<-fitted(ps);cc$iw<-ifelse(cc$t==1,1/mu,1/(1-mu))
  ref<-suppressWarnings(glm(outcome,fam,cc,weights=iw,control=tight))
  pV<-solve(crossprod(model.matrix(ps)*sqrt(mu*(1-mu))));pse<-sqrt(diag(pV))
  errors<-c(propensity=max(abs(coef(propensity)-coef(ps))),propensity_se=max(abs(propensity$se-pse)),
    propensity_covariance=max(abs(vcov(propensity)-pV)),
    propensity_deviance=abs(propensity$deviance-ps$deviance)/max(1,abs(ps$deviance)))
  bounds<-c(propensity=propensity$score.error,propensity_se=propensity$se.error,
    propensity_covariance=propensity$covariance.error,
    propensity_deviance=propensity$deviance.error/max(1,abs(ps$deviance)))
 } else stop('Unknown nonlinear family')
 if(family=='ordinal') {
  errors<-c(errors,coef=max(abs(coef(fit)-rb[seq_len(p)])),se=max(abs(fit$se-sqrt(diag(V)))),
   covariance=max(abs(vcov(fit)-V)),loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
  bounds<-c(bounds,coef=fit$score.error,se=fit$se.error,loglik=fit$deviance.error/2/max(1,abs(as.numeric(logLik(ref)))))
 } else {
  V<-vcov(ref)
  if(inherits(ref,'glm')&&ref$family$family=='binomial') {
   w<-ref$prior.weights*ref$family$mu.eta(ref$linear.predictors)^2/ref$family$variance(fitted(ref))
   V<-solve(crossprod(model.matrix(ref)*sqrt(w)))
  }
  errors<-c(errors,coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(V)))),covariance=max(abs(vcov(fit)-V)),
   deviance=abs(fit$deviance-ref$deviance)/max(1,abs(ref$deviance)))
  bounds<-c(bounds,coef=fit$score.error,se=fit$se.error,deviance=fit$deviance.error/max(1,abs(ref$deviance)))
  if(!is.null(fit$covariance.error))bounds<-c(bounds,covariance=fit$covariance.error)
 }
 names(bounds)<-sub('\\..*$','',names(bounds))
 count<-function(x,name)if(is.null(x[[name]]))NA_integer_ else x[[name]]
 result<-data.frame(family=family,owners=nsites,n=n,p=p,variant=variant,seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls,
  score_evaluations=count(fit,'score.evaluations'),information_passes=count(fit,'information.passes'),
  propensity_scores=count(propensity,'score.evaluations'),propensity_information=count(propensity,'information.passes'),
  t(errors),setNames(as.list(bounds),paste0('bound_',names(bounds))))
 print(result);write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
 saveRDS(list(fit=fit,reference=ref,propensity=propensity,errors=errors,bounds=bounds),file.path(root,'fit.rds'))
 stopifnot(all(errors<=1e-8),all(bounds<=1e-8),all(errors[names(bounds)]<=bounds));completed<-TRUE
},benchmark_checkpoint=function(e)message(conditionMessage(e)),finally={
 writeLines(jsonlite::toJSON(list(seconds=unname(proc.time()[3]-invocation_started),bytes=f$metrics$bytes,calls=f$metrics$calls,completed=completed),auto_unbox=TRUE,pretty=TRUE),file.path(root,'segment.json'))
 f$cleanup()
})

}
run_benchmark()
