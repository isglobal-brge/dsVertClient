# Installed-package two-owner discrete-time survival comparison with plain R
# (glm on survival::survSplit rows). Run from the client repository:
# Rscript tests/catalogue-survival.R 1000 5 OUTPUT_DIRECTORY [correlated|admission] [breaks, e.g. 1,2.5] [logit|cloglog]
args<-commandArgs(TRUE);n<-as.integer(args[1]);p<-as.integer(args[2]);root<-args[3]
variant<-if(length(args)>3L)args[4] else 'correlated'
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261232+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.5^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$o<-rnorm(n,sd=.1);d$w<-sample(1:2,n,replace=TRUE)
rate<-exp(-.6+drop(x%*%rep(c(.3,-.25,.2),length.out=p))/sqrt(p/5)+d$o)
failure<-rexp(n,rate);censor<-runif(n,.5,6)
d$time<-round(pmin(failure,censor),3);d$event<-as.numeric(failure<=censor)
d$time[d$time<=0]<-.001
breaks<-if(length(args)>4L)as.numeric(strsplit(args[5],',',fixed=TRUE)[[1]]) else c(.5,1,2,3)
link<-if(length(args)>5L)args[6] else 'logit'
subset<-NULL;terms<-c(paste0('x',seq_len(p)),'offset(o)')
if(variant=='admission') {
  d$g<-factor(ifelse(d$x3>quantile(d$x3,.92),'rare','common'))
  terms<-c(paste0('x',setdiff(seq_len(p),3L)),'g','offset(o)')
  d$x1[seq.int(13L,n,by=37L)]<-NA_real_;d$x2[seq.int(17L,n,by=41L)]<-NA_real_
  subset<-'x2 > -2'
}
formula<-reformulate(terms,response=quote(Surv(time,event)))
left<-seq.int(1L,p,by=2L);right<-setdiff(seq_len(p),left)
a<-c('id','time','event',paste0('x',left),if(variant=='admission')'g');b<-c('id','w','o',paste0('x',right))
f<-step1_fixture(list(A=d[a],B=d[sample.int(n),b]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3]
fit<-ds.vert.survglm(formula,'D',breaks=breaks,weights='w',subset=subset,datasources=f$conns,link=link)
elapsed<-proc.time()[3]-start
keep<-stats::complete.cases(d[all.vars(formula)])&if(is.null(subset))TRUE else with(d,eval(parse(text=subset)))
cc<-d[which(keep),]
Surv<-survival::Surv
pp<-survival::survSplit(Surv(time,event)~.,data=cc,cut=breaks,episode='period');pp$period<-factor(pp$period)
ref<-glm(reformulate(c('period',terms),response='event'),family=binomial(link),data=pp,weights=w,
  control=glm.control(epsilon=1e-15,maxit=200))
# Fisher scoring converges only linearly for a non-canonical link: glm's deviance
# stop leaves cloglog scores near 1e-6. Continue its iterations to the solution.
if(link=='cloglog')ref<-suppressWarnings(glm(reformulate(c('period',terms),response='event'),family=binomial(link),data=pp,
  weights=w,start=coef(ref),control=glm.control(epsilon=1e-300,maxit=2000)))
# glm stores the covariance of its last IRLS iterate; use the (Fisher) information at its coefficients.
mu<-fitted(ref);eta<-ref$linear.predictors
fisher<-if(link=='cloglog')exp(2*eta)/expm1(exp(eta)) else mu*(1-mu)
exact<-sqrt(diag(solve(crossprod(model.matrix(ref)*sqrt(ref$prior.weights*fisher)))))
errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-exact)),
  deviance=abs(fit$deviance-deviance(ref))/max(1,abs(deviance(ref))),
  null_deviance=abs(fit$null.deviance-ref$null.deviance)/max(1,abs(ref$null.deviance)),
  aic=abs(fit$aic-AIC(ref))/max(1,abs(AIC(ref))),df=abs(fit$df.residual-ref$df.residual)+abs(fit$nobs-nobs(ref)))
result<-data.frame(family=paste('survival',link),variant=variant,n=n,p=p,periods=fit$periods,person_periods=fit$nobs,seconds=elapsed,
  bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors),stored_R_se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
  bound_coef=fit$score.error,bound_se=fit$se.error)
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
saveRDS(list(fit=fit,reference=ref),file.path(root,'fit.rds'));print(result)
stopifnot(all(errors<=1e-8));f$cleanup();cat('PASS: discrete-time survival R comparison\n')
