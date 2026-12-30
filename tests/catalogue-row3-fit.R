# Three-owner full fits against plain R, one model variable at each owner (n = 200, p = 2).
# Rscript tests/catalogue-row3-fit.R FAMILY N OUTPUT_DIRECTORY [private]   (FAMILY: survival, lasso)
# private (survival): missing values at both covariate owners and a subset at each of them.
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);root<-args[3]
private<-length(args)>3L&&args[4]=='private'
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261700+n)
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n))
if(family=='survival') {
  failure<-rexp(n,exp(-.5+.4*d$x1-.3*d$x2));censor<-runif(n,.5,4)
  d$time<-round(pmin(failure,censor),3);d$event<-as.numeric(failure<=censor);d$time[d$time<=0]<-.001
  owners<-list(A=c('id','time','event'),B=c('id','x1'),C=c('id','x2'))
  if(private){d$x1[seq.int(7L,n,by=23L)]<-NA_real_;d$x2[seq.int(11L,n,by=29L)]<-NA_real_}
} else {
  d$y<-rbinom(n,1,plogis(.1+.7*d$x1-.5*d$x2))
  owners<-list(A=c('id','x1'),B=c('id','x2'),C=c('id','y'))
}
f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3];errors<-c()
if(family=='survival') {
  breaks<-1;subset<-if(private)'x1 > -2 & x2 < 2' else NULL
  fit<-ds.vert.survglm(Surv(time,event)~x1+x2,'D',breaks=breaks,subset=subset,datasources=f$conns)
  Surv<-survival::Surv
  cc<-d[stats::complete.cases(d[c('time','event','x1','x2')]),];if(private)cc<-cc[cc$x1> -2&cc$x2<2,]
  pp<-survival::survSplit(Surv(time,event)~.,data=cc,cut=breaks,episode='period');pp$period<-factor(pp$period)
  ref<-glm(event~period+x1+x2,binomial,pp,control=glm.control(epsilon=1e-15,maxit=200))
  mu<-fitted(ref);exact<-sqrt(diag(solve(crossprod(model.matrix(ref)*sqrt(mu*(1-mu))))))
  errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-exact)),deviance=abs(fit$deviance-deviance(ref))/max(1,deviance(ref)))
  errors['person_periods']<-abs(fit$nobs-nrow(pp))
  extra<-c(rows=nrow(cc),score_evaluations=fit$score.evaluations,information_passes=fit$information.passes,bound_coef=fit$score.error,bound_se=fit$se.error)
} else {
  lambda<-.02
  fit<-ds.vert.lasso(y~x1+x2,'D',lambda=lambda,family='binomial',datasources=f$conns)
  ref<-glmnet::glmnet(as.matrix(d[c('x1','x2')]),d$y,family='binomial',lambda=lambda,control=list(thresh=1e-20,maxit=1e7))
  errors<-c(coef=max(abs(fit$coefficients-as.matrix(coef(ref)))),dev_ratio=max(abs(fit$dev.ratio-ref$dev.ratio)))
  extra<-c(passes=fit$passes,bound_coef=max(fit$coefficient.error))
}
elapsed<-proc.time()[3]-start
result<-data.frame(family=paste('three',family,'fit'),n=n,p=2L,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors),t(extra))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(all(errors<=1e-8));f$cleanup();cat('PASS: three-owner',family,'fit against R\n')
