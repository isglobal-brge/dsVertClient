# Rscript tests/uncentred.R FAMILY OWNERS N OUTPUT_DIRECTORY
local({
args<-commandArgs(TRUE);kind<-args[1];owners<-as.integer(args[2]);n<-as.integer(args[3]);root<-args[4]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root)
source('tests/step1-fixture.R');source('tests/catalogue-reference.R');library(dsVertClient)
reference_only<-length(args)>4L&&args[5]=='reference'
set.seed(431+n)
d<-data.frame(id=seq_len(n),age=50+10*rnorm(n),chol=200+40*rnorm(n),crp=3+2*rnorm(n))
eta<-.1+.03*(d$age-50)-.005*(d$chol-200)+.08*(d$crp-3)
d$g<-factor(rep(seq_len(8),length.out=n))
d$y<-170+.2*(d$age-50)-.05*(d$chol-200)+d$crp+rnorm(n,sd=10)
if(kind=='lmer')d$y<-d$y+rnorm(8,sd=8)[d$g]
d$event<-rbinom(n,1,plogis(eta));d$count<-rpois(n,exp(eta));d$nb<-rnbinom(n,mu=exp(eta),size=2)
d$ord<-ordered(findInterval(eta+rlogis(n),c(-1.3,.4,1.5))+1L)
d$bmi<-27+4*rnorm(n);d$glucose<-100+20*rnorm(n)
d$time<-pmin(rexp(n,exp(eta)/5),10)
d$binary<-as.integer(d$count>1)
if(kind=='gaussian-missing')d$crp[1:4]<-NA_real_
left<-c('id','y','event','count','nb','ord','time','g','age','bmi',if(startsWith(kind,'ipw-'))'binary')
parts<-if(owners==3L)list(A=d[left],B=d[c('id','chol','glucose')],C=d[c('id','crp')]) else
 list(A=d[c(left,'crp')],B=d[c('id','chol','glucose')])
f<-if(reference_only)list(conns=NULL,metrics=new.env(),cleanup=function()NULL) else step1_fixture(parts,root)
if(!reference_only)invisible(ds.vert.align('D',id='id',datasources=f$conns))
cached<-function(expression) {
 if(reference_only) {
  path<-file.path(root,'fit-only.rds')
  return(if(file.exists(path))readRDS(path) else readRDS(file.path(root,'fit.rds'))$fit)
 }
 value<-force(expression);saveRDS(value,file.path(root,'fit-only.rds'))
 saveRDS(c(seconds=unname(proc.time()[3]-start),bytes=f$metrics$bytes,calls=f$metrics$calls),file.path(root,'measurement.rds'))
 value
}
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3];tight<-glm.control(epsilon=1e-14,maxit=200)
formula<-switch(kind,gaussian=y~age+chol+crp,'gaussian-missing'=y~age+chol+crp,
 binomial=event~age+chol,'binomial-full'=event~age+chol+crp,'binomial-bmi'=event~bmi+glucose,poisson=count~age+chol+crp,
 nb=nb~age+chol+crp,ordinal=ord~age+chol+crp,
 'gaussian-lasso'=y~age+chol+crp,'binomial-lasso'=event~age+chol,'poisson-lasso'=count~age+chol+crp,
 ipw=y~event+age+chol,'ipw-full'=y~event+age+chol+crp,
 'ipw-binomial'=binary~event+age+chol+crp,'ipw-poisson'=count~event+age+chol+crp,gee=y~age+chol+crp,lmer=y~age+chol+crp+(1|g),
 'survival-logit'=survival::Surv(time,event)~age+chol,
 'survival-cloglog'=survival::Surv(time,event)~age+chol)
errors<-numeric();fit<-ref<-NULL
if(kind%in%c('gaussian','gaussian-missing','binomial','binomial-full','binomial-bmi','poisson')) {
 family<-sub('-.*','',kind)
 fit<-cached(ds.vert.glm(formula,'D',family=family,datasources=f$conns))
 ref<-glm(formula,family,d,control=tight)
 V<-vcov(ref)
 if(family!='gaussian') {
  X<-model.matrix(ref);mu<-fitted(ref);w<-if(family=='binomial')mu*(1-mu) else mu
  V<-solve(crossprod(X*sqrt(w)))
 }
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(V)))),
  covariance=max(abs(vcov(fit)-V)),deviance=abs(fit$deviance-deviance(ref))/max(1,deviance(ref)))
}
if(kind=='ipw'||startsWith(kind,'ipw-')) {
 treatment<-if(kind=='ipw')event~age+chol else event~age+chol+crp
 family<-switch(kind,'ipw-binomial'='binomial','ipw-poisson'='poisson','gaussian')
 fit<-cached(ds.vert.ipw(formula,treatment,'D',family=family,datasources=f$conns))
 ps<-glm(treatment,binomial,d,control=tight);prop<-fitted(ps);d$iw<-ifelse(d$event==1,1/prop,1/(1-prop))
 ref<-suppressWarnings(glm(formula,family,d,weights=iw,control=tight))
 errors<-c(propensity=max(abs(coef(fit$propensity)-coef(ps))),coef=max(abs(coef(fit)-coef(ref))),
  se=max(abs(fit$outcome$se-sqrt(diag(vcov(ref))))),covariance=max(abs(vcov(fit)-vcov(ref))),
  deviance=abs(fit$outcome$deviance-deviance(ref))/max(1,deviance(ref)))
 if(family=='gaussian')errors<-c(errors,aic=abs(fit$outcome$aic-AIC(ref))/max(1,abs(AIC(ref))))
}
if(kind=='nb') {
 fit<-cached(ds.vert.nb(formula,'D',datasources=f$conns));ref<-catalogue_nb_reference(formula,d)
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),theta=abs(fit$theta-ref$theta),
  covariance=max(abs(vcov(fit)-vcov(ref))),theta_se=abs(fit$SE.theta-ref$SE.theta),
  loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
}
if(kind=='ordinal') {
 fit<-cached(ds.vert.polr(formula,'D',datasources=f$conns))
 # MASS differentiates its score numerically. Use a well-scaled pooled-R
 # reference, then map its full covariance back; raw-unit finite differences
 # otherwise miss the 1e-8 SE tolerance despite reaching the same optimum.
 reference_data<-d;reference_data$age<-(d$age-50)/16;reference_data$chol<-(d$chol-200)/64;reference_data$crp<-d$crp/4
 ref<-catalogue_polr_reference(formula,reference_data)
 J<-diag(c(1/16,1/64,1/4,rep(1,length(ref$zeta))))
 J[3+seq_along(ref$zeta),1:3]<-rep(c(50/16,200/64,0),each=length(ref$zeta))
 reference_beta<-drop(J%*%c(coef(ref),ref$zeta));reference_covariance<-J%*%vcov(ref)%*%t(J)
 errors<-c(coef=max(abs(coef(fit)-reference_beta[1:3])),cutpoints=max(abs(fit$zeta-reference_beta[-(1:3)])),se=max(abs(fit$se-sqrt(diag(reference_covariance)))),
  covariance=max(abs(vcov(fit)-reference_covariance)),
  loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
}
if(grepl('lasso$',kind)) {
 family<-sub('-lasso','',kind);X<-model.matrix(formula,d)[,-1,drop=FALSE];Y<-model.response(model.frame(formula,d))
 fit<-cached(ds.vert.lasso(formula,'D',family=family,lambda=.05,datasources=f$conns))
 ref<-glmnet::glmnet(X,Y,family=family,lambda=.05,control=list(thresh=1e-20,maxit=1e7))
 errors<-c(coef=max(abs(fit$coefficients-as.matrix(coef(ref)))))
}
if(kind=='gee') {
 fit<-cached(ds.vert.geeglm(formula,data='D',id='g',corstr='exchangeable',datasources=f$conns))
 ref<-geepack::geeglm(formula,id=g,data=d[order(d$g),],corstr='exchangeable',control=geepack::geese.control(epsilon=1e-15,maxit=1000))
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
  covariance=max(abs(vcov(fit)-vcov(ref))),alpha=abs(fit$geese$alpha-ref$geese$alpha))
}
if(kind=='lmer') {
 source('tests/step2d-reference.R')
 fit<-cached(ds.vert.lmer(formula,'D',datasources=f$conns));ref<-reference_intercept(formula,d)
 errors<-c(coef=max(abs(coef(fit)-lme4::fixef(ref))),se=max(abs(fit$se-sqrt(diag(as.matrix(vcov(ref)))))),
  covariance=max(abs(vcov(fit)-as.matrix(vcov(ref)))),
  loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
}
if(startsWith(kind,'survival-')) {
 link<-sub('survival-','',kind)
 fit<-cached(ds.vert.survglm(formula,'D',breaks=c(3,6),link=link,datasources=f$conns))
 Surv<-survival::Surv
 expanded<-survival::survSplit(Surv(time,event)~.,data=d,cut=c(3,6),episode='period')
 ref<-glm(event~factor(period)+age+chol,binomial(link),expanded,control=tight)
 if(link=='cloglog') {
  # Fisher scoring can stop on a flat deviance before the coefficients meet
  # the comparison tolerance. Refine the same pooled-R likelihood using its
  # observed information, then let glm rebuild the reference at that root.
  X<-model.matrix(ref);response<-ref$y;b<-coef(ref)
  for(iteration in seq_len(20L)) {
   u<-exp(drop(X%*%b));m<-u/expm1(u)
   score<-drop(crossprod(X,ifelse(response==1,-m,u)))
   observed<-ifelse(response==1,m*(u-1+m),u)
   step<-solve(crossprod(X,X*observed),score);b<-b-step
   if(max(abs(step))<1e-13)break
  }
  ref<-glm(event~factor(period)+age+chol,binomial(link),expanded,start=b,control=tight)
 }
 X<-model.matrix(ref);mu<-fitted(ref);derivative<-ref$family$mu.eta(drop(X%*%coef(ref)));V<-solve(crossprod(X*sqrt(derivative^2/(mu*(1-mu)))))
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(V)))),covariance=max(abs(vcov(fit)-V)),
  deviance=abs(fit$deviance-deviance(ref))/max(1,deviance(ref)))
}
measurement<-if(file.exists(file.path(root,'measurement.rds')))readRDS(file.path(root,'measurement.rds')) else
 c(seconds=unname(proc.time()[3]-start),bytes=f$metrics$bytes,calls=f$metrics$calls)
result<-data.frame(family=kind,owners=owners,n=n,t(measurement),t(errors))
print(result);write.csv(result,file.path(root,'result.csv'),row.names=FALSE);saveRDS(list(fit=fit,reference=ref),file.path(root,'fit.rds'))
f$cleanup();stopifnot(length(errors)>0,all(errors<=1e-8));cat('PASS: uncentred',kind,owners,'owners\n')

})
