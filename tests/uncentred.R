# Rscript tests/uncentred.R FAMILY OWNERS N OUTPUT_DIRECTORY
local({
args<-commandArgs(TRUE);kind<-args[1];owners<-as.integer(args[2]);n<-as.integer(args[3]);root<-args[4]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root)
source('tests/step1-fixture.R');source('tests/catalogue-reference.R')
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
if(kind=='gaussian-missing')d$crp[1:4]<-NA_real_
left<-c('id','y','event','count','nb','ord','time','g','age','bmi')
parts<-if(owners==3L)list(A=d[left],B=d[c('id','chol','glucose')],C=d[c('id','crp')]) else
 list(A=d[c(left,'crp')],B=d[c('id','chol','glucose')])
f<-step1_fixture(parts,root);invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3];tight<-glm.control(epsilon=1e-14,maxit=200)
formula<-switch(kind,gaussian=y~age+chol+crp,'gaussian-missing'=y~age+chol+crp,
 binomial=event~age+chol,'binomial-bmi'=event~bmi+glucose,poisson=count~age+chol+crp,
 nb=nb~age+chol+crp,ordinal=ord~age+chol+crp,
 'gaussian-lasso'=y~age+chol+crp,'binomial-lasso'=event~age+chol,'poisson-lasso'=count~age+chol+crp,
 ipw=y~event+age+chol,gee=y~age+chol+crp,lmer=y~age+chol+crp+(1|g),
 'survival-logit'=survival::Surv(time,event)~age+chol,
 'survival-cloglog'=survival::Surv(time,event)~age+chol)
errors<-numeric();fit<-ref<-NULL
if(kind%in%c('gaussian','gaussian-missing','binomial','binomial-bmi','poisson')) {
 family<-sub('-.*','',kind)
 fit<-ds.vert.glm(formula,'D',family=family,datasources=f$conns)
 ref<-glm(formula,family,d,control=tight)
 V<-vcov(ref)
 if(family!='gaussian') {
  X<-model.matrix(ref);mu<-fitted(ref);w<-if(family=='binomial')mu*(1-mu) else mu
  V<-solve(crossprod(X*sqrt(w)))
 }
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(V)))),
  covariance=max(abs(vcov(fit)-V)),deviance=abs(fit$deviance-deviance(ref))/max(1,deviance(ref)))
}
if(kind=='ipw') {
 fit<-ds.vert.ipw(formula,event~age+chol,'D',datasources=f$conns)
 ps<-glm(event~age+chol,binomial,d,control=tight);prop<-fitted(ps);d$iw<-ifelse(d$event==1,1/prop,1/(1-prop))
 ref<-glm(formula,gaussian,d,weights=iw,control=tight)
 errors<-c(propensity=max(abs(coef(fit$propensity)-coef(ps))),coef=max(abs(coef(fit)-coef(ref))),
  se=max(abs(fit$outcome$se-sqrt(diag(vcov(ref))))),deviance=abs(fit$outcome$deviance-deviance(ref))/max(1,deviance(ref)))
}
if(kind=='nb') {
 fit<-ds.vert.nb(formula,'D',datasources=f$conns);ref<-catalogue_nb_reference(formula,d)
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),theta=abs(fit$theta-ref$theta),
  theta_se=abs(fit$SE.theta-ref$SE.theta),loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
}
if(kind=='ordinal') {
 fit<-ds.vert.polr(formula,'D',datasources=f$conns);ref<-catalogue_polr_reference(formula,d)
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),cutpoints=max(abs(fit$zeta-ref$zeta)),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
  loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
}
if(grepl('lasso$',kind)) {
 family<-sub('-lasso','',kind);X<-model.matrix(formula,d)[,-1,drop=FALSE];Y<-model.response(model.frame(formula,d))
 fit<-ds.vert.lasso(formula,'D',family=family,lambda=.05,datasources=f$conns)
 ref<-glmnet::glmnet(X,Y,family=family,lambda=.05,control=list(thresh=1e-20,maxit=1e7))
 errors<-c(coef=max(abs(fit$coefficients-as.matrix(coef(ref)))))
}
if(kind=='gee') {
 fit<-ds.vert.geeglm(formula,data='D',id='g',corstr='exchangeable',datasources=f$conns)
 ref<-geepack::geeglm(formula,id=g,data=d[order(d$g),],corstr='exchangeable',control=geepack::geese.control(epsilon=1e-15,maxit=1000))
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),alpha=abs(fit$geese$alpha-ref$geese$alpha))
}
if(kind=='lmer') {
 source('tests/step2d-reference.R')
 fit<-ds.vert.lmer(formula,'D',datasources=f$conns);ref<-reference_intercept(formula,d)
 errors<-c(coef=max(abs(coef(fit)-lme4::fixef(ref))),se=max(abs(fit$se-sqrt(diag(as.matrix(vcov(ref)))))),
  loglik=abs(as.numeric(logLik(fit)-logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
}
if(startsWith(kind,'survival-')) {
 link<-sub('survival-','',kind)
 fit<-ds.vert.survglm(formula,'D',breaks=c(3,6),link=link,datasources=f$conns)
 expanded<-survival::survSplit(survival::Surv(time,event)~.,data=d,cut=c(3,6),episode='period')
 ref<-glm(event~factor(period)+age+chol,binomial(link),expanded,control=tight)
 X<-model.matrix(ref);mu<-fitted(ref);derivative<-ref$family$mu.eta(drop(X%*%coef(ref)));V<-solve(crossprod(X*sqrt(derivative^2/(mu*(1-mu)))))
 errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(V)))),deviance=abs(fit$deviance-deviance(ref))/max(1,deviance(ref)))
}
result<-data.frame(family=kind,owners=owners,n=n,seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors))
print(result);write.csv(result,file.path(root,'result.csv'),row.names=FALSE);saveRDS(list(fit=fit,reference=ref),file.path(root,'fit.rds'))
f$cleanup();stopifnot(length(errors)>0,all(errors<=1e-8));cat('PASS: uncentred',kind,owners,'owners\n')

})
