# Installed-package two-owner IPW comparison with plain R. Run from the client repository:
# Rscript tests/catalogue-ipw.R gaussian 1000 5 OUTPUT_DIRECTORY [correlated|admission|weights] [ATE|ATT|ATC|stabilized]
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);root<-args[4]
variant<-if(length(args)>4L)args[5] else 'correlated';estimand<-if(length(args)>5L)args[6] else 'ATE'
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261231+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.5^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$t<-rbinom(n,1,plogis(-.3+drop(x%*%rep(c(.5,-.4,.3),length.out=p))/sqrt(p/5)))
mu<- .3+.5*d$t+.4*d$x1-.3*d$x2
d$o<-rnorm(n,sd=.1);d$sw<-sample(1:3,n,replace=TRUE)
d$y<-switch(family,gaussian=mu+rnorm(n),binomial=rbinom(n,1,plogis(mu-.5)),poisson=rpois(n,exp(mu-.2+d$o)))
outcome<-if(family=='poisson')y~t+x1+x2+offset(o) else y~t+x1+x2
treatment<-reformulate(paste0('x',seq_len(p)),response='t')
subset<-NULL
if(variant=='admission') {
  d$g<-factor(ifelse(d$x3>quantile(d$x3,.9),'rare','common'))
  treatment<-reformulate(c(paste0('x',setdiff(seq_len(p),3L)),'g'),response='t')
  d$x1[seq.int(13L,n,by=37L)]<-NA_real_;d$x2[seq.int(17L,n,by=41L)]<-NA_real_
  subset<-'x2 > -2'
}
left<-seq.int(1L,p,by=2L);right<-setdiff(seq_len(p),left)
a<-c('id','t',paste0('x',left),if(variant=='admission')'g');b<-c('id','y','o','sw',paste0('x',right))
weights<-if(variant=='weights')'sw' else NULL
f<-step1_fixture(list(A=d[a],B=d[sample.int(n),b]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
stabilize<-estimand=='stabilized';target<-if(stabilize)'ATE' else estimand
start<-proc.time()[3]
robust<-TRUE;stacked<-family=='binomial'&&estimand=='ATE'
fit<-ds.vert.ipw(outcome,treatment,'D',family=family,estimand=target,stabilize=stabilize,weights=weights,robust=robust,subset=subset,
  datasources=f$conns,stacked=stacked)
elapsed<-proc.time()[3]-start
variables<-unique(c(all.vars(outcome),all.vars(treatment)))
keep<-stats::complete.cases(d[variables])&if(is.null(subset))TRUE else with(d,eval(parse(text=subset)))
cc<-d[which(keep),];if(is.null(weights))cc$sw<-1
tight<-glm.control(epsilon=1e-15,maxit=200)
ps<-glm(treatment,binomial,data=cc,weights=sw,control=tight);e<-fitted(ps);share<-weighted.mean(cc$t,cc$sw)
cc$w<-switch(estimand,ATE=ifelse(cc$t==1,1/e,1/(1-e)),ATT=ifelse(cc$t==1,1,e/(1-e)),
  ATC=ifelse(cc$t==1,(1-e)/e,1),stabilized=ifelse(cc$t==1,share/e,(1-share)/(1-e)))*cc$sw
ref<-withCallingHandlers(glm(outcome,family=family,data=cc,weights=w,control=tight),
  warning=function(w)if(grepl('non-integer',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning'))
o<-fit$outcome
# glm stores the covariance of its last IRLS iterate, one step behind its
# returned coefficients; the reference uses the information at those coefficients.
exact_se<-function(g) {
  if(g$family$family=='gaussian')return(sqrt(diag(vcov(g))))
  x<-model.matrix(g);mu<-fitted(g);v<-if(g$family$family=='binomial')mu*(1-mu) else mu
  sqrt(diag(solve(crossprod(x*sqrt(g$prior.weights*v)))))
}
# HC0 sandwich of the weighted glm at its returned coefficients (sandwich::sandwich).
hc0<-function(g) {
  x<-model.matrix(g);w<-g$prior.weights;mu<-fitted(g)
  v<-switch(g$family$family,poisson=mu,binomial=mu*(1-mu),1)
  bread<-solve(crossprod(x*sqrt(w*v)));meat<-crossprod(x*(w*(g$y-mu)));sqrt(diag(bread%*%meat%*%bread))
}
# Stacked estimating equations (M-estimation sandwich A^-1 B A^-T) of the
# propensity score psi1 = u (T - e) z and the ATE-weighted score psi2 = u v (y - mu) x.
stacked_se<-function(ps,g,u) {
  Z<-model.matrix(ps);X<-model.matrix(g);e<-fitted(ps);eta<-ps$linear.predictors;mu<-fitted(g);t<-ps$y;y<-g$y
  v<-ifelse(t==1,1/e,1/(1-e));dv<- -t*exp(-eta)+(1-t)*exp(eta)
  psi<-cbind(Z*(u*(t-e)),X*(u*v*(y-mu)))
  A<-rbind(cbind(-crossprod(Z*(u*e*(1-e)),Z),matrix(0,ncol(Z),ncol(X))),
    cbind(crossprod(X*(u*dv*(y-mu)),Z),-crossprod(X*(u*v*mu*(1-mu)),X)))
  Ai<-solve(A);index<-ncol(Z)+seq_len(ncol(X));sqrt(diag((Ai%*%crossprod(psi)%*%t(Ai))[index,index]))
}
errors<-c(propensity_coef=max(abs(coef(fit$propensity)-coef(ps))),propensity_se=max(abs(fit$propensity$se-exact_se(ps))),
  coef=max(abs(coef(fit)-coef(ref))),se=max(abs(o$se-exact_se(ref))),
  deviance=abs(o$deviance-deviance(ref))/max(1,abs(deviance(ref))),
  null_deviance=abs(o$null.deviance-ref$null.deviance)/max(1,abs(ref$null.deviance)),
  aic=if(family=='binomial')0 else abs(o$aic-AIC(ref))/max(1,abs(AIC(ref))),
  df=abs(o$df.residual-ref$df.residual)+abs(o$nobs-sum(ref$prior.weights>0)),
  robust_se=if(robust)max(abs(o$robust.se-hc0(ref))/hc0(ref)) else 0,
  stacked_se=if(stacked)max(abs(o$stacked.se-stacked_se(ps,ref,cc$sw))) else 0)
result<-data.frame(family=family,variant=variant,estimand=estimand,n=n,p=p,rows=o$nobs,seconds=elapsed,bytes=f$metrics$bytes,
  calls=f$metrics$calls,t(errors),stored_R_se=max(abs(o$se-sqrt(diag(vcov(ref))))),bound_coef=o$score.error,bound_se=o$se.error,
  weight_error=o$weight.error,bound_robust_se=if(is.null(o$robust.se.error))NA_real_ else o$robust.se.error,
  robust_se_absolute=if(robust)max(abs(o$robust.se-hc0(ref))) else 0,
  bound_stacked_se=if(stacked)o$stacked.se.error else NA_real_)
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
saveRDS(list(fit=fit,reference=ref,propensity=ps),file.path(root,'fit.rds'));print(result)
stopifnot(all(errors<=1e-8),family!='binomial'||is.na(o$aic));f$cleanup();cat('PASS: IPW R comparison\n')
