# Installed-package two-owner comparisons. Run from the client repository:
# Rscript tests/catalogue-a.R nb 1000 5 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);root<-args[4];variant<-if(length(args)>4L)args[5] else 'correlated'
dir.create(root,recursive=TRUE,showWarnings=FALSE)
root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
source('tests/catalogue-reference.R')
set.seed(20261230+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.45^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$w<-runif(n,.7,1.3);d$o<-rnorm(n,sd=.08)
eta<-.2+drop(x%*%rep(c(.15,-.12),length.out=p))+d$o
if(family=='nb') {
  d$y<-rnbinom(n,mu=exp(eta),size=2)
} else if(family=='ordinal') {
  d$y<-ordered(findInterval(eta+rlogis(n),c(-2.2,.3,1.5))+1L)
} else stop('Unknown catalogue case')
if(variant=='admission') {
  d[[paste0('x',p)]]<-factor(ifelse(d[[paste0('x',p)]]>quantile(d[[paste0('x',p)]],.95),'rare','common'))
  d$x1[seq.int(13L,n,by=37L)]<-NA_real_;d$x2[seq.int(17L,n,by=41L)]<-NA_real_
  d$w[seq.int(19L,n,by=53L)]<-0
}
left<-seq.int(1L,p,by=2L);right<-setdiff(seq_len(p),left)
f<-step1_fixture(list(A=d[c('id','y',paste0('x',left))],B=d[c('id','w','o',paste0('x',right))]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
formula<-reformulate(c(paste0('x',seq_len(p)),'offset(o)'),response='y')
f$metrics$bytes<-f$metrics$calls<-0;start<-proc.time()[3]
subset<-if(variant=='admission')'x2 > -1 & x3 < 1' else NULL
fit<-switch(family,nb=ds.vert.nb(formula,'D',weights='w',subset=subset,datasources=f$conns),
  ordinal=ds.vert.polr(formula,'D',weights='w',subset=subset,datasources=f$conns))
elapsed<-proc.time()[3]-start
reference_data<-if(variant=='admission')d[which(d$x2 > -1 & d$x3 < 1),] else d
ref<-switch(family,nb=catalogue_nb_reference(formula,data=reference_data,weights=reference_data$w),
  ordinal=withCallingHandlers(catalogue_polr_reference(formula,data=reference_data,weights=reference_data$w),
    warning=function(w)if(grepl('non-integer #successes',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning')))
errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
  deviance=abs(fit$deviance-ref$deviance)/max(1,abs(ref$deviance)),
  loglik=abs(as.numeric(logLik(fit))-as.numeric(logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
if(family=='nb')errors<-c(errors,theta=abs(fit$theta-ref$theta),theta_se=abs(fit$SE.theta-ref$SE.theta))
if(family=='ordinal')errors<-c(errors,cutpoints=max(abs(fit$zeta-ref$zeta)))
result<-data.frame(family=family,variant=variant,n=n,p=p,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
saveRDS(list(fit=fit,reference=ref),file.path(root,'fit.rds'));print(result)
stopifnot(all(errors<=1e-8));f$cleanup();cat('PASS: catalogue R comparison\n')
