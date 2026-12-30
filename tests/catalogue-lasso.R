# Installed-package two-owner binomial or Poisson lasso compared with glmnet.
# Rscript tests/catalogue-lasso.R binomial 1000 5 OUTPUT_DIRECTORY [correlated|admission]
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);root<-args[4]
variant<-if(length(args)>4L)args[5] else 'correlated'
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261233+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.6^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$o<-rnorm(n,sd=.1);d$w<-sample(1:2,n,replace=TRUE)
eta<-.1+drop(x%*%rep(c(.5,-.4,0,.25,0),length.out=p))/sqrt(p/5)+d$o
d$y<-if(family=='binomial')rbinom(n,1,plogis(eta)) else rpois(n,exp(eta-.2))
subset<-NULL;keep<-rep(TRUE,n)
if(variant=='admission') {
  d$x1[seq.int(13L,n,by=37L)]<-NA_real_;d$x2[seq.int(17L,n,by=41L)]<-NA_real_
  subset<-'x2 > -2';keep<-stats::complete.cases(d)&d$x2> -2
}
formula<-reformulate(c(paste0('x',seq_len(p)),'offset(o)'),response='y')
left<-seq.int(1L,p,by=2L);right<-setdiff(seq_len(p),left)
f<-step1_fixture(list(A=d[c('id','y','o',paste0('x',left))],B=d[sample.int(n),c('id','w',paste0('x',right))]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
lambda<-c(.05,.01)
start<-proc.time()[3]
fit<-ds.vert.lasso(formula,'D',lambda=lambda,family=family,weights='w',subset=subset,datasources=f$conns)
elapsed<-proc.time()[3]-start
cc<-d[which(keep),];xm<-as.matrix(cc[paste0('x',seq_len(p))])
ref<-glmnet::glmnet(xm,cc$y,family=family,weights=cc$w,offset=cc$o,lambda=lambda,standardize=TRUE,
  control=list(thresh=1e-20,maxit=1e7))
errors<-c(coef=max(abs(fit$coefficients-as.matrix(coef(ref)))),dev_ratio=max(abs(fit$dev.ratio-ref$dev.ratio)),
  nulldev=abs(fit$nulldev-ref$nulldev)/max(1,abs(ref$nulldev)),df=sum(abs(fit$df-ref$df)))
result<-data.frame(family=paste(family,'lasso'),variant=variant,n=n,p=p,rows=fit$nobs,seconds=elapsed,bytes=f$metrics$bytes,
  calls=f$metrics$calls,passes=fit$passes,t(errors),bound_coef=max(fit$coefficient.error))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
saveRDS(list(fit=fit,reference=ref),file.path(root,'fit.rds'));print(result)
stopifnot(all(errors<=1e-8));f$cleanup();cat('PASS: lasso glmnet comparison\n')
