# Installed two-owner lasso path and cross-validation compared with glmnet and cv.glmnet.
# Rscript tests/catalogue-lasso-cv.R binomial 500 5 3 8 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3])
nfolds<-as.integer(args[4]);nlambda<-as.integer(args[5]);root<-args[6]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261237+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.6^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$o<-rnorm(n,sd=.1);d$w<-sample(1:2,n,replace=TRUE);d$fold<-sample(rep(seq_len(nfolds),length.out=n))
eta<-.1+drop(x%*%rep(c(.5,-.4,0,.25,0),length.out=p))/sqrt(p/5)+d$o
d$y<-if(family=='binomial')rbinom(n,1,plogis(eta)) else rpois(n,exp(eta-.2))
formula<-reformulate(c(paste0('x',seq_len(p)),'offset(o)'),response='y')
left<-seq.int(1L,p,by=2L);right<-setdiff(seq_len(p),left)
f<-step1_fixture(list(A=d[c('id','y','o','fold',paste0('x',left))],B=d[sample.int(n),c('id','w',paste0('x',right))]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3]
cv<-ds.vert.cv.lasso(formula,'D',family=family,foldid='fold',nfolds=nfolds,nlambda=nlambda,weights='w',datasources=f$conns)
elapsed<-proc.time()[3]-start
xm<-as.matrix(d[paste0('x',seq_len(p))]);tight<-list(thresh=1e-20,maxit=1e7)
ref<-glmnet::cv.glmnet(xm,d$y,family=family,weights=d$w,offset=d$o,foldid=d$fold,nlambda=nlambda,control=tight)
fit<-cv$glmnet.fit;full<-ref$glmnet.fit
errors<-c(path_length=abs(length(cv$lambda)-length(ref$lambda)),lambda=max(abs(cv$lambda/ref$lambda-1)),
  coef=max(abs(fit$coefficients-as.matrix(coef(full,s=full$lambda)))),dev_ratio=max(abs(fit$dev.ratio-full$dev.ratio)),
  cvm=max(abs(cv$cvm-ref$cvm)/ref$cvm),cvsd=max(abs(cv$cvsd-ref$cvsd)/ref$cvsd),
  choice=abs(cv$lambda.min/ref$lambda.min-1)+abs(cv$lambda.1se/ref$lambda.1se-1),nzero=sum(abs(cv$nzero-ref$nzero)))
result<-data.frame(family=paste(family,'lasso cv'),n=n,p=p,folds=nfolds,lambdas=length(cv$lambda),seconds=elapsed,
  bytes=f$metrics$bytes,calls=f$metrics$calls,passes=cv$passes,t(errors),bound_deviance=max(cv$deviance.error))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(errors[c("path_length","nzero")]==0,all(errors[c("lambda","choice")]<=1e-8),all(errors[c("coef","dev_ratio","cvm","cvsd")]<=1e-7))
f$cleanup();cat('PASS: lasso path and cross-validation against cv.glmnet\n')
