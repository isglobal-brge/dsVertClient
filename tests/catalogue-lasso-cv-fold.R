# Installed two-owner binomial lasso cross-validation, one fold per run (a full
# cross-validation exceeds the 15-minute test cap): the full-data path against
# glmnet, the fold's own training path against glmnet on the fold complement,
# and the held-out deviance at the interpolated coefficients against
# predict.glmnet. The fold sums of all runs are assembled against cv.glmnet by
# tests/catalogue-lasso-cv-assemble.R.
# Rscript tests/catalogue-lasso-cv-fold.R binomial 200 2 3 3 FOLD OUTPUT_DIRECTORY
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3])
nfolds<-as.integer(args[4]);nlambda<-as.integer(args[5]);k<-as.integer(args[6]);root<-args[7]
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
fam<-get(family)();start<-proc.time()[3]
full<-ds.vert.lasso(formula,'D',family=family,weights='w',nlambda=nlambda,datasources=f$conns)
train<-dsVertClient:::.vert_lasso(formula,'D',fam,NULL,TRUE,'w',sprintf("fold != %d",k),NULL,list(),f$conns,'na.omit',nlambda=nlambda)
path<-do.call(cbind,lapply(train$results,`[[`,"coefficients"));rownames(path)<-train$design
beta<-dsVertClient:::.vert_lambda_interp(path,train$lambda,full$lambda)
held<-dsVertClient:::.vert_lasso(formula,'D',fam,NULL,TRUE,'w',sprintf("fold == %d",k),NULL,list(),f$conns,'na.omit',at=beta)
elapsed<-proc.time()[3]-start
xm<-as.matrix(d[paste0('x',seq_len(p))]);tight<-list(thresh=1e-20,maxit=1e7);out<-d$fold==k
ref<-glmnet::glmnet(xm,d$y,family=family,weights=d$w,offset=d$o,nlambda=nlambda,control=tight)
rtrain<-glmnet::glmnet(xm[!out,,drop=FALSE],d$y[!out],family=family,weights=d$w[!out],offset=d$o[!out],nlambda=nlambda,control=tight)
e<-predict(rtrain,xm[out,,drop=FALSE],s=ref$lambda,newoffset=d$o[out]);y<-d$y[out];w<-d$w[out]
dev<-if(family=='binomial')2*(log1p(exp(e))-y*e) else 2*(ifelse(y==0,0,y*log(y))-y-(y*e-exp(e)))
rD<-colSums(w*dev)
errors<-c(lambda=max(abs(full$lambda/ref$lambda-1)),path_length=abs(length(full$lambda)-length(ref$lambda)),
  coef=max(abs(full$coefficients-as.matrix(coef(ref)))),train_lambda=max(abs(train$lambda/rtrain$lambda-1)),
  train_coef=max(abs(path-as.matrix(coef(rtrain)))),heldout=max(abs(held$deviance-rD)/rD),weight=abs(held$mass-sum(w)))
result<-data.frame(family=paste(family,'lasso cv fold'),fold=k,n=n,p=p,folds=nfolds,lambdas=length(full$lambda),seconds=elapsed,
  bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors),bound_deviance=max(held$deviance.error),max_radius=max(held$radius))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
write.csv(data.frame(fold=k,lambda=full$lambda,deviance=held$deviance,weight=held$mass,nzero=full$df),file.path(root,'fold.csv'),row.names=FALSE)
print(result)
stopifnot(errors["path_length"]==0,all(errors[c("lambda","train_lambda")]<=1e-8),all(errors[c("coef","train_coef","heldout","weight")]<=1e-7))
f$cleanup();cat('PASS: lasso cross-validation fold against glmnet\n')
