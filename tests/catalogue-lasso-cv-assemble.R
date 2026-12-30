# Assemble the fold runs of tests/catalogue-lasso-cv-fold.R as ds.vert.cv.lasso
# does and compare with cv.glmnet on the same data and folds.
# Rscript tests/catalogue-lasso-cv-assemble.R binomial 200 2 3 3 RUN_DIRECTORY...
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3])
nfolds<-as.integer(args[4]);nlambda<-as.integer(args[5]);dirs<-args[-(1:5)]
set.seed(20261237+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.6^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$o<-rnorm(n,sd=.1);d$w<-sample(1:2,n,replace=TRUE);d$fold<-sample(rep(seq_len(nfolds),length.out=n))
eta<-.1+drop(x%*%rep(c(.5,-.4,0,.25,0),length.out=p))/sqrt(p/5)+d$o
d$y<-if(family=='binomial')rbinom(n,1,plogis(eta)) else rpois(n,exp(eta-.2))
folds<-do.call(rbind,lapply(dirs,function(r)read.csv(file.path(r,'fold.csv'))))
stopifnot(setequal(unique(folds$fold),seq_len(nfolds)))
D<-t(sapply(seq_len(nfolds),function(k)folds$deviance[folds$fold==k]));W<-sapply(seq_len(nfolds),function(k)folds$weight[folds$fold==k][1])
lambda<-folds$lambda[folds$fold==1];raw<-D/W;cvm<-colSums(D)/sum(W);cvsd<-sqrt(colSums(W*sweep(raw,2,cvm)^2)/sum(W)/(nfolds-1))
best<-min(cvm);lmin<-max(lambda[cvm<=best]);l1se<-max(lambda[cvm<=(cvm+cvsd)[match(lmin,lambda)]])
xm<-as.matrix(d[paste0('x',seq_len(p))])
ref<-glmnet::cv.glmnet(xm,d$y,family=family,weights=d$w,offset=d$o,foldid=d$fold,nlambda=nlambda,control=list(thresh=1e-20,maxit=1e7))
errors<-c(lambda=max(abs(lambda/ref$lambda-1)),cvm=max(abs(cvm-ref$cvm)/ref$cvm),cvsd=max(abs(cvsd-ref$cvsd)/ref$cvsd),
  choice=abs(lmin/ref$lambda.min-1)+abs(l1se/ref$lambda.1se-1),nzero=sum(abs(folds$nzero[folds$fold==1]-ref$nzero)))
print(errors);stopifnot(errors["nzero"]==0,all(errors[c("lambda","choice")]<=1e-8),all(errors[c("cvm","cvsd")]<=1e-7))
cat('PASS: assembled cross-validation against cv.glmnet\n')
