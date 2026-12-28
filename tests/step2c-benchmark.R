source("tests/step1-fixture.R")
args<-commandArgs(TRUE);n<-as.integer(args[1]);p<-as.integer(args[2]);root<-args[3]
set.seed(n+p+2026)
x<-matrix(rnorm(n*p),n,p,dimnames=list(NULL,paste0("x",seq_len(p))))
beta<-(-1)^seq_len(p)/sqrt(p);y<-.5+drop(x%*%beta)+rnorm(n)
d<-data.frame(id=seq_len(n),y,x);left<-seq_len(p%/%2L);right<-setdiff(seq_len(p),left)
fixture<-step1_fixture(list(A=d[c("id","y",colnames(x)[left])],
 B=d[sample.int(n),c("id",colnames(x)[right])]),file.path(root,"services"))
fed<-ds.vert.align("D",id="id",datasources=fixture$conns)
metrics<-fixture$metrics
reset<-function(){metrics$bytes<-0;metrics$calls<-0;metrics$request_bytes<-0;metrics$reply_bytes<-0}
rows<-list()
record<-function(model,seconds,coef=NA_real_,se=NA_real_,dev=NA_real_,traffic=list()) {
 rows[[length(rows)+1L]]<<-data.frame(n=n,p=p,owners=2,model=model,seconds=seconds,
   bytes=metrics$bytes,request_bytes=metrics$request_bytes,reply_bytes=metrics$reply_bytes,calls=metrics$calls,
   keys=if(is.null(traffic$keys))0 else traffic$keys,inputs=if(is.null(traffic$inputs))0 else traffic$inputs,
   replies=if(is.null(traffic$replies))0 else traffic$replies,
   relay_legs=if(is.null(traffic$relay_legs))0 else traffic$relay_legs,
   coefficient_error=coef,se_error=se,deviance_relative_error=dev)
 write.csv(do.call(rbind,rows),file.path(root,"results.csv"),row.names=FALSE)
}
formula<-reformulate(colnames(x),response="y")
reset();start<-proc.time()[3];fit<-ds.vert.glm(formula,"D",datasources=fixture$conns);elapsed<-proc.time()[3]-start
ref<-glm(formula,data=d)
ce<-max(abs(coef(fit)-coef(ref)));se<-max(abs(fit$se-sqrt(diag(vcov(ref)))));de<-abs(fit$deviance-deviance(ref))/max(1,abs(deviance(ref)))
stopifnot(ce<1e-8,se<1e-8,de<1e-8)
record("gaussian",elapsed,ce,se,de,fit$traffic)
reset();start<-proc.time()[3];cr<-ds.vert.cor("D",colnames(x),datasources=fixture$conns);elapsed<-proc.time()[3]-start
error<-max(abs(cr-cor(x)));stopifnot(error<1e-8);record("correlation_cached",elapsed,error,traffic=attr(cr,"traffic"))
reset();start<-proc.time()[3];pc<-ds.vert.pca("D",colnames(x),datasources=fixture$conns);elapsed<-proc.time()[3]-start
pr<-prcomp(x);signs<-sign(colSums(pc$rotation*pr$rotation));error<-max(abs(pc$rotation-sweep(pr$rotation,2,signs,`*`)))
stopifnot(error<1e-8,max(abs(pc$sdev-pr$sdev))<1e-8);record("pca_cached",elapsed,error,traffic=pc$traffic)
xc<-scale(x,scale=FALSE);sc<-sqrt(colMeans(xc^2));xs<-sweep(xc,2,sc,`/`);yc<-y-mean(y)
reset();start<-proc.time()[3];ridge<-ds.vert.ridge(fit,lambda=.1);elapsed<-proc.time()[3]-start
b<-drop(solve(crossprod(xs)/n+diag(.1,p),crossprod(xs,yc)/n))/sc;b<-c(mean(y)-sum(colMeans(x)*b),b)
de<-sum((y-cbind(1,x)%*%b)^2)
error<-max(abs(as.vector(coef(ridge))-b));stopifnot(error<1e-8)
record("ridge_cached",elapsed,error,dev=abs(ridge$deviance-de)/max(1,de))
if(requireNamespace("glmnet",quietly=TRUE)) {
 reset();start<-proc.time()[3];lasso<-ds.vert.lasso(fit,lambda=.1);elapsed<-proc.time()[3]-start
 lr<-glmnet::glmnet(x,y,lambda=.1,thresh=1e-15,maxit=1000000);b<-as.vector(coef(lr));de<-sum((y-cbind(1,x)%*%b)^2)
 error<-max(abs(as.vector(coef(lasso))-b));stopifnot(error<1e-8)
 record("lasso_cached",elapsed,error,dev=abs(lasso$deviance-de)/max(1,de))
}
saveRDS(list(quantization=fit$quantization.error,profiles=attr(fit$moments,"profiles")),file.path(root,"profile.rds"))
print(do.call(rbind,rows));fixture$cleanup()
