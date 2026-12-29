source("tests/step1-fixture.R")
set.seed(202629)
n<-180L
x<-matrix(rnorm(n*6L),n,6L,dimnames=list(NULL,paste0("x",1:6)))
d<-data.frame(id=seq_len(n),y=1+x%*%seq(.1,.6,.1)+rnorm(n),x)
owners<-as.integer(Sys.getenv("DSVERT_TEST_OWNERS","3"))
parts<-setNames(lapply(seq_len(owners),function(k) {
 columns<-colnames(x)[(seq_len(ncol(x))-1L)%%owners==k-1L]
 d[sample.int(n),c("id",if(k==1L)"y",columns),drop=FALSE]
}),LETTERS[seq_len(owners)])
fixture<-step1_fixture(parts,Sys.getenv("DSVERT_TEST_ROOT"))
fed<-ds.vert.align("D",id="id",datasources=fixture$conns)
start<-proc.time()[3];fixture$metrics$bytes<-0;fixture$metrics$calls<-0
fit<-ds.vert.glm(y~x1+x2+x3+x4+x5+x6,"D",datasources=fixture$conns)
ref<-glm(y~x1+x2+x3+x4+x5+x6,data=d)
stopifnot(max(abs(coef(fit)-coef(ref)))<1e-8,max(abs(fit$se-sqrt(diag(vcov(ref)))))<1e-8,
 abs(fit$deviance-deviance(ref))<1e-8*deviance(ref))
print(c(seconds=proc.time()[3]-start,bytes=fixture$metrics$bytes,calls=fixture$metrics$calls))
cr<-ds.vert.cor("D",colnames(x),datasources=fixture$conns)
pc<-ds.vert.pca("D",colnames(x),datasources=fixture$conns)
pr<-prcomp(x)
stopifnot(max(abs(cr-cor(x)))<1e-8,max(abs(pc$sdev-pr$sdev))<1e-8,
 isTRUE(attr(cr,"traffic")$cached),isTRUE(pc$traffic$cached))
ridge<-ds.vert.ridge(fit,lambda=.1);lasso<-ds.vert.lasso(fit,lambda=.1)
xs<-scale(x,scale=FALSE);sc<-sqrt(colMeans(xs^2));xs<-sweep(xs,2,sc,`/`)
b<-drop(solve(crossprod(xs)/n+diag(.1,6),crossprod(xs,d$y-mean(d$y))/n))/sc
b<-c(mean(d$y)-sum(colMeans(x)*b),b)
stopifnot(max(abs(as.vector(coef(ridge))-b))<1e-8)
if(requireNamespace("glmnet",quietly=TRUE)) {
 lr<-glmnet::glmnet(x,d$y,lambda=.1,thresh=1e-15,maxit=1000000)
 stopifnot(max(abs(as.vector(coef(lasso))-as.vector(coef(lr))))<1e-8)
}
fixture$cleanup()
cat("PASS: protected Gaussian and reused correlation/PCA/ridge/lasso on",owners,"owners\n")
