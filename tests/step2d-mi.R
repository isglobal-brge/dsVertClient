source("tests/step1-fixture.R")
k<-as.integer(Sys.getenv("DSVERT_TEST_OWNERS","3"))
set.seed(916)
n<-180L
x<-matrix(rnorm(n*5),n,5,dimnames=list(NULL,paste0("x",1:5)))
d<-data.frame(id=seq_len(n),y=1+x%*%seq(.1,.5,.1)+rnorm(n),x)
d$x1[seq_len(30)]<-NA_real_
parts<-list(A=d[c("id","y","x1","x2")],B=d[c("id","x3","x4","x5")])
if(k==3L){parts$B$x5<-NULL;parts$C<-d[c("id","x5")]}
f<-step1_fixture(parts,Sys.getenv("DSVERT_TEST_ROOT"))
alignment<-ds.vert.align("D",id="id",datasources=f$conns)
# The test owns its synthetic inputs. Recover their alignment order from the
# fixture, not through an analyst-facing endpoint.
order<-get("D_aligned",envir=f$server$getSession(f$conns$A@sid))$id
pooled<-d[match(order,d$id),];formula<-y~x1+x2+x3+x4+x5
refs<-lapply(1:2,function(j) {
  z<-pooled;miss<-is.na(z$x1);X<-cbind(1,z$y,z$x2)
  precision<-crossprod(X[!miss,,drop=FALSE])+diag(c(0,1,1))
  covariance<-solve(precision);b<-drop(covariance%*%crossprod(X[!miss,,drop=FALSE],z$x1[!miss]))
  v<-sum((z$x1[!miss]-drop(X[!miss,,drop=FALSE]%*%b))^2)/(sum(!miss)-3)
  set.seed(41L+j)
  draw<-b+drop(t(chol(v*covariance+diag(1e-12,3)))%*%rnorm(3))
  z$x1[miss]<-drop(X[miss,,drop=FALSE]%*%draw)+sqrt(v)*rnorm(sum(miss))
  glm(formula,data=z)
})
fit<-ds.vert.mi(formula,"D",impute_columns="x1",m=2,seed=41L,datasources=f$conns)
bs<-vapply(refs,coef,numeric(6));W<-Reduce(`+`,lapply(refs,vcov))/2;B<-stats::cov(t(bs));T<-W+1.5*B
stopifnot(max(abs(fit$coefficients-rowMeans(bs)))<1e-8,max(abs(fit$covariance-T))<1e-8,
 max(abs(fit$std_errors-sqrt(diag(T))))<1e-8,fit$n_obs==n)
for(conn in f$conns)stopifnot(!any(startsWith(ls(f$server$getSession(conn@sid)),"dsvert_mi_")))
print(c(coefficient_error=max(abs(fit$coefficients-rowMeans(bs))),covariance_error=max(abs(fit$covariance-T))))
f$cleanup();cat("PASS: local numeric MI, protected fits and Rubin pooling on",k,"owners\n")
