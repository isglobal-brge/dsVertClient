source("tests/step1-fixture.R")
set.seed(8);n<-80L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n))
d$o<-rnorm(n,sd=.2);d$w<-runif(n,.5,1.5)
d$y<-rpois(n,exp(.3+.2*d$x-.15*d$z+d$o))
d$x[c(2,7)]<-NA;d$z[c(11,14)]<-NA;d$w[3]<-0
fixture<-step1_fixture(list(A=d[c("id","y","x")],B=d[c("id","z","w","o")]),Sys.getenv("DSVERT_TEST_ROOT"))
fed<-ds.vert.align("D",id="id",datasources=fixture$conns)
start<-proc.time()[3];fixture$metrics$bytes<-0;fixture$metrics$calls<-0
fit<-ds.vert.glm(y~x+z+offset(o),"D",family="poisson",weights="w",subset="x> -1 & z<1",datasources=fixture$conns)
ref<-glm(y~x+z+offset(o),data=d,weights=w,subset=x> -1 & z<1,family=poisson(),control=glm.control(epsilon=1e-14))
print(c(seconds=proc.time()[3]-start,bytes=fixture$metrics$bytes,calls=fixture$metrics$calls))
print(fit$traffic)
print(c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
 deviance=fit$deviance-deviance(ref),null=fit$null.deviance-ref$null.deviance,iterations=fit$iter,trials=fit$trials))
stopifnot(max(abs(coef(fit)-coef(ref)))<1e-8,
 max(abs(fit$se-sqrt(diag(vcov(ref)))))<1e-8,
 abs(fit$deviance-deviance(ref))<1e-8*deviance(ref),abs(fit$null.deviance-ref$null.deviance)<1e-8,
 abs(fit$aic-AIC(ref))<1e-8)
fixture$cleanup();cat("PASS: protected Poisson score BFGS and final information\n")
