source('tests/step1-fixture.R')
set.seed(28);n<-120L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n));d$y<-rbinom(n,1,plogis(.2+.3*d$x-.2*d$z))
f<-step1_fixture(list(A=d[c('id','y','x')],B=d[c('id','z')]),Sys.getenv('DSVERT_TEST_ROOT'))
a<-ds.vert.align('D',id='id',datasources=f$conns)
start<-proc.time()[3];f$metrics$bytes<-0;f$metrics$calls<-0
fit<-ds.vert.glm(y~x+z,'D',family='binomial',datasources=f$conns)
ref<-glm(y~x+z,data=d,family=binomial(),control=glm.control(epsilon=1e-14))
default<-glm(y~x+z,data=d,family=binomial())
print(c(seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls));print(fit$traffic)
print(c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
 deviance=fit$deviance-deviance(ref),null=fit$null.deviance-ref$null.deviance,iterations=fit$iter,trials=fit$trials))
print(c(default_R_se_difference=max(abs(fit$se-sqrt(diag(vcov(default)))))))
saveRDS(list(fit=fit,reference=ref,default=default),file.path(Sys.getenv('DSVERT_TEST_ROOT'),'fit.rds'))
stopifnot(max(abs(coef(fit)-coef(ref)))<1e-8,max(abs(fit$se-sqrt(diag(vcov(ref)))))<1e-8,
 abs(fit$deviance-deviance(ref))<1e-8*deviance(ref),abs(fit$null.deviance-ref$null.deviance)<1e-8,
 abs(fit$aic-AIC(ref))<1e-8,fit$score.error<=1e-8,fit$se.error<=1e-8)
f$cleanup();cat('PASS: protected logistic score BFGS, certified series and final information\n')
