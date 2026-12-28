source('tests/step1-fixture.R')
set.seed(28268);n<-80L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n),w=rep(1:2,n/2),
              o1=rnorm(n,sd=.08),o2=rnorm(n,sd=.1))
d$y<-rbinom(n,1,plogis(.15+.3*d$x-.2*d$z+d$o1+d$o2))
d$x[c(2,7)]<-NA;d$z[c(11,14)]<-NA;d$w[3]<-0
f<-step1_fixture(list(A=d[c('id','y','x','o1')],B=d[c('id','z','w','o2')]),Sys.getenv('DSVERT_TEST_ROOT'))
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3]
fit<-ds.vert.glm(y~x+z+offset(o1),'D',family='binomial',weights='w',offset='o2',subset='x> -1 & z<1',datasources=f$conns)
ref<-glm(y~x+z+offset(o1),data=d,family=binomial(),weights=w,offset=o2,subset=x> -1 & z<1,control=glm.control(epsilon=1e-14))
print(c(seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls));print(fit$traffic)
errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
 deviance=fit$deviance-deviance(ref),null=fit$null.deviance-ref$null.deviance,aic=fit$aic-AIC(ref))
print(errors)
stopifnot(errors['coef']<1e-8,errors['se']<1e-8,abs(errors['deviance'])<1e-8*deviance(ref),
 abs(errors['null'])<1e-8*ref$null.deviance,abs(errors['aic'])<1e-8*AIC(ref))
saveRDS(list(fit=fit,reference=ref),file.path(Sys.getenv('DSVERT_TEST_ROOT'),'fit.rds'))
f$cleanup();cat('PASS: protected logistic with integer weights and offsets at both owners\n')
