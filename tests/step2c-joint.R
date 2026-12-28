source('tests/step1-fixture.R')
set.seed(30);n<-80L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n),y=rnorm(n),f=factor(rep(c('a','b'),each=n/2)))
d$x[c(2,7)]<-NA;d$z[c(11,14)]<-NA
d$w<-runif(n,.5,2);d$w[3]<-0;d$o<-rnorm(n,sd=.2)
f<-step1_fixture(list(A=d[c('id','y','x','f','o')],B=d[c('id','z','w')]),Sys.getenv('DSVERT_TEST_ROOT'))
invisible(ds.vert.align('D',id='id',datasources=f$conns))
start<-proc.time()[3];f$metrics$bytes<-0;f$metrics$calls<-0
fit<-ds.vert.glm(y~x*z+f+offset(o),'D',subset='x> -1 & z<1',weights='w',na.action=na.exclude,datasources=f$conns)
r<-glm(y~x*z+f+offset(o),data=d,subset=x> -1 & z<1,weights=w,na.action=na.exclude)
errors<-c(coef=max(abs(coef(fit)-coef(r))),se=max(abs(fit$se-sqrt(diag(vcov(r))))),deviance=fit$deviance-deviance(r),aic=fit$cohort.aic-AIC(glm(y~x*z+f+offset(o),data=d,subset=x> -1 & z<1 & w>0,weights=w)))
print(c(seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls));print(errors)
stopifnot(errors['coef']<1e-8,errors['se']<1e-8,abs(errors['deviance'])<1e-8*deviance(r),abs(errors['aic'])<1e-8,is.na(fit$aic),nobs(r)==nobs(fit))
cached<-ds.vert.glm(y~x*z+f+offset(o),'D',subset='x> -1 & z<1',weights='w',na.action=na.exclude,datasources=f$conns)
stopifnot(cached$traffic$inputs==0,identical(coef(fit),coef(cached)))
ridge<-ds.vert.ridge(fit,lambda=0);lasso<-ds.vert.lasso(fit,lambda=0)
stopifnot(max(abs(coef(ridge)-coef(r)))<1e-8,max(abs(coef(lasso)-coef(r)))<1e-8)
cr<-ds.vert.cor('D',c('x','z'),use='complete.obs',subset='x> -1 & z<1',datasources=f$conns)
keep<-with(d,!is.na(x)&!is.na(z)&x> -1&z<1);pooled<-d[keep,c('x','z')]
stopifnot(max(abs(cr-cor(pooled)))<1e-8,attr(cr,'nobs')==nrow(pooled))
pc<-ds.vert.pca('D',c('x','z'),subset='x> -1 & z<1',datasources=f$conns)
reference<-prcomp(pooled);signs<-sign(colSums(pc$rotation*reference$rotation))
stopifnot(max(abs(pc$sdev-reference$sdev))<1e-8,
 max(abs(sweep(pc$rotation,2,signs,`*`)-reference$rotation))<1e-8,pc$nobs==nrow(pooled),pc$traffic$inputs==0)
f$cleanup();cat('PASS: joint Gaussian interactions, weights, offsets, subsets, missingness, immutable reuse and correlation\n')
