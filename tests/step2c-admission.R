source('tests/step1-fixture.R')
set.seed(30);n<-80L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n),y=rnorm(n),f=factor(rep(c('a','b'),each=n/2)))
f<-step1_fixture(list(A=d[c('id','y','x','f')],B=d[c('id','z')]),Sys.getenv('DSVERT_TEST_ROOT'))
a<-ds.vert.align('D',id='id',datasources=f$conns)
start<-proc.time()[3];f$metrics$bytes<-0;f$metrics$calls<-0
z<-dsVertClient:::.vert_protected_moments(y~x+z+f,'D',f$conns,joint=TRUE)
fit<-dsVertClient:::.vert_gaussian(z$moments,'y',c('x','z','fb'),TRUE)
r<-glm(y~x+z+f,data=d)
print(c(seconds=proc.time()[3]-start,bytes=f$metrics$bytes,calls=f$metrics$calls))
print(c(coef=max(abs(fit$coefficients-coef(r))),se=max(abs(fit$se-sqrt(diag(vcov(r))))),deviance=fit$deviance-deviance(r)))
stopifnot(max(abs(fit$coefficients-coef(r)))<1e-8,max(abs(fit$se-sqrt(diag(vcov(r)))))<1e-8,
 abs(fit$deviance-deviance(r))<1e-8,nobs(r)==z$moments$n)
f$cleanup();cat('PASS: endpoint masked admission and authorized Gram release\n')
