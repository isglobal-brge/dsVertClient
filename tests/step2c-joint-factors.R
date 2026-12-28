source('tests/step1-fixture.R')
set.seed(31);n<-100L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n),y=rnorm(n),f=factor(c(rep('a',45),rep('b',45),rep('c',10))),take=c(rep(TRUE,90),rep(FALSE,10)))
f<-step1_fixture(list(A=d[c('id','y','x','f')],B=d[c('id','z','take')]),Sys.getenv('DSVERT_TEST_ROOT'))
invisible(ds.vert.align('D',id='id',datasources=f$conns))
fit<-ds.vert.glm(y~x+z+f,'D',subset='take',datasources=f$conns)
r<-glm(y~x+z+f,data=d,subset=take)
print(c(coef=max(abs(coef(fit)-coef(r))),se=max(abs(fit$se-sqrt(diag(vcov(r))))),n=nobs(fit)))
stopifnot(identical(names(coef(fit)),names(coef(r))),nobs(fit)==90,max(abs(coef(fit)-coef(r)))<1e-8)
# A rare category appears only after the other owner's subset; no model share.
env<-f$server$getSession(f$conns$B@sid);env$D$take<-rep(FALSE,n);env$D$take[c(1:45,46,91:100)]<-TRUE
error<-tryCatch({ds.vert.glm(y~x+z+f,'D',subset='take',datasources=f$conns);''},error=conditionMessage)
stopifnot(grepl('nfilter.tab',error,fixed=TRUE))
env$D$take<-seq_len(n)<=2L
error<-tryCatch({ds.vert.glm(y~x+z+f,'D',subset='take',datasources=f$conns);''},error=conditionMessage)
stopifnot(grepl('nfilter.subset',error,fixed=TRUE))
f$cleanup();cat('PASS: joint absent levels are dropped; rare and small cohorts are refused\n')
