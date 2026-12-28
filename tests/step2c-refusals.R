source('tests/step1-fixture.R')
set.seed(37);n<-80L
d<-data.frame(id=seq_len(n),x=rnorm(n),z=rnorm(n),y=rnorm(n),w=rep(1,n),rare=factor(c('rare',rep('common',n-1))))
d$x[1]<-NA;d$w[2]<-0
f<-step1_fixture(list(A=d[c('id','x','y','w','rare')],B=d[c('id','z')]),Sys.getenv('DSVERT_TEST_ROOT'))
a<-ds.vert.align('D',id='id',datasources=f$conns)
staged<-function(formula,data,...)dsVertClient:::.vert_protected_moments(formula,data,...,joint=FALSE)
refused<-function(expr,pattern) {
  error<-tryCatch({force(expr);NULL},error=conditionMessage)
  stopifnot(is.character(error),grepl(pattern,error,ignore.case=TRUE))
}
refused(staged(y~x+z,'D',datasources=f$conns),'complete aligned')
refused(staged(y~z,'D',subset='z>0',datasources=f$conns),'Subsets require joint admission')
refused(staged(y~z+rare,'D',datasources=f$conns),'category less than filter threshold')
refused(staged(y~z,'D',weights='w',datasources=f$conns),'positive complete weights')
stopifnot(!length(list.files(Sys.getenv('DSVERT_TEST_ROOT'),pattern='cross-incident',recursive=TRUE)))
f$cleanup();cat('PASS: incomplete, subset, rare-category and zero-weight staged refusals precede cross-sum release\n')
