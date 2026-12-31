# Rscript tests/row3-moment-reuse.R OUT
# Reuse released moments only after fresh plans/admission; no native state is reused.
source('tests/step1-fixture.R')
ns<-asNamespace('dsVertClient');root<-commandArgs(TRUE)[1]
set.seed(431);n<-96L
d<-data.frame(id=seq_len(n),x=50+10*rnorm(n),z=200+40*rnorm(n),u=3+2*rnorm(n),y=rbinom(n,1,.5))
f<-step1_fixture(list(A=d[c('id','y','x')],B=d[c('id','z')],C=d[c('id','u')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
close_model<-function(z) {
 ns$.vert_model_call(f$conns,'D',z$model,'close')
 ns$.vert_request(f$conns,call('vertCloseDS',session=z$plan$session))
}
for(private in c(FALSE,TRUE)) {
 subset<-if(private)'x > 40 & z < 240' else NULL
 get<-function(...)ns$.vert_protected_moments(y~x+z+u,'D',f$conns,subset=subset,
   family='binomial',mode='score-gram',retain=TRUE,normalize=TRUE,...)
 first<-get(fraction=48L);close_model(first)
 second<-get(fraction=48L)
 stopifnot(identical(first$moments$center,second$moments$center),
   identical(first$moments$scatter,second$moments$scatter),
   identical(attr(first$moments,'raw.error'),attr(second$moments,'raw.error')),
   grepl('reused released moments',attr(second$moments,'cost.actual')$scope,fixed=TRUE))
 # A retained cached model must still support its ordinary protected score.
 bands<-ns$.vert_model_call(f$conns,'D',second$model,'bands',list(coefficients=as.list(rep(0,4))))
 stopifnot(length(bands)==3L)
 close_model(second)
 refined<-get(fraction=52L)
 stopifnot(!identical(attr(first$moments,'score.signature'),attr(refined$moments,'score.signature')),
   attr(refined$moments,'traffic')$inputs>0)
 close_model(refined)
}
f$cleanup();cat('PASS: complete/private retained moments, exact bounds, fresh admission, precision invalidation\n')
