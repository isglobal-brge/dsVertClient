# Rscript tests/row3-moment-reuse.R OUT
# Reuse released moments only after fresh plans/admission; no native state is reused.
source('tests/step1-fixture.R')
ns<-asNamespace('dsVertClient');root<-commandArgs(TRUE)[1]
set.seed(431);n<-96L
d<-data.frame(id=seq_len(n),x=50+10*rnorm(n),z=200+40*rnorm(n),u=3+2*rnorm(n),y=rbinom(n,1,.5))
alpha<-c('(Intercept)'=-.375,x=.02,z=-.0025,u=.025)
eta<-drop(cbind(1,as.matrix(d[c('x','z','u')]))%*%alpha)
# This moment-only fixture uses one binary partition, so private products do
# not require an additional joint derived-category release. No fit is made.
d$t<-d$y
f<-step1_fixture(list(A=d[c('id','y','t','x')],B=d[c('id','z')],C=d[c('id','u')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
close_model<-function(z) {
 ns$.vert_model_call(f$conns,'D',z$model,'close')
 ns$.vert_request(f$conns,call('vertCloseDS',session=z$plan$session))
}
for(weighted in c(FALSE,TRUE))for(private in c(FALSE,TRUE)) {
 message('Moment check: weighted=',weighted,', private=',private)
 subset<-if(private)'x > 40 & z < 240' else NULL
 ipw<-if(weighted)list(formula=t~x+z+u,coefficients=alpha,estimand='ATE',radius=0) else NULL
 get<-function(...)ns$.vert_protected_moments(y~x+z+u,'D',f$conns,subset=subset,
   family='binomial',mode='score-gram',retain=TRUE,normalize=TRUE,ipw=ipw,precise=weighted,...)
 first<-get(fraction=48L)
 keep<-if(private)d$x>40&d$z<240 else rep(TRUE,n)
 weights<-if(weighted)1+ifelse(d$t==1,exp(-eta),exp(eta)) else rep(1,n)
 m<-first$moments;coordinates<-attr(m,'coordinates');e<-attr(m,'raw.error')
 X<-sweep(sweep(as.matrix(d[keep,names(m$center)]),2,coordinates$center,'-'),2,coordinates$scale,'/')
 errors<-c(abs(m$mass-sum(weights[keep])),abs(m$mass*m$center-colSums(X*weights[keep])),
   abs(m$scatter+m$mass*outer(m$center,m$center)-crossprod(X,X*weights[keep])))
 bounds<-c(e$mass,e$first,e$second)
 # Pooled R dot products and reconstructing raw totals from mean/scatter
 # also round. Enclose those comparison operations, without changing the
 # producer's returned bounds or the independent 1e-8 comparison limit.
 eps<-.Machine$double.eps;gamma<-(n+8)*eps/(1-(n+8)*eps)
 absolute<-c(sum(weights[keep]),colSums(abs(X)*weights[keep]),crossprod(abs(X),abs(X)*weights[keep]))
 comparison<-gamma*absolute+c(0,4*eps*abs(m$mass*m$center),
   8*eps*(abs(m$scatter)+m$mass*outer(abs(m$center),abs(m$center))))
 if(any(errors>bounds+comparison)) {
   print(data.frame(index=which(errors>bounds+comparison),error=errors[errors>bounds+comparison],bound=(bounds+comparison)[errors>bounds+comparison]))
   saveRDS(list(moments=m,errors=errors,bounds=bounds,X=X,weights=weights[keep]),file.path(root,'comparison-failure.rds'))
 }
 stopifnot(all(errors<=bounds+comparison),all(errors<=1e-8))
 close_model(first)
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
