test_that("the IPW sandwich meat columns reproduce R's HC0 for every estimand", {
  set.seed(812);n<-300L
  d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),g=sample(c("common","rare"),n,TRUE,c(.8,.2)),o=rnorm(n,sd=.1),sw=sample(1:3,n,TRUE))
  d$t<-rbinom(n,1,plogis(-.2+.5*d$x1-.4*d$x2+.3*(d$g=="rare")))
  schema<-list(A=list(columns=c("id","t","x1","g")),B=list(columns=c("id","y","x2","o","sw")))
  pooled<-function(formula,weights) {
    text<-gsub("`?\\b[AB]`?\\$`?id`?","id",paste(deparse(formula),collapse=""))
    env<-new.env();env$one<-function(x)rep(1,NROW(x))
    x<-model.matrix(stats::as.formula(text,env=env),d);w<-if(is.null(weights))rep(1,n) else eval(parse(text=weights),d)
    mass<-sum(w);center<-colSums(x*w)/mass
    list(moments=list(n=n,mass=mass,center=center,scatter=crossprod(sweep(x,2,center)*sqrt(w)),traffic=list()))
  }
  for(family in c("gaussian","poisson"))for(estimand in c("ATE","ATT","ATC","stabilized"))for(weighted in c(FALSE,TRUE)) {
    d$y<-if(family=="gaussian")1+.5*d$t+.3*d$x2+rnorm(n) else rpois(n,exp(.2+.4*d$t-.2*d$x2+d$o))
    sw<-if(weighted)d$sw else rep(1,n)
    ps<-glm(t~x1+g+x2,binomial,d,weights=sw);e<-fitted(ps);share<-weighted.mean(d$t,sw)
    w<-switch(estimand,ATE=ifelse(d$t==1,1/e,1/(1-e)),ATT=ifelse(d$t==1,1,e/(1-e)),ATC=ifelse(d$t==1,(1-e)/e,1),
      stabilized=ifelse(d$t==1,share/e,(1-share)/(1-e)))*sw
    outcome<-if(family=="gaussian")y~t+x1+x2 else y~t+x2+offset(o)
    ref<-suppressWarnings(glm(outcome,family,d,weights=w))
    x<-model.matrix(ref);mu<-fitted(ref);v<-if(family=="poisson")mu else 1
    bread<-solve(crossprod(x*sqrt(w*v)));hc0<-bread%*%crossprod(x*(w*(d$y-mu)))%*%bread
    fit<-list(coefficients=coef(ref),nobs=n,covariance=bread*if(family=="gaussian")2 else 1,dispersion=2)
    ipw<-list(estimand=if(estimand=="stabilized")"ATE" else estimand,share=if(estimand=="stabilized")share)
    testthat::local_mocked_bindings(.vert_model_call=function(...)schema,
      .vert_protected_moments=function(formula,data,conns,subset,fraction,weights,...)pooled(formula,weights),.package="dsVertClient")
    r<-.vert_ipw_meat(fit,list(coefficients=coef(ps)),ipw,outcome,t~x1+g+x2,"D",if(weighted)"sw",NULL,"na.omit",
      list(A="a",B="b"),if(family=="gaussian")"gaussian identity" else "poisson log")
    expect_equal(unname(r$covariance),unname(hc0),tolerance=1e-10,info=paste(family,estimand,weighted))
  }
})
