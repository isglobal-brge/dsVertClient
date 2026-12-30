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

test_that("the logistic IPW sandwich reproduces HC0 within its certified bound", {
  set.seed(813);n<-400L
  d<-data.frame(x1=rnorm(n),x2=rnorm(n),sw=sample(1:3,n,TRUE))
  d$t<-rbinom(n,1,plogis(-.2+.5*d$x1-.4*d$x2));d$y<-rbinom(n,1,plogis(-.3+.6*d$t+.4*d$x1-.3*d$x2))
  tight<-glm.control(epsilon=1e-15,maxit=100)
  for(weighted in c(FALSE,TRUE)) {
    sw<-if(weighted)d$sw else rep(1,n)
    ps<-glm(t~x1+x2,binomial,d,weights=sw,control=tight);e<-fitted(ps);w<-ifelse(d$t==1,1/e,1/(1-e))*sw
    ref<-suppressWarnings(glm(y~t+x1+x2,binomial,d,weights=w,control=tight))
    x<-model.matrix(ref);mu<-fitted(ref)
    # sandwich::sandwich(ref): bread (X'W mu(1-mu) X)^-1, estfun w (y - mu) x.
    bread<-solve(crossprod(x*sqrt(w*mu*(1-mu))));meat<-crossprod(x*(w*(d$y-mu)));hc0<-bread%*%meat%*%bread
    fit<-list(coefficients=coef(ref),covariance=bread,covariance.same=1e-12,score.error=1e-12,weight.error=1e-13,
      row.bound=sqrt(max(rowSums(x^2))),fraction=56L,revisions=list(A="r",B="r"))
    value<-c(unlist(lapply(seq_len(ncol(x)),function(i)meat[i,seq_len(i)])),colSums(w^2*x^2))
    testthat::local_mocked_bindings(
      .vert_protected_moments=function(...)list(model="m",plan=list(session="s"),prepared=list(A=list(revision="r"),B=list(revision="r"))),
      .vert_model_call=function(conns,data,model,action,request=list(),...) {
        if(action=="bands")return(list(A=list(radius=4,predictor_error=1e-15,design_radius=2),B=list(radius=4,predictor_error=1e-15,design_radius=2)))
        if(action=="series")return(list(A=list(series=list(mean=list(),information=list()))))
        list()
      },.vert_request=function(...)list(),
      .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation)
        list(value=value,error=rep(1e-12,length(value)),function_error=c(mean=1e-13,information=1e-13),traffic=list(keys=0)),
      .package="dsVertClient")
    r<-.vert_ipw_binomial_meat(fit,y~t+x1+x2,"D",if(weighted)"sw",NULL,"na.omit",list(A="a",B="b"),list(estimand="ATE"))
    expect_equal(unname(r$covariance),unname(hc0),tolerance=1e-10)
    expect_true(r$valid);expect_lt(r$se.error,1e-8)
    expect_lte(max(abs(r$se-sqrt(diag(hc0)))),r$se.error)
    expect_false(.vert_ipw_binomial_meat(fit,y~t+x1+x2,"D",if(weighted)"sw",NULL,"na.omit",list(A="a",B="b"),
      list(estimand="ATE"),goal=r$se.error/2)$valid)
    fit$weight.error<-1e-6
    expect_false(.vert_ipw_binomial_meat(fit,y~t+x1+x2,"D",if(weighted)"sw",NULL,"na.omit",list(A="a",B="b"),list(estimand="ATE"))$valid)
  }
})

# Plain-R stacked estimating equations (M-estimation sandwich A^-1 B A^-T) for
# an ATE-weighted logistic outcome: psi1 = u (T - e) z, psi2 = u v (y - mu) x.
stacked_reference <- function(t,y,u,ps,ref) {
  Z<-model.matrix(ps);X<-model.matrix(ref);e<-fitted(ps);eta<-ps$linear.predictors;mu<-fitted(ref)
  v<-ifelse(t==1,1/e,1/(1-e));dv<- -t*exp(-eta)+(1-t)*exp(eta)
  psi<-cbind(Z*(u*(t-e)),X*(u*v*(y-mu)))
  A11<- -crossprod(Z*(u*e*(1-e)),Z);A22<- -crossprod(X*(u*v*mu*(1-mu)),X);A21<-crossprod(X*(u*dv*(y-mu)),Z)
  A<-rbind(cbind(A11,matrix(0,ncol(Z),ncol(X))),cbind(A21,A22));Ai<-solve(A)
  index<-ncol(Z)+seq_len(ncol(X));(Ai%*%crossprod(psi)%*%t(Ai))[index,index]
}

test_that("stacked IPW standard errors match the plain-R M-estimation sandwich within their bound", {
  set.seed(814);n<-500L
  d<-data.frame(x1=rnorm(n),x2=rnorm(n),sw=sample(1:3,n,TRUE))
  d$t<-rbinom(n,1,plogis(-.2+.5*d$x1-.4*d$x2));d$y<-rbinom(n,1,plogis(-.3+.6*d$t+.4*d$x1-.3*d$x2))
  tight<-glm.control(epsilon=1e-15,maxit=100)
  for(weighted in c(FALSE,TRUE)) {
    u<-if(weighted)d$sw else rep(1,n)
    ps<-glm(t~x1+x2,binomial,d,weights=u,control=tight);e<-fitted(ps);eta<-ps$linear.predictors
    w<-ifelse(d$t==1,1/e,1/(1-e))*u
    ref<-suppressWarnings(glm(y~t+x1,binomial,d,weights=w,control=tight))
    X<-model.matrix(ref);Z<-model.matrix(ps);mu<-fitted(ref);y<-d$y;t<-d$t
    # The outcome score's derivative in the propensity coefficients, numerically.
    score<-function(a){ee<-plogis(drop(Z%*%a));colSums(X*(u*ifelse(t==1,1/ee,1/(1-ee))*(y-mu)))}
    numeric<-vapply(seq_len(ncol(Z)),function(j){h<-1e-6;a<-b<-coef(ps);a[j]<-a[j]+h;b[j]<-b[j]-h;(score(a)-score(b))/(2*h)},numeric(ncol(X)))
    dv<- -t*exp(-eta)+(1-t)*exp(eta)
    expect_equal(unname(numeric),unname(crossprod(X*(u*dv*(y-mu)),Z)),tolerance=1e-6)
    reference<-stacked_reference(t,y,u,ps,ref)
    small<-function(x)0*x+1e-13
    slope<-function(k,weights,second){out<-matrix(0,ncol(X),ncol(Z))
      for(a in seq_len(ncol(X)))for(b in seq_len(ncol(Z)))out[a,b]<-sqrt(sum(colSums(second*(u^k*weights*X[,a]*Z[,b]))^2));out}
    outcome<-list(meat=crossprod(X*(w*(y-mu))),squares=colSums(w^2*X^2),row_bound=sqrt(max(rowSums(X^2))),
      D=lapply(1:2,function(k)list(value=crossprod(X*(u^k*dv*(y-mu)),Z),quantization=matrix(1e-13,ncol(X),ncol(Z)),
        mass=sqrt(outer(colSums(u^k*abs(dv)*X^2),colSums(u^k*abs(dv)*Z^2))),mean_error=1e-14,information_error=1e-14,
        outcome_slope=slope(k,dv*mu*(1-mu),X),propensity_slope=slope(k,abs(dv)*(y-mu),Z))))
    outcome$error<-small(outcome$meat)
    propensity<-list(meat=crossprod(Z*(u*(t-e))),squares=colSums(u^2*Z^2),row_bound=sqrt(max(rowSums(Z^2))))
    propensity$error<-small(propensity$meat)
    fit<-list(covariance=solve(crossprod(X*(w*mu*(1-mu)),X)),covariance.same=1e-13,score.error=1e-13,weight.error=1e-13,
      ipw.local=1e-15,ipw.design.radius=sqrt(max(rowSums(Z^2))))
    psfit<-list(covariance=solve(crossprod(Z*(u*e*(1-e)),Z)),covariance.same=1e-13,score.error=1e-13)
    z<-.vert_ipw_stacked(fit,psfit,outcome,propensity)
    expect_equal(unname(z$covariance),unname(reference),tolerance=1e-10)
    expect_true(z$valid);expect_lt(z$se.error,1e-8)
    # Accounting for the propensity fit lowers the ATE outcome variance here.
    expect_true(all(diag(z$covariance)<=diag(fit$covariance%*%outcome$meat%*%fit$covariance)))
    expect_false(.vert_ipw_stacked(fit,psfit,outcome,propensity,goal=z$se.error/2)$valid)
  }
})
