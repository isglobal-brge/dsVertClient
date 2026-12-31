ipw_moments <- function(v,w) {
  mass<-sum(w);center<-colSums(v*w)/mass
  .vert_moments(nrow(v),mass,center,crossprod(sweep(v,2,center)*sqrt(w)))
}

test_that("weighted least squares bounds cover a relative weight perturbation", {
  set.seed(51);n<-400L;x<-matrix(rnorm(2*n),n);t<-rbinom(n,1,.4)
  y<-1+.5*t+drop(x%*%c(.3,-.2))+rnorm(n);v<-cbind(y=y,t=t,x1=x[,1],x2=x[,2])
  exact<-runif(n,1,6);e<-1e-6;used<-exact*(1+runif(n,-e,e))
  m<-ipw_moments(v,used);fit<-.vert_gaussian(m,"y",c("t","x1","x2"),TRUE)
  ref<-glm(y~t+x1+x2,data=as.data.frame(v),weights=exact)
  bound<-.vert_ipw_gaussian_bound(m,fit,"y",c("t","x1","x2"),TRUE,e)
  expect_lte(max(abs(fit$coefficients-coef(ref))),bound$coef)
  expect_lte(max(abs(fit$se-sqrt(diag(vcov(ref))))),bound$se)
  expect_lte(abs(fit$deviance-deviance(ref)),bound$deviance)
  expect_equal(.vert_ipw_gaussian_bound(m,fit,"y",c("t","x1","x2"),TRUE,0)$coef,0)
})

test_that("the GLM certificate covers propagated weight error at an exact root", {
  set.seed(52);n<-500L;x<-cbind(1,matrix(rnorm(2*n),n));y<-rbinom(n,1,plogis(drop(x%*%c(-.2,.5,-.4))))
  exact<-runif(n,1,4);e<-1e-11;used<-exact*(1+runif(n,-e,e))
  fit<-function(w)suppressWarnings(glm(y~x[,-1],family=binomial,weights=w,control=glm.control(epsilon=1e-15,maxit=100)))
  a<-fit(used);b<-fit(exact);beta<-coef(a);mu<-plogis(drop(x%*%beta))
  h<-crossprod(x*sqrt(used*mu*(1-mu)));dimnames(h)<-list(c("(Intercept)","x1","x2"),c("(Intercept)","x1","x2"))
  m<-ipw_moments(cbind(y=y,x1=x[,2],x2=x[,3]),used);attr(m,"quantization")<-0
  row<-max(sqrt(rowSums(x^2)))
  z<-.vert_glm_certificate(m,h,solve(h),rep(0,3),rep(1e-13,3),rep(1e-13,6),"y",c("x1","x2"),TRUE,row,
    weight_error=e,residual_mass=sqrt(sum(used)*sum(used*rowSums(x^2))))
  expect_true(z$valid)
  expect_lte(sqrt(sum((coef(a)-coef(b))^2)),z$coef)
  expect_lte(max(abs(sqrt(diag(vcov(a)))-sqrt(diag(vcov(b))))),z$se)
  expect_gt(z$weights,0)
  plain<-.vert_glm_certificate(m,h,solve(h),rep(0,3),rep(1e-13,3),rep(1e-13,6),"y",c("x1","x2"),TRUE,row)
  expect_lt(plain$coef,z$coef);expect_equal(plain$weights,0)
})

test_that("propensity error bounds and treated shares are exact where counts allow", {
  m<-ipw_moments(cbind(t=rep(0:1,c(60,40)),x=rnorm(100)),rep(1,100))
  attr(m,"raw.error")<-list(mass=1e-12,first=c(t=2e-12,x=1e-12))
  s<-.vert_response_share(m,"t")
  expect_identical(c(s$count,s$mass),c(40,100));expect_equal(s$share,.4);expect_lt(s$error,1e-15)
  attr(m,"ipw.design.radius")<-8;attr(m,"ipw.error")<-1e-15
  expect_equal(.vert_ipw_error(m,list(radius=1e-12)),expm1(8e-12+1e-15+16*.Machine$double.eps))
  expect_identical(.vert_ipw_error(m,NULL),0)
  expect_error(.vert_ipw_error(m,list(radius=1)),"not precise enough")
  condition<-tryCatch(.vert_ipw_precision(1e-9),error=identity)
  expect_s3_class(condition,"dsvert_ipw_precision")
})

test_that("ds.vert.ipw validates its estimand, family and owners before computing", {
  conns<-list(A=structure(list(),class="mock"),B=structure(list(),class="mock"))
  expect_error(ds.vert.ipw(y~t,t~x,"D",estimand="ATX",datasources=conns),"should be one of")
  expect_error(ds.vert.ipw(y~t,t~x,"D",family=stats::Gamma(),datasources=conns),"gaussian, binomial")
  expect_error(ds.vert.ipw(y~t,t~x,"D",estimand="ATT",stabilize=TRUE,datasources=conns),"ATE")
  expect_error(ds.vert.ipw(y~t,~x,"D",datasources=conns),"treatment as response")
  expect_error(ds.vert.ipw(y~t,t~x,"D",datasources=conns["A"]),"two or three owners")
})

test_that("the sharper weighted score shift covers a propensity coefficient error", {
  set.seed(53);n<-400L;z<-cbind(1,matrix(rnorm(2*n),n));t<-rbinom(n,1,plogis(drop(z%*%c(-.2,.6,-.5))))
  y<-rbinom(n,1,plogis(-.1+.5*t+.3*z[,2]));x<-cbind(1,t,z[,2])
  alpha<-c(-.2,.6,-.5);delta<-c(3e-9,-4e-9,2e-9);radius<-sqrt(sum(delta^2))
  weights<-function(a){e<-plogis(drop(z%*%a));ifelse(t==1,1/e,1/(1-e))}
  exact<-weights(alpha);used<-weights(alpha+delta);beta<-c(-.05,.4,.25);mu<-plogis(drop(x%*%beta))
  shift<-sqrt(sum(colSums((exact-used)*(y-mu)*x)^2))
  m<-ipw_moments(cbind(y=y,t=t,z1=z[,2]),used)
  attr(m,"ipw.square")<-c(value=sum(used*rowSums(z^2)),error=0);attr(m,"ipw.design.radius")<-max(sqrt(rowSums(z^2)))
  attr(m,"ipw.error")<-0;e<-.vert_ipw_error(m,list(radius=radius))
  bound<-.vert_ipw_score_shift(m,list(radius=radius),sum(used*rowSums(x^2)),e)
  expect_lte(shift,bound)
  expect_lt(bound,e*sqrt(sum(used)*sum(used*rowSums(x^2))))
})

test_that("the Poisson weighted score shift covers a propensity coefficient error", {
  set.seed(54);n<-400L;z<-cbind(1,matrix(rnorm(2*n),n));t<-rbinom(n,1,plogis(drop(z%*%c(-.2,.6,-.5))))
  y<-rpois(n,exp(.2+.4*t+.3*z[,2]));x<-cbind(1,t,z[,2])
  alpha<-c(-.2,.6,-.5);delta<-c(-2e-9,3e-9,4e-9);radius<-sqrt(sum(delta^2))
  weights<-function(a){e<-plogis(drop(z%*%a));ifelse(t==1,1,e/(1-e))}
  exact<-weights(alpha);used<-weights(alpha+delta);beta<-c(.15,.35,.25);mu<-exp(drop(x%*%beta))
  shift<-sqrt(sum(colSums((exact-used)*(y-mu)*x)^2))
  m<-ipw_moments(cbind(y=y,t=t,z1=z[,2]),used);row<-max(sqrt(rowSums(x^2)))
  attr(m,"ipw.square")<-c(value=sum(used*rowSums(z^2)),error=0);attr(m,"ipw.design.radius")<-max(sqrt(rowSums(z^2)))
  attr(m,"ipw.error")<-0;e<-.vert_ipw_error(m,list(radius=radius))
  mass<-row*(sum(used*y)+sum(used*mu))
  bound<-.vert_ipw_poisson_shift(m,list(radius=radius),row,sum(used*(y-mu)^2),mass,e)
  expect_lte(shift,bound);expect_lt(bound,e/(1-e)*mass)
})

test_that("the Gaussian weight bound remains useful in reported uncentred units", {
  set.seed(193);n<-240L
  v<-cbind(y=170+10*rnorm(n),age=50+10*rnorm(n),chol=200+40*rnorm(n))
  exact<-runif(n,1,4);e<-1e-6;used<-exact*(1+runif(n,-e,e))
  m<-ipw_moments(v,used);fit<-.vert_gaussian(m,"y",c("age","chol"),TRUE)
  ref<-glm(y~age+chol,data=as.data.frame(v),weights=exact)
  z<-.vert_ipw_gaussian_bound(m,fit,"y",c("age","chol"),TRUE,e)
  expect_lte(max(abs(coef(ref)-fit$coefficients)),z$coef)
  expect_lte(max(abs(sqrt(diag(vcov(ref)))-fit$se)),z$se)
  uncertain<-.vert_ipw_gaussian_bound(m,fit,"y",c("age","chol"),TRUE,e,list(deviance=1e-8,se=1e-9))
  expect_gte(uncertain$coef,z$coef)
})


test_that("an unresolved zero residual variance requests refinement without NaN", {
  z<-.vert_ipw_gaussian_bound(list(n=200),list(deviance=0,se=0),"y","x",TRUE,1e-6,
    list(deviance=1e-15,se=0))
  expect_identical(z$coef,Inf)
})
