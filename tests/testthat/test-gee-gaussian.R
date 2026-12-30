test_that("Gaussian GEE from cluster moments matches geepack", {
  skip_if_not_installed("geepack")
  set.seed(3);C<-40;n<-sample(3:6,C,TRUE);cl<-rep(seq_len(C),n);N<-length(cl)
  x<-rnorm(N);z<-rnorm(N);y<-1+.5*x-.2*z+rnorm(C)[cl]+rnorm(N);d<-data.frame(y,x,z,cl)
  X<-cbind(1,x,z);dimnames(X)<-list(NULL,c("(Intercept)","x","z"))
  G<-crossprod(X);Xy<-drop(crossprod(X,y));S<-rowsum(X,cl);Sy<-drop(rowsum(y,cl));nc<-as.numeric(table(cl))
  for(cs in c("independence","exchangeable")) {
    fit<-.vert_gee_solve(G,Xy,sum(y^2),N,S,Sy,nc,cs)
    ref<-geepack::geeglm(y~x+z,id=cl,data=d,corstr=cs,control=geepack::geese.control(epsilon=1e-15,maxit=500))
    expect_equal(unname(fit$beta),unname(coef(ref)),tolerance=1e-12)
    expect_equal(fit$phi,unname(ref$geese$gamma),tolerance=1e-12)
    if(cs=="exchangeable")expect_equal(fit$alpha,unname(ref$geese$alpha),tolerance=1e-12)
  }
})

test_that("a negative exchangeable correlation matches geepack", {
  skip_if_not_installed("geepack")
  set.seed(4);C<-40;n<-sample(3:6,C,TRUE);cl<-rep(seq_len(C),n);N<-length(cl)
  u<-rnorm(N);e<-u-.3*ave(u,cl);x<-rnorm(N);z<-rnorm(N);y<-1+.5*x-.2*z+e;d<-data.frame(y,x,z,cl)
  X<-cbind(1,x,z);G<-crossprod(X);Xy<-drop(crossprod(X,y));S<-rowsum(X,cl);Sy<-drop(rowsum(y,cl));nc<-as.numeric(table(cl))
  fit<-.vert_gee_solve(G,Xy,sum(y^2),N,S,Sy,nc,"exchangeable")
  ref<-geepack::geeglm(y~x+z,id=cl,data=d,corstr="exchangeable",control=geepack::geese.control(epsilon=1e-15,maxit=500))
  expect_lt(fit$alpha,0)
  expect_equal(unname(fit$beta),unname(coef(ref)),tolerance=1e-12)
  expect_equal(fit$alpha,unname(ref$geese$alpha),tolerance=1e-12)
})

test_that("the Gaussian GEE certificate bounds the fixed point and refuses a tighter tolerance", {
  skip_if_not_installed("geepack")
  set.seed(5);C<-30;n<-sample(3:6,C,TRUE);cl<-rep(seq_len(C),n);N<-length(cl)
  x<-rnorm(N);z<-rnorm(N);y<-1+.5*x-.2*z+rnorm(C)[cl]+rnorm(N);d<-data.frame(y,x,z,cl)
  X<-cbind(1,x,z);G<-crossprod(X);Xy<-drop(crossprod(X,y));yy<-sum(y^2)
  S<-rowsum(X,cl);Sy<-drop(rowsum(y,cl));nc<-as.numeric(table(cl));e<-1e-14
  for(cs in c("independence","exchangeable")) {
    fit<-.vert_gee_solve(G,Xy,yy,N,S,Sy,nc,cs)
    XR<-rowsum(X*(y-drop(X%*%fit$beta)),cl)
    errors<-list(G=e*abs(G)+e,Xy=e*abs(Xy)+e,yy=e*yy,S=e*abs(S)+e,Sy=e*abs(Sy)+e,XR=e*abs(XR)+e)
    z<-.vert_gee_certificate(G,Xy,yy,N,S,Sy,nc,fit,XR,errors,cs)
    expect_true(z$valid);expect_lt(z$coef,1e-8);expect_lt(z$se,1e-8)
    ref<-geepack::geeglm(y~x+z,id=cl,data=d,corstr=cs,control=geepack::geese.control(epsilon=1e-15,maxit=500))
    expect_lte(max(abs(fit$beta-coef(ref))),z$coef+1e-13)
    expect_lte(max(abs(sqrt(diag(z$covariance))-sqrt(diag(vcov(ref))))),z$se+1e-13)
    if(cs=="exchangeable")expect_lte(abs(fit$alpha-ref$geese$alpha),z$alpha+1e-13)
    expect_false(.vert_gee_certificate(G,Xy,yy,N,S,Sy,nc,fit,XR,errors,cs,goal=z$coef/2)$valid)
  }
  # Moments known only to 1e-8 (relative) cannot certify 1e-8.
  big<-lapply(errors,function(x)x*1e6)
  expect_false(.vert_gee_certificate(G,Xy,yy,N,S,Sy,nc,fit,XR,big,"exchangeable")$valid)
})
