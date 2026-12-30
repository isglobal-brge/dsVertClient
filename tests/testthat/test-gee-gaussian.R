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
