test_that("coefficient, covariance and cutpoint transformations preserve predictors", {
  m<-structure(list(),coordinates=list(center=c(age=50,chol=200),scale=c(age=16,chol=64)))
  labels<-c("(Intercept)","age","chol");T<-.vert_coordinate_matrix(m,labels)
  b<-setNames(c(.3,.4,-.2),labels);V<-diag(c(.02,.03,.04))
  z<-.vert_coordinate_report(T,b,V,1e-12,1e-12)
  X<-cbind(1,c(20,50,70),c(100,200,300));Z<-cbind(1,(X[,2]-50)/16,(X[,3]-200)/64)
  expect_equal(drop(X%*%z$coefficients),drop(Z%*%b),tolerance=1e-14)
  expect_equal(X%*%z$covariance%*%t(X),Z%*%V%*%t(Z),tolerance=1e-13)
  expect_gt(z$coef,1e-12)
  O<-.vert_coordinate_matrix(m,c("age","chol","low|high"),TRUE)
  theta<-c(.4,-.2,.3);raw<-drop(O%*%theta)
  expect_equal(raw[3]-drop(X[,-1]%*%raw[1:2]),theta[3]-drop(Z[,-1]%*%theta[1:2]),tolerance=1e-14)
})

test_that("reported radius covers coefficient, covariance and SE perturbations", {
  m<-structure(list(),coordinates=list(center=c(age=50,chol=200),scale=c(age=16,chol=64)))
  labels<-c("(Intercept)","age","chol");T<-.vert_coordinate_matrix(m,labels)
  b<-setNames(c(.3,.4,-.2),labels);V<-matrix(c(.1,.01,0,.01,.05,.01,0,.01,.08),3)
  radius<-1e-8;delta<-2e-10
  z<-.vert_coordinate_report(T,b,V,radius,delta)
  set.seed(193)
  for(j in 1:20) {
    direction<-rnorm(3);direction<-direction/sqrt(sum(direction^2))
    beta<-drop(T%*%(b+radius*direction))
    covariance<-T%*%(V+delta*tcrossprod(direction))%*%t(T)
    expect_lte(sqrt(sum((beta-z$coefficients)^2)),z$coef)
    expect_lte(norm(covariance-z$covariance,"2"),z$covariance.error)
    expect_lte(max(abs(sqrt(diag(covariance))-sqrt(diag(z$covariance)))),z$se)
  }
})
test_that("weight perturbations retain their Loewner bounds in reported coordinates", {
  T<-rbind(c(1,-50/16,-200/64),c(0,1/16,0),c(0,0,1/64))
  V<-matrix(c(.04,.002,-.001,.002,.07,.004,-.001,.004,.06),3)
  b<-c(.1,.4,-.3)
  for(w in c(1e-10,.01,.2))for(t in c(0,.01)) {
    z<-.vert_coordinate_report(T,b,V,0,1,same=0,exponent=t,weight_error=w)
    before<-sqrt(diag(T%*%V%*%t(T)))
    for(factor in c(exp(t)/(1-w),exp(-t)/(1+w))) {
      after<-sqrt(diag(T%*%(factor*V)%*%t(T)))
      expect_lte(max(abs(after-before)),z$se)
    }
  }
})
