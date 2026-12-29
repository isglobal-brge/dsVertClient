# Deterministic independent and correlated logistic designs, with alternating
# owners in the correlated case so adjacent columns span the owner boundary.
step2k_logistic_fixture <- function(n=10000L,p=20L,correlated=FALSE) {
  set.seed(20261228+n+p)
  x<-matrix(rnorm(n*p),n,p);colnames(x)<-paste0('x',seq_len(p))
  if(correlated) {
    x<-x%*%chol(.7^abs(outer(seq_len(p),seq_len(p),'-')))
    x[,3]<-rbinom(n,1,.2);x[,8]<-exp(x[,8]/2)
    eta<- -2+drop(x%*%rep(c(.6,-.4,.3,-.5),length.out=p))
    left<-seq.int(1L,p,by=2L)
  } else {
    eta<-.2+drop(x%*%((-1)^seq_len(p)*.4/sqrt(p)))
    left<-seq_len(ceiling(p/2))
  }
  colnames(x)<-paste0('x',seq_len(p))
  list(x=x,y=rbinom(n,1,plogis(eta)),left=left,right=setdiff(seq_len(p),left))
}
