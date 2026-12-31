test_that("shared link information errors retain their Gram structure", {
  set.seed(732)
  for(p in c(2L,5L,20L)) {
    n<-300L;X<-cbind(1,matrix(rnorm(n*p),n,p));colnames(X)<-c('(Intercept)',paste0('x',seq_len(p)))
    X[,-1L]<-sweep(X[,-1L,drop=FALSE],2,seq(1,2,length.out=p),'*')
    y<-rep(.5,n);D<-cbind(y,X[,-1L,drop=FALSE]);w<-runif(n,.1,.25)
    center<-colMeans(D);m<-.vert_moments(n,n,center,crossprod(sweep(D,2,center)))
    attr(m,'raw.error')<-list(mass=1e-12,first=setNames(rep(1e-12,p+1L),colnames(D)),
      second=matrix(1e-11,p+1L,p+1L,dimnames=list(colnames(D),colnames(D))))
    attr(m,'weight_min')<-1
    truth<-crossprod(X,X*w);delta<-1e-7*sin(seq_len(n));Q<-diag(1e-10,p+1L)
    h<-truth-crossprod(X,X*delta)-Q;A<-solve(h)*(1+1e-14)
    pairs<-unlist(lapply(seq_len(p+1L),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
    qe<-vapply(pairs,function(ij)abs(Q[ij[1],ij[2]]),numeric(1))
    gram<-.vert_design_gram_bound(m,lapply(colnames(D),function(s)list(name=s,site='A')),TRUE)
    args<-list(m=m,h=h,inverse=A,gradient=rep(0,p+1L),score_error=rep(1e-12,p+1L),
      information_error=qe+1e-7*max(diag(crossprod(X))),response='y',predictors=colnames(X)[-1L],intercept=TRUE,
      row_bound=max(sqrt(rowSums(X^2))),information_norm=(p+1L)*max(qe)+gram*1e-7)
    old<-do.call(.vert_glm_certificate,args)
    improved<-do.call(.vert_glm_certificate,c(args,list(information_link=list(error=1e-7,quantization=qe))))
    observed<-norm(solve(truth)-A,'2')
    expect_lte(observed,improved$same)
    expect_lte(improved$same,old$same)
    expect_lt(improved$same,old$same/1.5)
    expect_lte(max(abs(sqrt(diag(solve(truth)))-sqrt(diag(A)))),improved$se)
    # The transform of the same operator enclosure covers uncentred units.
    T<-diag(p+1L);T[1L,-1L]<-seq(2,7,length.out=p)
    expect_lte(max(abs(T%*%(solve(truth)-A)%*%t(T))),max(rowSums(T^2))*improved$same)
  }
})

test_that("missing complete Gram enclosures retain the original information bound", {
  m<-.vert_moments(100,100,c(y=.5,x=0),structure(diag(c(25,100)),dimnames=list(c('y','x'),c('y','x'))))
  expect_identical(.vert_gram_sandwich_bound(m,diag(2),'x',TRUE),Inf)
})
