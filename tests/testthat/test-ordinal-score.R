test_that("joint ordinal slopes, every cutpoint and inference agree with polr", {
  source(test_path('..','catalogue-reference.R'),local=TRUE)
  set.seed(917);n<-1000L
  d<-data.frame(x=rnorm(n),z=rnorm(n),o=rnorm(n,sd=.1),w=runif(n,.7,1.3))
  d$z<-.6*d$x+.8*d$z
  d$y<-ordered(findInterval(.3*d$x-.25*d$z+d$o+rlogis(n),c(-2.2,.3,1.5))+1L)
  y<-as.integer(d$y);w<-d$w;x<-model.matrix(~x+z,d);k<-nlevels(d$y)-1L;p<-ncol(x)-1L
  all<-cbind(y=y,as.matrix(d[c('x','z')]));mass<-sum(w);center<-colSums(all*w)/mass
  m<-.vert_moments(n,mass,center,crossprod(sweep(all,2,center)*sqrt(w)))
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0);attr(m,'traffic')<-traffic;attr(m,'profiles')<-list()
  base<-list(moments=m,recipe=list(terms=terms(y~x+z+offset(o))),columns=lapply(colnames(all),function(name)list(name=name)),
    model='test',plan=list(session='test',n=n,levels=as.list(levels(d$y))))
  conns<-list(A='a',B='b')
  testthat::local_mocked_bindings(
    .dsvert_datasources=function(...)conns,.vert_protected_moments=function(...)base,.vert_request=function(...)list(),
    .vert_model_call=function(conns,data,model,action,request=list(),...) {
      if(action=='bands')return(setNames(rep(list(list(radius=as.list(rep(4,k)),predictor_error=as.list(rep(0,k)),design_radius=8)),length(conns)),names(conns)))
      if(action=='series')return(list(A=list(series=list())))
      list()
    },
    .vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
      if(kind=='constants') {
        value<-c(vapply(seq_len(k+1),function(j)sum(w*(y==j)),numeric(1)),drop(crossprod(x,w*(y<=k))),rep(0,length(conns)-1L),sum(w*(y<=k)*d$o))
        fe<-numeric()
      } else {
        eta<-drop(x%*%coefficients)+d$o;cuts<-unlist(approximation$cutpoints)
        v<-sapply(cuts,function(a)a-eta);q<-plogis(v)
        active<-sapply(seq_len(k),function(j)as.numeric(y==j|y==j+1))
        value<-switch(kind,
          gradient=unlist(lapply(seq_len(k),function(j)drop(crossprod(x,w*active[,j]*q[,j])))),
          `gradient-sum`=c(drop(crossprod(x[,-1],w*rowSums(active*q))),colSums(w*active*q)),
          objective=colSums(w*active*(pmax(v,0)+log1p(exp(-abs(v))))),
          information={
            curvature<-w*active*q*(1-q);h<-crossprod(x[,-1],x[,-1]*rowSums(curvature))
            c(unlist(lapply(seq_len(p),function(i)h[i,seq_len(i)])),unlist(lapply(seq_len(k),function(j)drop(crossprod(x,curvature[,j])))))
          })
        fun<-switch(kind,gradient='mean',`gradient-sum`='mean',objective='softplus',information='information')
        fe<-setNames(rep(0,k),paste0(fun,seq_len(k)))
      }
      list(value=value,error=rep(0,length(value)),function_error=fe,traffic=traffic,profiles=list())
    },.package='dsVertClient')
  for(owners in c(2L,3L)) {
  conns<-list(A='a',B='b',C='c')[seq_len(owners)]
  fit<-.vert_ordinal(y~x+z+offset(o),'D','w',NULL,NULL,list(),conns,'na.omit')
  ref<-withCallingHandlers(catalogue_polr_reference(y~x+z+offset(o),d,weights=w),warning=function(w) {
    if(grepl('non-integer #successes',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning')
  })
  expect_equal(coef(fit),coef(ref),tolerance=1e-8)
  expect_equal(fit$zeta,ref$zeta,tolerance=1e-8)
  expect_equal(fit$se,sqrt(diag(vcov(ref))),tolerance=1e-8)
  expect_equal(fit$deviance,ref$deviance,tolerance=1e-8)
  expect_equal(as.numeric(logLik(fit)),as.numeric(logLik(ref)),tolerance=1e-8)
  expect_equal(fit$df.residual,ref$df.residual,tolerance=1e-8)
  expect_equal(nobs(fit),nobs(ref),tolerance=1e-8)
  }
})
test_that('three-category null gradients follow from admitted moments', {
  set.seed(1182);n<-160L;x<-matrix(rnorm(n*4),n,4);y<-sample(1:3,n,TRUE)
  counts<-tabulate(y,3);linear<-drop(crossprod(cbind(1,x),y<=2));xy<-drop(crossprod(x,y))
  for(cuts in list(c(-.8,1.3),c(-2,-.4),c(.3,.4))) {
    q<-plogis(cuts);active<-sapply(1:2,function(j)y==j|y==j+1)
    slopes<-drop(crossprod(x,(y<=2)-drop(active%*%q)))
    r<-exp(-diff(cuts));cut<-colSums(active)*q-counts[1:2]+counts[2]*r/(1-r)*c(1,-1)
    expect_equal(unname(.vert_ordinal_null_gradient(colSums(x),xy,counts,linear,cuts)),unname(c(slopes,cut)),tolerance=1e-12)
  }
})
test_that('ordinal SE balls enclose cutpoint and predictor perturbations', {
  set.seed(1183);n<-160L;p<-2L;k<-3L;x<-matrix(rnorm(n*p),n,p);y<-sample(1:4,n,TRUE)
  counts<-tabulate(y,k+1L);b<-c(.2,-.1,-1,.2,1.3)
  information<-function(b) {
    h<-matrix(0,p+k,p+k);eta<-drop(x%*%b[1:p]);cuts<-b[p+1:k]
    for(j in 1:k) {
      q<-plogis(cuts[j]-eta);z<-cbind(-x,matrix(0,n,k));z[,p+j]<-1
      h<-h+crossprod(z*sqrt((y==j|y==j+1)*q*(1-q)))
    }
    for(j in 2:k) {
      gap<-cuts[j]-cuts[j-1];d<-numeric(p+k);d[p+j]<-1;d[p+j-1]<- -1
      h<-h+counts[j]*exp(-gap)/(-expm1(-gap))^2*tcrossprod(d)
    }
    h
  }
  h<-information(b);v<-solve(h);gap<-min(diff(b[p+1:k]));B<-max(sqrt(rowSums(x*x)))
  L<-max(sqrt(B*B+1),sqrt(2)*(1+exp(-gap/2))/(-expm1(-gap/2)))
  certificate<-.vert_ordinal_certificate(h,v,rep(1e-8,p+k),rep(1e-10,p+k),matrix(1e-10,p+k,p+k),L,gap)
  expect_true(certificate$valid)
  for(j in 1:50) {
    d<-rnorm(p+k);d<-d/sqrt(sum(d*d))*certificate$coef
    error<-max(abs(sqrt(diag(solve(information(b+d))))-sqrt(diag(v))))
    expect_lte(error,certificate$se)
  }
})
