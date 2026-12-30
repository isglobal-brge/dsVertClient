# Three-owner joint admission against plain R. Rscript tests/multi-owner-admission.R CASE N OUTPUT_DIRECTORY
# CASE: gaussian or poisson (subsets, missing values and zero weights at the owners), refused (a level below
# nfilter.tab inside the joint cohort only), forged (a client changes a masked count before relaying it).
args<-commandArgs(TRUE);case<-args[1];n<-as.integer(args[2]);root<-args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261230+n)
p<-5L;x<-matrix(rnorm(n*p),n,p)%*%chol(.5^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
d$g<-factor(sample(c('a','b','c'),n,replace=TRUE));d$o<-rnorm(n,sd=.1);d$w<-runif(n,.5,2);d$w[c(4,9)]<-0
eta<-.2+drop(x%*%c(.5,-.4,.3,0,.2))
d$y<-eta+c(a=0,b=.4,c=-.3)[as.character(d$g)]+rnorm(n);d$count<-rpois(n,exp(eta-.3+d$o))
# A level of five people at C, three of whom miss x2 at B: two remain in the joint cohort.
d$r<-factor(ifelse(seq_len(n)%in%11:15,'z',sample(c('u','v'),n,replace=TRUE)));d$x2[11:13]<-NA
# Missing values at every owner, besides the subset and the zero weights.
d$x1[sample(16:n,8)]<-NA;d$x2[sample(16:n,8)]<-NA;d$x3[sample(16:n,8)]<-NA;d$y[sample(16:n,4)]<-NA
owners<-list(A=c('id','y','count','x1','x4','w'),B=c('id','x2','x5','o','g'),C=c('id','x3','r'))
f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
tight<-glm.control(epsilon=1e-15,maxit=200);subset<-'x1> -2 & x2<2 & x3> -1.5';errors<-c();start<-proc.time()[3]
keep<-with(d,x1> -2&x2<2&x3> -1.5)
exact_se<-function(g){x<-model.matrix(g);mu<-fitted(g);v<-switch(g$family$family,poisson=mu,gaussian=NULL)
  if(is.null(v))return(sqrt(diag(vcov(g))));sqrt(diag(solve(crossprod(x*sqrt(g$prior.weights*v)))))}
compare_glm<-function(fit,ref,tag) {
  errors[paste0(tag,'_coef')]<<-max(abs(coef(fit)-coef(ref)))
  errors[paste0(tag,'_se')]<<-max(abs(fit$se-exact_se(ref)))
  errors[paste0(tag,'_deviance')]<<-abs(fit$deviance-deviance(ref))/max(1,deviance(ref))
  errors[paste0(tag,'_nobs')]<<-abs(nobs(fit)-nobs(ref))
}
if(case=='gaussian') {
  form<-y~x1+x2+x3+x4+x5+g
  fit<-ds.vert.glm(form,'D',weights='w',subset=subset,datasources=f$conns)
  ref<-glm(form,gaussian,d,weights=w,subset=keep,control=tight)
  compare_glm(fit,ref,'gaussian');print(fit$stage)
}
if(case=='poisson') {
  form<-count~x1+x2+x3+x4+x5+offset(o)
  fit<-ds.vert.glm(form,'D',family='poisson',weights='w',subset=subset,datasources=f$conns)
  ref<-glm(form,poisson,d,weights=w,subset=keep,control=tight)
  compare_glm(fit,ref,'poisson')
}
if(case=='refused') {
  # Five people at C, so the local level check passes; two inside the joint cohort.
  stopifnot(sum(d$r=='z')==5L,sum(d$r=='z'&complete.cases(d[c('x1','x2','x3','y')]))==2L)
  message<-tryCatch({ds.vert.glm(y~x1+x2+x3+r,'D',datasources=f$conns);''},error=conditionMessage)
  print(message);errors['refused']<-as.numeric(!grepl('Joint model refused: nfilter.tab',message,fixed=TRUE))
  # The same model without the rare level is admitted and matches R.
  fit<-ds.vert.glm(y~x1+x2+x3,'D',subset='x3> -1.5',datasources=f$conns)
  ref<-glm(y~x1+x2+x3,gaussian,d,subset=x3> -1.5,control=tight);compare_glm(fit,ref,'admitted')
}
if(case=='forged') {
  # The client adds one to the first masked count before relaying it to the key holders.
  original<-dsVertClient:::.vert_open_chain
  testthat::local_mocked_bindings(.vert_open_chain=function(profile,left,shares,alphas,masked=FALSE) {
    out<-original(profile,left,shares,alphas,masked)
    if(masked)out[[1]][[1]]<-(out[[1]][[1]]+1)%%as.numeric(profile$t[[1]])
    out
  },.package='dsVertClient',.env=globalenv())
  message<-tryCatch({ds.vert.glm(y~x1+x2+x3,'D',subset=subset,datasources=f$conns);''},error=conditionMessage)
  print(message);errors['forged']<-as.numeric(!grepl('Admission verification failed',message,fixed=TRUE))
}
elapsed<-proc.time()[3]-start
result<-data.frame(case=paste('three-owner admission',case),n=n,p=p,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(length(errors)>0,all(errors<=1e-8));f$cleanup();cat('PASS: three-owner admission',case,'\n')
