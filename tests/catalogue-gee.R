# Installed Gaussian GEE across owners compared with geepack::geeglm.
# Rscript tests/catalogue-gee.R 500 20 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);n<-as.integer(args[1]);C<-as.integer(args[2]);root<-args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261236+n+C)
cl<-sample(rep(seq_len(C),length.out=n));u<-rnorm(C)[cl]
d<-data.frame(id=seq_len(n),cl=cl,x1=rnorm(n),x2=rnorm(n))
d$x2<-.5*d$x1+sqrt(.75)*d$x2;d$y<-1+.5*d$x1-.3*d$x2+u+rnorm(n)
f<-step1_fixture(list(A=d[c('id','cl','x1')],B=d[sample.int(n),c('id','y','x2')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
errors<-bounds<-c();start<-proc.time()[3]
r<-d[order(d$cl),]
for(corstr in c("independence","exchangeable")) {
  fit<-ds.vert.geeglm(y~x1+x2,data='D',id='cl',corstr=corstr,datasources=f$conns)
  ref<-geepack::geeglm(y~x1+x2,id=cl,data=r,corstr=corstr,control=geepack::geese.control(epsilon=1e-15,maxit=1000))
  errors[paste0(corstr,"_coef")]<-max(abs(coef(fit)-coef(ref)))
  errors[paste0(corstr,"_se")]<-max(abs(fit$se-sqrt(diag(vcov(ref)))))
  errors[paste0(corstr,"_scale")]<-abs(fit$geese$gamma-ref$geese$gamma)/ref$geese$gamma
  if(corstr=="exchangeable")errors["alpha"]<-abs(fit$geese$alpha-ref$geese$alpha)
  bounds[paste0(corstr,c("_bound_coef","_bound_se"))]<-c(fit$coef.error,fit$se.error)
}
elapsed<-proc.time()[3]-start
result<-data.frame(family="gee-gaussian",n=n,clusters=C,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors),t(bounds))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(all(errors<=1e-8));f$cleanup();cat('PASS: Gaussian GEE against geepack\n')
