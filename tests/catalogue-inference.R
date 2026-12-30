# Installed inference on released fits (anova, confint, Wald, contrasts) against plain R.
# Rscript tests/catalogue-inference.R 500 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);n<-as.integer(args[1]);root<-args[2]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261235+n)
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),x3=rnorm(n))
d$g<-factor(sample(c("a","b","c"),n,TRUE))
d$y<-1+.5*d$x1-.3*d$x2+.2*(d$g=="b")+rnorm(n);d$count<-rpois(n,exp(.2+.3*d$x1-.2*d$x3))
d$bin<-rbinom(n,1,plogis(-.2+.6*d$x1))
f<-step1_fixture(list(A=d[c('id','y','count','bin','x1','g')],B=d[sample.int(n),c('id','x2','x3')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
start<-proc.time()[3]
check<-function(name,a,b,tol=1e-8) {
  e<-max(abs(unlist(a)-unlist(b))/pmax(1,abs(unlist(b))),na.rm=TRUE);cat(sprintf("%-30s %.3g\n",name,e));if(!(e<=tol))stop(name," differs from R");e
}
errors<-c()
for(family in c("gaussian","poisson","binomial")) {
  response<-switch(family,gaussian="y",poisson="count",binomial="bin")
  small<-reformulate(c("x1"),response);large<-reformulate(c("x1","x2","x3","g"),response)
  f1<-ds.vert.glm(small,'D',family=family,datasources=f$conns);f2<-ds.vert.glm(large,'D',family=family,datasources=f$conns)
  tight<-glm.control(epsilon=1e-15,maxit=100)
  r1<-glm(small,family,d,control=tight);r2<-glm(large,family,d,control=tight)
  a<-anova(f1,f2);ra<-anova(r1,r2)
  errors[paste0(family,"_anova")]<-check(paste(family,"anova"),a[2,-1],ra[2,-1])
  errors[paste0(family,"_confint")]<-check(paste(family,"confint"),ds.vert.confint(f2),confint.default(r2))
  w<-ds.vert.wald(f2,c("x2","x3"));b<-coef(r2)[c("x2","x3")];v<-vcov(r2)[c("x2","x3"),c("x2","x3")]
  rw<-drop(t(b)%*%solve(v,b))
  errors[paste0(family,"_wald")]<-check(paste(family,"Wald"),c(w$statistic,w$p.value),c(rw,pchisq(rw,2,lower.tail=FALSE)))
  K<-rbind(`x2-x3`=c(0,0,1,-1,0,0),gb=c(0,0,0,0,1,0))
  ct<-ds.vert.contrast(f2,K);est<-drop(K%*%coef(r2));se<-sqrt(diag(K%*%vcov(r2)%*%t(K)))
  errors[paste0(family,"_contrast")]<-check(paste(family,"contrast"),ct$coefficients[,1:3],cbind(est,se,est/se))
}
elapsed<-proc.time()[3]-start
result<-data.frame(family="inference",n=n,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
f$cleanup();cat('PASS: inference on released fits\n')
