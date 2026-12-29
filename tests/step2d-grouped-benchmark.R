source("tests/step1-fixture.R")
source("tests/step2d-reference.R")
args<-commandArgs(TRUE);kind<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);owners<-as.integer(args[4]);root<-args[5]
stopifnot(kind%in%c("lmer","mi"))
set.seed(n+p+202629)
x<-matrix(rnorm(n*p),n,p,dimnames=list(NULL,paste0("x",seq_len(p))))
g<-factor(rep(seq_len(5),length.out=n))
d<-data.frame(id=seq_len(n),y=.5+drop(x%*%((-1)^seq_len(p)/sqrt(p)))+rnorm(n),x)
if(kind=="lmer") {d$g<-g;d$y<-d$y+rnorm(5)[g]}
if(kind=="mi")d$x1[seq_len(n%/%10L)]<-NA_real_
parts<-setNames(lapply(seq_len(owners),function(k) {
 columns<-colnames(x)[(seq_len(p)-1L)%%owners==k-1L]
 d[sample.int(n),c("id",if(k==1L)c("y",if(kind=="lmer")"g"),columns),drop=FALSE]
}),LETTERS[seq_len(owners)])
f<-step1_fixture(parts,file.path(root,"services"))
alignment<-ds.vert.align("D",id="id",datasources=f$conns)
formula<-reformulate(colnames(x),response="y")
if(kind=="mi") {
 order<-get("D_aligned",envir=f$server$getSession(f$conns$A@sid))$id
 pooled<-d[match(order,d$id),];vars<-setdiff(intersect(all.vars(formula),names(parts$A)),"x1")
 refs<-lapply(1:2,function(j) {
  z<-pooled;miss<-is.na(z$x1);X<-cbind(1,as.matrix(z[vars]));q<-ncol(X)
  precision<-crossprod(X[!miss,,drop=FALSE])+diag(c(0,rep(1,q-1)))
  covariance<-solve(precision);b<-drop(covariance%*%crossprod(X[!miss,,drop=FALSE],z$x1[!miss]))
  v<-sum((z$x1[!miss]-drop(X[!miss,,drop=FALSE]%*%b))^2)/(sum(!miss)-q)
  set.seed(41L+j);draw<-b+drop(t(chol(v*covariance+diag(1e-12,q)))%*%rnorm(q))
  z$x1[miss]<-drop(X[miss,,drop=FALSE]%*%draw)+sqrt(v)*rnorm(sum(miss))
  fit<-glm(formula,data=z);list(coefficients=coef(fit),covariance=vcov(fit))
 })
 bs<-do.call(cbind,lapply(refs,`[[`,"coefficients"));W<-Reduce(`+`,lapply(refs,`[[`,"covariance"))/2
 reference<-list(coefficients=rowMeans(bs),se=sqrt(diag(W+1.5*stats::cov(t(bs)))))
 rm(pooled,refs,bs,W,parts,x);gc()
} else {
 formula<-update.formula(formula,.~.+(1|g))
 refs<-lapply(c(TRUE,FALSE),function(reml) {
  r<-reference_intercept(formula,d,REML=reml)
  list(coefficients=lme4::fixef(r),se=sqrt(diag(as.matrix(vcov(r)))),logLik=as.numeric(logLik(r)))
 })
 rm(parts,x);gc()
}
metrics<-f$metrics;rows<-list()
record<-function(name,elapsed,fit,ref) {
 se<-if(kind=="mi")fit$std_errors else fit$se
 error<-c(max(abs(fit$coefficients-ref$coefficients)),max(abs(se-ref$se)),
   if(kind=="mi")NA_real_ else abs(as.numeric(logLik(fit))-ref$logLik)/max(1,abs(ref$logLik)))
 passed<-all(error[1:2]<1e-8)&&(is.na(error[3])||error[3]<1e-8)
 tr<-fit$traffic
 rows[[length(rows)+1L]]<<-data.frame(n=n,p=p,owners=owners,model=name,seconds=elapsed,
  bytes=metrics$bytes,request_bytes=metrics$request_bytes,reply_bytes=metrics$reply_bytes,calls=metrics$calls,
  keys=tr$keys,inputs=tr$inputs,replies=tr$replies,relay_legs=tr$relay_legs,
  coefficient_error=error[1],se_error=error[2],deviance_relative_error=error[3],numerical_pass=passed)
 write.csv(do.call(rbind,rows),file.path(root,"results.csv"),row.names=FALSE)
 if(!passed) {
   print(error)
   saveRDS(list(fit=fit,reference=ref,errors=error),file.path(root,paste0(name,"-failed.rds")))
   stop("Protected/reference parity failed; diagnostics saved",call.=FALSE)
 }
}
reset<-function(){metrics$bytes<-0;metrics$calls<-0;metrics$request_bytes<-0;metrics$reply_bytes<-0}
if(kind=="mi") {
 reset();start<-proc.time()[3];fit<-ds.vert.mi(formula,"D",impute_columns="x1",m=2,seed=41L,datasources=f$conns)
 record("mi_m2",proc.time()[3]-start,fit,reference)
} else for(i in 1:2) {
 reml<-i==1;reset();start<-proc.time()[3];fit<-ds.vert.lmer(formula,"D",REML=reml,datasources=f$conns)
 record(if(reml)"lmer_REML" else "lmer_ML_cached",proc.time()[3]-start,fit,refs[[i]])
}
print(do.call(rbind,rows));f$cleanup()
