source('tests/step1-fixture.R')
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);root<-args[4]
set.seed(20261228+n+p)
x<-matrix(rnorm(n*p),n,p);colnames(x)<-paste0('x',seq_len(p));b<-(-1)^seq_len(p)*.4/sqrt(p)
eta<-.2+drop(x%*%b)
y<-if(family=='poisson')rpois(n,exp(eta)) else rbinom(n,1,plogis(eta))
d<-data.frame(id=seq_len(n),y=y,x);left<-seq_len(ceiling(p/2));right<-setdiff(seq_len(p),left)
parts<-list(A=d[c('id','y',colnames(x)[left])],B=d[sample.int(n),c('id',colnames(x)[right])])
f<-step1_fixture(parts,root);a<-ds.vert.align('D',id='id',datasources=f$conns)
formula<-reformulate(colnames(x),response='y');reference<-glm(formula,data=d,family=family,control=glm.control(epsilon=1e-14))
reference_default<-glm(formula,data=d,family=family)
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3];fit<-ds.vert.glm(formula,'D',family=family,datasources=f$conns);seconds<-proc.time()[3]-start
row<-data.frame(n=n,p=p,owners=2,model=family,seconds=seconds,bytes=f$metrics$bytes,
 request_bytes=f$metrics$request_bytes,reply_bytes=f$metrics$reply_bytes,calls=f$metrics$calls,
 keys=fit$traffic$keys,inputs=fit$traffic$inputs,replies=fit$traffic$replies,relay_legs=fit$traffic$relay_legs,
 coefficient_error=max(abs(coef(fit)-coef(reference))),se_error=max(abs(fit$se-sqrt(diag(vcov(reference))))),
 deviance_relative_error=abs(fit$deviance-deviance(reference))/max(1,abs(deviance(reference))),
 default_R_coefficient_error=max(abs(coef(fit)-coef(reference_default))),
 default_R_se_error=max(abs(fit$se-sqrt(diag(vcov(reference_default))))),iterations=fit$iter,trials=fit$trials)
print(row);write.csv(row,file.path(root,'results.csv'),row.names=FALSE)
saveRDS(list(coefficients=coef(fit),se=fit$se,deviance=fit$deviance,reference=coef(reference),
 certificate=c(coef=fit$score.error,se=fit$se.error,deviance=fit$deviance.error),traffic=fit$traffic,profiles=fit$profiles),file.path(root,'result.rds'))
stopifnot(row$coefficient_error<1e-8,row$se_error<1e-8,row$deviance_relative_error<1e-8)
f$cleanup();cat('PASS: protected iterative benchmark\n')
