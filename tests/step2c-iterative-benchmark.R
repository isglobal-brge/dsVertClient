source('tests/step1-fixture.R')
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);root<-args[4];owners<-if(length(args)>4L)as.integer(args[5]) else 2L
source('tests/step2k-logistic-fixture.R')
correlated<-identical(Sys.getenv('DSVERT_LOGISTIC_FIXTURE'),'correlated')
if(correlated&&family!='binomial')stop('The correlated fixture is logistic only')
fixture<-step2k_logistic_fixture(n,p,correlated)
x<-fixture$x;y<-fixture$y;left<-fixture$left;right<-fixture$right
if(family=='poisson') {
 set.seed(20261228+n+p);x<-matrix(rnorm(n*p),n,p);colnames(x)<-paste0('x',seq_len(p))
 y<-rpois(n,exp(.2+drop(x%*%((-1)^seq_len(p)*.4/sqrt(p)))))
}
d<-data.frame(id=seq_len(n),y=y,x)
parts<-list(A=d[c('id','y',colnames(x)[left])],B=d[sample.int(n),c('id',colnames(x)[right])])
if(owners!=2L)parts<-setNames(lapply(seq_len(owners),function(k) {
 columns<-colnames(x)[(seq_len(p)-1L)%%owners==k-1L]
 d[sample.int(n),c('id',if(k==1L)'y',columns),drop=FALSE]
}),LETTERS[seq_len(owners)])
f<-step1_fixture(parts,root);a<-ds.vert.align('D',id='id',datasources=f$conns)
formula<-reformulate(colnames(x),response='y')
reference_fit<-glm(formula,data=d,family=family,control=glm.control(epsilon=1e-14))
reference_default_fit<-glm(formula,data=d,family=family)
reference<-list(coefficients=coef(reference_fit),se=sqrt(diag(vcov(reference_fit))),deviance=deviance(reference_fit))
reference_default<-list(coefficients=coef(reference_default_fit),se=sqrt(diag(vcov(reference_default_fit))))
# Keep only the reference statistics needed below. Owner data remains in DSLite;
# pooled simulation data and two full plaintext GLM objects are not part of a fit.
rm(reference_fit,reference_default_fit,fixture,x,y,d,left,right,parts)
invisible(gc())
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
accounting<-NULL
if(Sys.getenv('DSVERT_ACCOUNTING')=='1') {
 source('tests/step2f-accounting.R')
 accounting<-step2f_accounting(f,root)
}
if(Sys.getenv('DSVERT_PROFILE')=='1')Rprof(file.path(root,'profile.out'),interval=.01)
error<-NULL
start<-proc.time()[3];fit<-tryCatch(ds.vert.glm(formula,'D',family=family,datasources=f$conns),error=function(e){error<<-conditionMessage(e);NULL});seconds<-proc.time()[3]-start
if(!is.null(accounting))accounting$finish(seconds)
if(Sys.getenv('DSVERT_PROFILE')=='1') {
 Rprof(NULL);pr<-summaryRprof(file.path(root,'profile.out'))
 write.csv(pr$by.total,file.path(root,'profile-total.csv'));write.csv(pr$by.self,file.path(root,'profile-self.csv'))
}
if(is.null(fit)) {
 write.csv(data.frame(n=n,p=p,owners=owners,model=family,seconds=seconds,bytes=f$metrics$bytes,
  calls=f$metrics$calls,status='failed',error=error),file.path(root,'failure.csv'),row.names=FALSE)
 f$cleanup();stop(error,call.=FALSE)
}
row<-data.frame(n=n,p=p,owners=owners,model=family,seconds=seconds,bytes=f$metrics$bytes,
 request_bytes=f$metrics$request_bytes,reply_bytes=f$metrics$reply_bytes,calls=f$metrics$calls,
 keys=fit$traffic$keys,inputs=fit$traffic$inputs,replies=fit$traffic$replies,relay_legs=fit$traffic$relay_legs,
 coefficient_error=max(abs(coef(fit)-reference$coefficients)),se_error=max(abs(fit$se-reference$se)),
 deviance_relative_error=abs(fit$deviance-reference$deviance)/max(1,abs(reference$deviance)),
 default_R_coefficient_error=max(abs(coef(fit)-reference_default$coefficients)),
 default_R_se_error=max(abs(fit$se-reference_default$se)),iterations=fit$iter,trials=fit$trials,score_evaluations=fit$score.evaluations,information_passes=fit$information.passes)
print(row);write.csv(row,file.path(root,'results.csv'),row.names=FALSE)
saveRDS(list(coefficients=coef(fit),se=fit$se,deviance=fit$deviance,reference=reference$coefficients,
 certificate=c(coef=fit$score.error,se=fit$se.error,deviance=fit$deviance.error),traffic=fit$traffic,profiles=fit$profiles),file.path(root,'result.rds'))
stopifnot(row$coefficient_error<1e-8,row$se_error<1e-8,row$deviance_relative_error<1e-8)
f$cleanup();cat('PASS: protected iterative benchmark\n')
