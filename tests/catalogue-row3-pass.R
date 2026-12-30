# One three-owner pass at R's coefficients, with its complete numerical bound.
# Rscript tests/catalogue-row3-pass.R N OUTPUT_DIRECTORY TOLERANCE [score|gradient|information] [P] [FRACTION]
args<-commandArgs(TRUE);n<-as.integer(args[1]);root<-args[2];budget<-as.numeric(args[3]);kind<-if(length(args)>3L)args[4] else 'score'
p<-if(length(args)>4L)as.integer(args[5]) else 5L;fraction<-if(length(args)>5L)as.integer(args[6]) else 48L
stopifnot(p>=5L,n>p)
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261300+n)
x<-matrix(rnorm(n*p),n,p)%*%chol(.5^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
eta<-.2+drop(x%*%c(.5,-.4,.3,0,.2,rep(0,p-5L)));d$bin<-rbinom(n,1,plogis(eta-.2))
owners<-setNames(lapply(1:3,function(j)c('id',if(j==1L)'bin',paste0('x',seq.int(j,p,by=3L)))),c('A','B','C'))
f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),root)
started<-proc.time()[3]
phase<-'setup';checkpoint<- -Inf
f$metrics$observe<-function(...) {
  now<-proc.time()[3]
  if(now-checkpoint>=10) {
    checkpoint<<-now
    write.csv(data.frame(n=n,p=p,kind=kind,phase=phase,seconds=now-started,
      bytes=f$metrics$bytes,calls=f$metrics$calls),file.path(root,'progress.csv'),row.names=FALSE)
  }
}
invisible(ds.vert.align('D',id='id',datasources=f$conns))
form<-reformulate(paste0('x',seq_len(p)),'bin');ref<-glm(form,binomial,d);beta<-coef(ref)
ns<-asNamespace('dsVertClient')
base<-ns$.vert_protected_moments(form,'D',f$conns,NULL,fraction=40L,family='binomial',mode='score-gram',retain=TRUE,na.action='na.omit')
bands<-ns$.vert_model_call(f$conns,'D',base$model,'bands',list(coefficients=as.list(unname(beta))))
radius<-vapply(bands,`[[`,numeric(1),'radius');print(radius)
series<-ns$.vert_model_call(f$conns[1],'D',base$model,'series',list(coefficients=as.list(unname(beta)),kind=kind,radius=as.list(radius),tolerance=budget))[[1]]$series
approx<-list(radius=as.list(radius),tolerance=budget,series=series)
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
t0<-proc.time()[3];phase<-'pass';checkpoint<- -Inf
z<-ns$.vert_row3_score_pass(base,unname(beta),kind,'D',f$conns,fraction,approx)
elapsed<-proc.time()[3]-t0
X<-model.matrix(ref);e<-drop(X%*%beta);mu<-plogis(e)
exact<-if(kind=='information'){h<-crossprod(X*sqrt(mu*(1-mu)));h[lower.tri(h,TRUE)][order(row(h)[lower.tri(h,TRUE)])]} else if(kind=='gradient')drop(crossprod(X,mu)) else c(sum(log1p(exp(e))),drop(crossprod(X,mu)))
mass<-if(kind=='information') {
  h<-crossprod(abs(X));unlist(lapply(seq_len(ncol(X)),function(i)h[i,seq_len(i)]))*z$function_error['information']
} else if(kind=='gradient')colSums(abs(X))*z$function_error['mean'] else c(n*z$function_error['softplus'],colSums(abs(X))*z$function_error['mean'])
bound<-z$error+mass
pr<-z$profiles[[length(z$profiles)]]
result<-data.frame(n=n,p=p,kind=kind,fraction=fraction,setup_seconds=t0-started,seconds=elapsed,
  preparation_seconds=z$preparation_seconds,
  bytes=f$metrics$bytes,calls=f$metrics$calls,ring=pr$n,lanes=length(pr$t),
  maximum_error=max(abs(z$value-exact)),maximum_bound=max(bound),within_bound=all(abs(z$value-exact)<=bound))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
saveRDS(list(result=result,values=z$value,reference=exact,bound=bound,profiles=z$profiles,traffic=z$traffic),file.path(root,'pass.rds'))
print(result);print(z$traffic)
f$cleanup();stopifnot(result$within_bound);cat('PASS: three-owner protected row within its bound\n')
