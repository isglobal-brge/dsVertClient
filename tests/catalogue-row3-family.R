# Three-owner one-pass checks at R's solution: score and information totals
# against exact values, each inside its certified bound (quantization plus
# per-row approximation error times sum |column product|). No fit.
# Rscript tests/catalogue-row3-family.R FAMILY 200 OUTPUT_DIRECTORY [passes]   (FAMILY: lasso, ipw)
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);root<-args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R');ns<-asNamespace('dsVertClient')
set.seed(20261400+n)
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),x3=rnorm(n))
d$bin<-rbinom(n,1,plogis(.1+.6*d$x1-.4*d$x2));d$y<-1+.5*d$bin+.3*d$x1+rnorm(n)
f<-step1_fixture(list(A=d[sample.int(n),c('id','bin','x1')],B=d[sample.int(n),c('id','x2')],C=d[sample.int(n),c('id','x3','y')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
form<-bin~x1+x2;X<-cbind(1,d$x1,d$x2)
beta<-switch(family,
  lasso=drop(as.matrix(coef(glmnet::glmnet(X[,-1],d$bin,family='binomial',lambda=.02,control=list(thresh=1e-20,maxit=1e7))))),
  ipw=coef(glm(form,binomial,d,control=glm.control(epsilon=1e-15))),
  stop('Unknown family'))
base<-ns$.vert_protected_moments(form,'D',f$conns,NULL,fraction=48L,family='binomial',mode='score-gram',retain=TRUE,na.action='na.omit')
pass<-function(kind,tolerance) {
  started<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls
  bands<-ns$.vert_model_call(f$conns,'D',base$model,'bands',list(coefficients=as.list(unname(beta))))
  radius<-vapply(bands,`[[`,numeric(1),'radius')
  series<-ns$.vert_model_call(f$conns[1],'D',base$model,'series',list(coefficients=as.list(unname(beta)),kind=kind,radius=as.list(radius),tolerance=tolerance))[[1]]$series
  z<-ns$.vert_row3_score_pass(base,unname(beta),kind,'D',f$conns,48L,list(radius=as.list(radius),tolerance=tolerance,series=series))
  z$measurement<-c(seconds=proc.time()[3]-started,bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls);z
}
t0<-proc.time()[3];e<-drop(X%*%beta);mu<-plogis(e)
score<-pass('score',1e-11)
exact<-c(sum(log1p(exp(e))),drop(crossprod(X,mu)))
weight<-c(n,colSums(abs(X)))
bound<-score$error+weight*c(score$function_error['softplus'],rep(score$function_error['mean'],ncol(X)))
info<-pass('information',2e-9)
pairs<-unlist(lapply(1:3,function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
iexact<-vapply(pairs,function(ij)sum(mu*(1-mu)*X[,ij[1]]*X[,ij[2]]),numeric(1))
print(rbind(value=info$value,exact=iexact));ibound<-info$error+info$function_error['information']*vapply(pairs,function(ij)sum(abs(X[,ij[1]]*X[,ij[2]])),numeric(1))
result<-rbind(score=c(max_error=max(abs(score$value-exact)),within=all(abs(score$value-exact)<=bound),max_bound=max(bound)),
  information=c(max(abs(info$value-iexact)),all(abs(info$value-iexact)<=ibound),max(ibound)))
print(result);cat('seconds',proc.time()[3]-t0,'\n')
write.csv(result,file.path(root,'result.csv'))
saveRDS(list(score=score,information=info,score_exact=exact,information_exact=iexact,
  score_bound=bound,information_bound=ibound),file.path(root,'passes.rds'))
print(rbind(score=score$measurement,information=info$measurement))
if(family=='ipw'&&!(length(args)>3L&&args[4]=='passes')) {
  # The weighted outcome from three-owner chain products with the propensity
  # weights formed at the owners (ATE), against R's weighted least squares.
  ipw<-list(formula=form,coefficients=setNames(unname(beta),c('(Intercept)','x1','x2')),estimand='ATE',radius=0)
  mo<-ns$.vert_protected_moments(y~bin,'D',f$conns,NULL,fraction=52L,mode='gram',ipw=ipw)$moments
  raw<-mo$scatter+mo$mass*outer(mo$center,mo$center);G<-rbind(c(mo$mass,mo$mass*mo$center['bin']),c(mo$mass*mo$center['bin'],raw['bin','bin']))
  b<-solve(G,c(mo$mass*mo$center['y'],raw['bin','y']));w<-ifelse(d$bin==1,1/mu,1/(1-mu))
  ref<-coef(lm(y~bin,d,weights=w))
  result<-rbind(result,outcome=c(max(abs(b-ref)),max(abs(b-ref))<=1e-8,abs(mo$mass-sum(w))))
  print(result)
}
write.csv(result,file.path(root,'result.csv'))
stopifnot(all(result[,2]==1),all(result[1:2,3]<=1e-6*n));f$cleanup();cat('PASS: three-owner',family,'pass at the R solution\n')
