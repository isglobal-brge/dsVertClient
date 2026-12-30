# Three-owner NB/ordinal: a pass at the independent R solution before a fit.
# Rscript tests/catalogue-row3-count.R FAMILY N P OUTPUT_DIRECTORY [pass|fit]
args<-commandArgs(TRUE);family<-args[1];n<-as.integer(args[2]);p<-as.integer(args[3]);root<-args[4]
mode<-if(length(args)>4L)args[5] else 'pass'
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R');source('tests/catalogue-reference.R');ns<-asNamespace('dsVertClient')
set.seed(20261500+n+p)
x<-matrix(rnorm(n*p),n,p)%*%chol(.45^abs(outer(seq_len(p),seq_len(p),'-')))
colnames(x)<-paste0('x',seq_len(p));d<-data.frame(id=seq_len(n),x)
e<-.2+drop(x%*%rep(c(.3,-.25),length.out=p))
d$y<-if(family=='nb')rnbinom(n,mu=exp(e),size=2) else ordered(findInterval(e+rlogis(n),c(-.7,.9))+1L)
formula<-reformulate(colnames(x),'y')
ref<-if(family=='nb')catalogue_nb_reference(formula,d) else catalogue_polr_reference(formula,d)
owners<-setNames(lapply(1:3,function(j)c('id',if(j==1)'y',colnames(x)[seq_len(p)%%3L==j-1L])),c('A','B','C'))
f<-step1_fixture(lapply(owners,function(cols)d[sample.int(n),cols,drop=FALSE]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns));t0<-proc.time()[3]
f$metrics$bytes<-f$metrics$calls<-0
checkpoint<- -Inf;phase<-'setup'
f$metrics$observe<-function(...) {
  now<-proc.time()[3]
  if(now-checkpoint>=10) {
    checkpoint<<-now
    write.csv(data.frame(family=family,mode=mode,n=n,p=p,phase=phase,seconds=now-t0,bytes=f$metrics$bytes,calls=f$metrics$calls),file.path(root,'progress.csv'),row.names=FALSE)
  }
}
if(mode=='fit') {
  phase<-'fit'
  original_pass<-ns$.vert_score_pass;pass_log<-list()
  testthat::local_mocked_bindings(.vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
    phase<<-kind;started<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls
    point<-list(coefficients=coefficients,kind=kind,theta=approximation$theta,cutpoints=approximation$cutpoints)
    saveRDS(point,file.path(root,'last-parameters.rds'))
    saveRDS(point,file.path(root,sprintf('point-%03d.rds',length(pass_log)+1L)))
    z<-original_pass(base,coefficients,kind,data,conns,fraction,approximation)
    saveRDS(list(coefficients=coefficients,approximation=approximation,pass=z),file.path(root,paste0('last-',kind,'.rds')))
    pass_log[[length(pass_log)+1L]]<<-data.frame(kind=kind,seconds=proc.time()[3]-started,
      preparation=if(is.null(z$preparation_seconds))NA_real_ else z$preparation_seconds,
      tolerance=if(is.null(approximation$tolerance))NA_real_ else approximation$tolerance,
      bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls)
    write.csv(do.call(rbind,pass_log),file.path(root,'pass-costs.csv'),row.names=FALSE)
    z
  },.package='dsVertClient',.env=globalenv())
  fit<-if(family=='nb')ds.vert.glm.nb(formula,'D',datasources=f$conns) else ds.vert.polr(formula,'D',datasources=f$conns)
  errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),
    deviance=abs(fit$deviance-ref$deviance)/max(1,abs(ref$deviance)),loglik=abs(as.numeric(logLik(fit))-as.numeric(logLik(ref)))/max(1,abs(as.numeric(logLik(ref)))))
  if(family=='nb')errors<-c(errors,theta=abs(fit$theta-ref$theta),theta_se=abs(fit$SE.theta-ref$SE.theta))
  else errors<-c(errors,cutpoints=max(abs(fit$zeta-ref$zeta)))
  result<-data.frame(family=family,n=n,p=p,seconds=proc.time()[3]-t0,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors),
    coefficient_bound=fit$score.error,se_bound=fit$se.error)
  saveRDS(list(fit=fit,reference=ref),file.path(root,'fit.rds'));print(result)
  write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
  stopifnot(all(errors<=1e-8),fit$score.error<=1e-8,fit$se.error<=1e-8)
  stopifnot(errors['coef']<=fit$score.error,errors['se']<=fit$se.error,
    abs(fit$deviance-ref$deviance)<=fit$deviance.error)
  if(family=='nb')stopifnot(fit$theta.error<=1e-8,fit$theta.se.error<=1e-8,
    errors['theta']<=fit$theta.error,errors['theta_se']<=fit$theta.se.error)
  else stopifnot(errors['cutpoints']<=fit$score.error)
} else {
  base<-ns$.vert_protected_moments(formula,'D',f$conns,NULL,fraction=52L,
    family=if(family=='nb')'negative.binomial' else 'ordinal',mode='score-gram',retain=TRUE,na.action='na.omit')
  beta<-if(family=='nb')unname(coef(ref)) else c(0,unname(coef(ref)))
  X<-cbind(1,x);eta<-drop(X%*%beta);y<-as.numeric(d$y);P<-ncol(X)
  pack<-function(h)unlist(lapply(seq_len(nrow(h)),function(i)h[i,seq_len(i)]))
  result<-list();passes<-list()
  for(kind in if(mode=='gradient-sum')'gradient-sum' else if(family=='nb')c('score','information') else c('constants','gradient','objective','information')) {
    phase<-kind;start<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls
    args<-list(coefficients=as.list(beta));approx<-NULL
    if(kind!='constants') {
      if(family=='nb')args$theta<-ref$theta else args$cutpoints<-as.list(ref$zeta)
      bands<-ns$.vert_model_call(f$conns,'D',base$model,'bands',args)
      radius<-if(family=='nb')lapply(bands,`[[`,'radius') else lapply(seq_along(ref$zeta),function(j)lapply(bands,function(b)b$radius[[j]]))
      tolerance<-1e-11
      args<-c(args,list(kind=kind,radius=radius,tolerance=tolerance))
      series<-ns$.vert_model_call(f$conns[1],'D',base$model,'series',args)[[1]]$series
      approx<-c(args[setdiff(names(args),c('coefficients','kind'))],list(series=series))
    }
    z<-ns$.vert_score_pass(base,beta,kind,'D',f$conns,52L,approx)
    if(family=='nb') {
      theta<-ref$theta;q<-plogis(eta-log(theta));sp<-log1p(exp(eta)/theta)
      exact<-if(kind=='score')c(sum((y+theta)*sp),drop(crossprod(X,(y+theta)*q)),sum(sp),sum((y+theta)*q),
        sum(lgamma(y+theta)-lgamma(theta)-lgamma(y+1)),sum(digamma(theta)-digamma(y+theta)),0,0,
        sum((y+theta)*log1p(y/theta)-ifelse(y==0,0,y*log(y/theta))-lgamma(y+theta)+lgamma(theta)+lgamma(y+1))) else
        c(pack(crossprod(X,X*((y+theta)*q*(1-q)))),pack(crossprod(X,X*q)),drop(crossprod(X,q)),
          drop(crossprod(X,(y+theta)*q*(1-q))),sum((y+theta)*q*(1-q)),sum(q),sum(trigamma(theta)-trigamma(y+theta)))
      bound<-z$error+if(kind=='score')c(sum(y+theta)*z$function_error['softplus'],colSums(abs(X)*(y+theta))*z$function_error['mean'],
        n*z$function_error['softplus'],sum(y+theta)*z$function_error['mean'],rep(0,5)) else
        c(pack(crossprod(abs(X),abs(X)*(y+theta)))*z$function_error['information'],pack(crossprod(abs(X)))*z$function_error['mean'],
          colSums(abs(X))*z$function_error['mean'],colSums(abs(X)*(y+theta))*z$function_error['information'],
          sum(y+theta)*z$function_error['information'],n*z$function_error['mean'],0)
    } else {
      k<-length(ref$zeta);active<-sapply(seq_len(k),function(j)as.numeric(y==j|y==j+1L));v<-sapply(ref$zeta,function(a)a-eta);q<-plogis(v)
      exact<-switch(kind,
        constants=c(tabulate(y,k+1L),drop(crossprod(X,as.numeric(y<=k))),rep(0,3)),
        gradient=unlist(lapply(seq_len(k),function(j)drop(crossprod(X,active[,j]*q[,j])))),
        `gradient-sum`=c(drop(crossprod(x,rowSums(active*q))),colSums(active*q)),
        objective=colSums(active*(pmax(v,0)+log1p(exp(-abs(v))))),
        information=c(pack(crossprod(x,x*rowSums(active*q*(1-q)))),unlist(lapply(seq_len(k),function(j)drop(crossprod(X,active[,j]*q[,j]*(1-q[,j])))))))
      mass<-switch(kind,constants=0,gradient=rep(colSums(abs(X)),k),`gradient-sum`=c(2*colSums(abs(x)),rep(n,k)),objective=rep(n,k),
        information=c(2*pack(crossprod(abs(x))),rep(colSums(abs(X)),k)))
      bound<-z$error+mass*if(length(z$function_error))max(z$function_error) else 0
    }
    result[[kind]]<-data.frame(kind=kind,seconds=proc.time()[3]-start,preparation=z$preparation_seconds,
      bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls,error=max(abs(z$value-exact)),bound=max(bound),within=all(abs(z$value-exact)<=bound))
    passes[[kind]]<-list(pass=z,reference=exact,bound=bound);print(result[[kind]])
    saveRDS(passes,file.path(root,'passes.rds'))
    write.csv(do.call(rbind,result),file.path(root,'result.csv'),row.names=FALSE)
    stopifnot(all(abs(z$value-exact)<=bound),max(abs(z$value-exact))<=1e-8)
  }
}
f$cleanup();cat('PASS: three-owner',family,mode,'\n')
