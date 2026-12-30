# Three-owner discrete-time survival: one pass of each kind at glm's solution on survSplit rows (no fit).
# Constants, score and information totals against exact values, each inside its certified bound, then
# the fit's certificate and the objective at that point.
# Rscript tests/catalogue-row3-survival.R 200 OUTPUT_DIRECTORY [breaks, e.g. 1 or .7,1.5]
args<-commandArgs(TRUE);n<-as.integer(args[1]);root<-args[2]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R');ns<-asNamespace('dsVertClient')
set.seed(20261500+n)
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),x3=rnorm(n),o=rnorm(n,sd=.1),w=sample(1:2,n,replace=TRUE))
failure<-rexp(n,exp(-.6+.3*d$x1-.25*d$x2+.2*d$x3+d$o));censor<-runif(n,.5,4)
d$time<-round(pmin(failure,censor),3);d$event<-as.numeric(failure<=censor);d$time[d$time<=0]<-.001
breaks<-if(length(args)>2L)as.numeric(strsplit(args[3],',',fixed=TRUE)[[1]]) else 1
f<-step1_fixture(list(A=d[sample.int(n),c('id','time','event','x1')],B=d[sample.int(n),c('id','x2','w')],C=d[sample.int(n),c('id','x3','o')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
Surv<-survival::Surv
pp<-survival::survSplit(Surv(time,event)~.,data=d,cut=breaks,episode='period');pp$period<-factor(pp$period)
ref<-glm(event~period+x1+x2+x3+offset(o),binomial,pp,weights=w,control=glm.control(epsilon=1e-15,maxit=200))
k<-nlevels(pp$period);cf<-coef(ref);slopes<-cf[c('x1','x2','x3')];alpha<-cf[1]+c(0,cf[paste0('period',2:k)])
b<-c(slopes,alpha);p<-3L;size<-p+1L
base<-ns$.vert_protected_moments(event~x1+x2+x3+offset(o),'D',f$conns,NULL,fraction=48L,family='survival',weights='w',
  mode='score-gram',retain=TRUE,na.action='na.omit',survival=list(time='time',breaks=breaks))
stopifnot(identical(as.integer(base$plan$periods),k))
row_bound<-0;tolerance<-1e-11;fraction<-48L
run<-function(b,kind) {
  coefficients<-c(0,b[seq_len(p)]);alpha<-b[p+seq_len(k)];approximation<-NULL
  if(kind!='constants') {
    args<-list(coefficients=as.list(unname(coefficients)),periods=as.list(unname(alpha)))
    bands<-ns$.vert_model_call(f$conns,'D',base$model,'bands',args)
    row_bound<<-sqrt(sum(vapply(bands,function(x)x$design_radius^2,numeric(1))))
    radius<-rep(list(lapply(bands,function(x)max(unlist(x$radius)))),k)
    tol<-tolerance
    series<-ns$.vert_model_call(f$conns[1],'D',base$model,'series',c(args,list(kind=kind,radius=radius,tolerance=tol)))[[1]]$series
    approximation<-list(periods=as.list(unname(alpha)),radius=radius,tolerance=tol,series=series)
  }
  z<-ns$.vert_score_pass(base,unname(coefficients),kind,'D',f$conns,fraction,approximation)
  if(kind!='constants')for(j in seq_len(k)) {
    error<-sum(vapply(bands,function(x)x$predictor_error[[j]],numeric(1)))
    for(fun in c('mean','information','softplus')){label<-paste0(fun,j);if(label%in%names(z$function_error))
      z$function_error[label]<-z$function_error[label]+if(fun=='softplus')error else error/4}
  }
  z
}
# Exact person-period quantities.
X<-cbind(1,d$x1,d$x2,d$x3);eta<-drop(X[,-1]%*%slopes)+d$o;period<-1L+findInterval(d$time,breaks,left.open=TRUE)
risk<-function(j)as.numeric(period>=j)*d$w;mu<-function(j)plogis(eta+alpha[j])
t0<-proc.time()[3];checks<-list();lap<-function(label)cat(sprintf('%s done at %.1f s\n',label,proc.time()[3]-t0))
check<-function(name,value,exact,bound){checks[[name]]<<-c(max_error=max(abs(value-exact)),within=all(abs(value-exact)<=bound),max_bound=max(bound))}
z<-run(b,'constants');events<-vapply(1:k,function(j)sum(d$w*(period==j&d$event==1)),numeric(1))
exact<-c(events,vapply(1:k,function(j)sum(risk(j)),numeric(1)),sum(period),drop(crossprod(X,d$w*d$event)),
  sum(d$w*d$event*0),sum(d$w*d$event*0),sum(d$w*d$event*d$o))
check('constants',z$value,exact,z$error);constants<-z;lap('constants')
linear<-z$value[2L*k+1L+seq_len(size)];linear_error<-z$error[2L*k+1L+seq_len(size)];mass_bound<-sum(z$value[k+seq_len(k)])+sum(z$error[k+seq_len(k)])
g<-run(b,'gradient');fm<-max(g$function_error[paste0('mean',1:k)])
exact<-c(vapply(1:k,function(j)sum(risk(j)*mu(j)),numeric(1)),drop(crossprod(X[,-1],Reduce(`+`,lapply(1:k,function(j)risk(j)*mu(j))))))
bound<-g$error+c(vapply(1:k,function(j)g$function_error[paste0('mean',j)]*sum(risk(j)),numeric(1)),fm*colSums(abs(X[,-1])*Reduce(`+`,lapply(1:k,risk))))
check('score',g$value,exact,bound);lap('score')
info<-run(b,'information');I<-function(j)risk(j)*mu(j)*(1-mu(j))
pairs<-unlist(lapply(2:size,function(i)lapply(2:i,function(j)c(i,j))),recursive=FALSE)
exact<-c(vapply(pairs,function(ij)sum(Reduce(`+`,lapply(1:k,I))*X[,ij[1]]*X[,ij[2]]),numeric(1)),unlist(lapply(1:k,function(j)drop(crossprod(X,I(j))))))
bound<-info$error+c(vapply(pairs,function(ij)sum(vapply(1:k,function(j)info$function_error[paste0('information',j)]*sum(abs(X[,ij[1]]*X[,ij[2]])*risk(j)),numeric(1))),numeric(1)),
  unlist(lapply(1:k,function(j)info$function_error[paste0('information',j)]*colSums(abs(X)*risk(j)))))
check('information',info$value,exact,bound);lap('information')
# The fit's certificate at glm's coefficients, assembled as ds.vert.survglm does.
m<-base$moments;predictors<-c('x1','x2','x3')
gram<-m$scatter[predictors,predictors]+m$mass*outer(m$center[predictors],m$center[predictors]);gram_bound<-diag(gram)
if(!is.null(attr(m,'raw.error')))gram_bound<-gram_bound+diag(attr(m,'raw.error')$second[predictors,predictors])
fb<-max(g$function_error)
gradient<-c(g$value[k+seq_len(p)]-linear[-1],g$value[seq_len(k)]-events)
gradient_error<-c(g$error[k+seq_len(p)]+linear_error[-1]+sqrt(k*mass_bound*gram_bound)*fb,g$error[seq_len(k)]+constants$error[seq_len(k)]+(constants$value[k+seq_len(k)]+constants$error[k+seq_len(k)])*fb)
dimension<-p+k;h<-he<-matrix(0,dimension,dimension);ib<-max(info$function_error);np<-length(pairs)
small<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
for(j in seq_along(small)){ij<-small[[j]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[j];he[ij[1],ij[2]]<-he[ij[2],ij[1]]<-info$error[j]+k*sqrt(prod(gram_bound[ij]))*ib}
iv<-matrix(info$value[np+seq_len(size*k)],size,k);ie<-matrix(info$error[np+seq_len(size*k)],size,k);rk<-constants$value[k+seq_len(k)]+constants$error[k+seq_len(k)]
h[seq_len(p),p+seq_len(k)]<-iv[-1,];h[p+seq_len(k),seq_len(p)]<-t(iv[-1,]);ce<-ie[-1,]+sqrt(outer(gram_bound,rk))*ib
he[seq_len(p),p+seq_len(k)]<-ce;he[p+seq_len(k),seq_len(p)]<-t(ce);h[p+seq_len(k),p+seq_len(k)]<-diag(iv[1,]);he[p+seq_len(k),p+seq_len(k)]<-diag(ie[1,]+rk*ib)
covariance<-ns$.vert_inverse(h)
certificate<-ns$.vert_survival_sharpen(ns$.vert_ordinal_certificate(h,covariance,gradient,gradient_error,he,sqrt(row_bound^2+1),Inf),
  h,covariance,he,sqrt(row_bound^2+1))
reported<-ns$.vert_survival_reported(b,covariance,certificate,p,k,TRUE)
o<-run(b,'objective');yoffset<-sum(tail(constants$value,3L));lap('objective')
objective<-unname(sum(o$value)-sum(alpha*events)-sum(slopes*linear[-1])-yoffset)
objective_error<-sum(o$error)+mass_bound*max(o$function_error)+sum(abs(alpha)*constants$error[seq_len(k)])+sum(abs(slopes)*linear_error[-1])+sum(tail(constants$error,3L))+certificate$score*certificate$coef
mu_ref<-fitted(ref);se_ref<-sqrt(diag(solve(crossprod(model.matrix(ref)*sqrt(ref$prior.weights*mu_ref*(1-mu_ref))))))
result<-do.call(rbind,checks)
result<-rbind(result,certificate=c(reported$coef,certificate$valid&&reported$coef<=1e-8&&reported$se<=1e-8,reported$se),
  deviance=c(abs(2*objective-deviance(ref)),abs(2*objective-deviance(ref))<=2*objective_error,2*objective_error),
  se=c(max(abs(sqrt(diag(reported$covariance))-se_ref)),max(abs(sqrt(diag(reported$covariance))-se_ref))<=1e-8,reported$se))
print(result);cat('seconds',proc.time()[3]-t0,'periods',k,'person-periods',nrow(pp),'\n')
write.csv(result,file.path(root,'result.csv'))
stopifnot(all(result[,2]==1),objective_error<=1e-8*max(1,abs(objective)));f$cleanup();cat('PASS: three-owner survival pass at the R solution\n')
