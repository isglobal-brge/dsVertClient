# Three-owner binomial lasso with weights and an offset: one pass of each kind at glmnet's solution (no fit).
# Offset constants, score and information totals against exact values inside their certified bounds, then
# the lasso's certificate at that point (minimum-norm subgradient, distance to the exact minimizer, deviance).
# Rscript tests/catalogue-row3-lasso.R 200 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);n<-as.integer(args[1]);root<-args[2]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R');ns<-asNamespace('dsVertClient')
set.seed(20261600+n)
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),x3=rnorm(n),o=rnorm(n,sd=.1),w=sample(1:2,n,replace=TRUE))
d$y<-rbinom(n,1,plogis(.1+.6*d$x1-.4*d$x2+.1*d$x3+d$o))
f<-step1_fixture(list(A=d[sample.int(n),c('id','y','x1')],B=d[sample.int(n),c('id','x2','w')],C=d[sample.int(n),c('id','x3','o')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
lambda<-.02;X<-cbind(1,d$x1,d$x2,d$x3)
ref<-glmnet::glmnet(X[,-1],d$y,family='binomial',weights=d$w,offset=d$o,lambda=lambda,standardize=TRUE,control=list(thresh=1e-20,maxit=1e7))
beta<-setNames(drop(as.matrix(coef(ref))),c('(Intercept)','x1','x2','x3'))
base<-ns$.vert_protected_moments(y~x1+x2+x3+offset(o),'D',f$conns,NULL,fraction=40L,family='binomial',weights='w',
  mode='score-gram',retain=TRUE,na.action='na.omit',precise=TRUE)
tolerance<-1e-11;fraction<-40L;row_bound<-NA_real_
run<-function(beta,kind) {
  bands<-ns$.vert_model_call(f$conns,'D',base$model,'bands',list(coefficients=as.list(unname(beta))))
  row_bound<<-sqrt(sum(vapply(bands,`[[`,numeric(1),'design_radius')^2));radius<-lapply(bands,`[[`,'radius')
  series<-ns$.vert_model_call(f$conns[1],'D',base$model,'series',list(coefficients=as.list(unname(beta)),kind=kind,radius=radius,tolerance=tolerance))[[1]]$series
  z<-ns$.vert_score_pass(base,unname(beta),kind,'D',f$conns,fraction,list(radius=radius,tolerance=tolerance,series=series))
  z$function_error<-z$function_error+ifelse(names(z$function_error)=='softplus',1,.25)*sum(vapply(bands,`[[`,numeric(1),'predictor_error'));z
}
t0<-proc.time()[3];checks<-list()
check<-function(name,value,exact,bound){checks[[name]]<<-c(max_error=max(abs(value-exact)),within=all(abs(value-exact)<=bound),max_bound=max(bound))}
constants<-ns$.vert_score_pass(base,rep(0,4),'constants','D',f$conns,fraction)
check('constants',constants$value,c(0,0,sum(d$w*d$y*d$o)),constants$error)
eta<-drop(X%*%beta)+d$o;mu<-plogis(eta)
z<-run(beta,'score');exact<-c(sum(d$w*log1p(exp(eta))),drop(crossprod(X,d$w*mu)))
check('score',z$value,exact,z$error+c(sum(d$w),colSums(abs(X)*d$w))*c(z$function_error['softplus'],rep(z$function_error['mean'],4)))
info<-run(beta,'information')
pairs<-unlist(lapply(1:4,function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
exact<-vapply(pairs,function(ij)sum(d$w*mu*(1-mu)*X[,ij[1]]*X[,ij[2]]),numeric(1))
check('information',info$value,exact,info$error+info$function_error['information']*vapply(pairs,function(ij)sum(d$w*abs(X[,ij[1]]*X[,ij[2]])),numeric(1)))
# The lasso's certificate at glmnet's coefficients, as ds.vert.lasso computes it.
m<-base$moments;raw<-attr(m,'raw.error');predictors<-c('x1','x2','x3');response<-'y';p<-4L
xy<-c(m$mass*m$center[[response]],m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response])
xy_error<-c(raw$first[[response]],raw$second[predictors,response])
scale<-c(m$mass,diag(m$scatter[predictors,predictors])+m$mass*m$center[predictors]^2);spread<-diag(m$scatter[predictors,predictors])
spread_error<-diag(attr(m,'scatter.error'))[-1];mass_error<-raw$mass;mass<-m$mass
gradient<-z$value[-1]-xy;gradient_error<-z$error[-1]+xy_error+sqrt(mass*scale)*z$function_error[['mean']]
yoffset<-sum(constants$value);value<-z$value[1]-sum(beta*xy)-yoffset
value_error<-z$error[1]+sum(abs(beta)*xy_error)+sum(constants$error)+mass*z$function_error[['softplus']]
h<-e<-matrix(0,p,p);k<-0L
for(i in seq_len(p))for(j in seq_len(i)){k<-k+1L;h[i,j]<-h[j,i]<-info$value[k];e[i,j]<-e[j,i]<-info$error[k]+sqrt(scale[i]*scale[j])*info$function_error[['information']]}
penalty<-c(0,lambda*sqrt(mass*spread));penalty_error<-c(0,lambda*(mass*spread_error+spread*mass_error+mass_error*spread_error)/sqrt(mass*spread))
residual<-ns$.vert_lasso_residual(beta,gradient,gradient_error,penalty,penalty_error)
inverse<-ns$.vert_inverse(h);eps<-.Machine$double.eps
inverse_residual<-max(rowSums(abs(diag(1,p)-h%*%inverse)))+p*eps/(1-p*eps)*max(rowSums(abs(h)%*%abs(inverse)))
lower<-(1-inverse_residual)/max(rowSums(abs(inverse)))-max(rowSums(e))
radius<-if(lower>0)2*sqrt(sum(residual^2))/lower else Inf
deviance<-2*value;deviance_error<-2*(value_error+sqrt(sum(residual^2))*radius)
glmnet_deviance<-(1-ref$dev.ratio)*ref$nulldev
result<-do.call(rbind,checks)
result<-rbind(result,certificate=c(radius,is.finite(radius)&&radius<=1e-8&&radius*row_bound<=log(2),sqrt(sum(residual^2))),
  deviance=c(abs(deviance-glmnet_deviance),abs(deviance-glmnet_deviance)<=deviance_error+1e-9*abs(glmnet_deviance),deviance_error))
print(result);cat('zero coefficients',sum(beta[-1]==0),'seconds',proc.time()[3]-t0,'\n')
write.csv(result,file.path(root,'result.csv'))
stopifnot(all(result[,2]==1),deviance_error<=1e-8*max(1,abs(deviance)));f$cleanup();cat('PASS: three-owner binomial lasso pass at the glmnet solution\n')
