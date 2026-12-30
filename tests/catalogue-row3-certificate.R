# Three-owner logistic certificate terms at glm's coefficients (no fit).
# Rscript tests/catalogue-row3-certificate.R 200 2 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);n<-as.integer(args[1]);P<-as.integer(args[2]);root<-args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R');ns<-asNamespace('dsVertClient')
set.seed(20261300+n)
x<-matrix(rnorm(n*3),n,3);colnames(x)<-paste0('x',1:3);d<-data.frame(id=seq_len(n),x)
d$bin<-rbinom(n,1,plogis(.1+drop(x%*%c(.5,-.4,.3))))
owners<-list(A=c('id','bin','x1'),B=c('id','x2'),C=c('id','x3'))
f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
form<-reformulate(paste0('x',seq_len(min(3,P+1))),'bin');ref<-glm(form,binomial,d,control=glm.control(epsilon=1e-15));beta<-unname(coef(ref))
base<-ns$.vert_protected_moments(form,'D',f$conns,NULL,fraction=44L,family='binomial',mode='score-gram',retain=TRUE,na.action='na.omit')
m<-base$moments;cols<-vapply(base$columns,`[[`,character(1),"name");response<-cols[1];predictors<-cols[-1];design<-c("(Intercept)",predictors)
xy<-c(m$mass*m$center[response],m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response])
scale<-c(m$mass,diag(m$scatter[predictors,predictors,drop=FALSE])+m$mass*m$center[predictors]^2)
pass<-function(kind,tolerance) {
  bands<-ns$.vert_model_call(f$conns,'D',base$model,'bands',list(coefficients=as.list(beta)))
  norms<-vapply(bands,`[[`,numeric(1),'design_radius');radius<-vapply(bands,`[[`,numeric(1),'radius')
  row_bound<<-max(norms)*2^ceiling(log2(sum(norms>0))/2)
  series<-ns$.vert_model_call(f$conns[1],'D',base$model,'series',list(coefficients=as.list(beta),kind=kind,radius=as.list(radius),tolerance=tolerance))[[1]]$series
  ns$.vert_row3_score_pass(base,beta,kind,'D',f$conns,44L,list(radius=as.list(radius),tolerance=tolerance,series=series))
}
t0<-proc.time()[3]
score<-pass('score',1e-11)
gradient_error<-score$error[-1]+sqrt(m$mass*scale)*score$function_error["mean"]
information_tolerance<-min(1e-8,1e-9*sqrt(m$n/1000)*20/length(design))
info<-pass('information',information_tolerance)
pairs<-unlist(lapply(seq_along(design),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
h<-matrix(0,length(design),length(design));for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[k]}
information_scale<-vapply(pairs,function(ij)sqrt(scale[ij[1]]*scale[ij[2]]),numeric(1))
gradient<-score$value[-1]-xy
z<-ns$.vert_glm_certificate(m,h,ns$.vert_inverse(h),gradient,gradient_error,info$error+information_scale*info$function_error["information"],
  response,predictors,TRUE,row_bound,NULL)
objective_error<-score$error[1]+m$mass*score$function_error["softplus"]
deviance<-2*(score$value[1]-sum(beta*xy))
terms<-c(quantization_objective=2*score$error[1],approximation_objective=2*m$mass*score$function_error["softplus"],
  xy=2*sum(abs(beta)*z$xy),score_coef=2*z$score*z$coef)
cat("gradient norm",sqrt(sum(gradient^2)),"gradient error: quantization",sqrt(sum(score$error[-1]^2)),"approximation",sqrt(sum((sqrt(m$mass*scale)*score$function_error["mean"])^2)),"\n")
cat("function errors: mean",score$function_error["mean"],"(rounding",score$function_rounding["mean"],") softplus",score$function_error["softplus"],"information",info$function_error["information"],"(rounding",info$function_rounding["information"],")\n")
cat("information error max: quantization",max(info$error),"approximation",max(information_scale*info$function_error["information"]),"\n")
cat("certificate valid",z$valid,"coef",z$coef,"se",z$se,"\n");print(terms);cat("deviance error",sum(terms),"limit",1e-8*max(1,abs(deviance)),"seconds",proc.time()[3]-t0,"\n")
f$cleanup()
