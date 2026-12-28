.vert_binomial <- function(formula,data,weights,subset,offset,control,datasources) {
  conns<-.dsvert_datasources(datasources);sites<-names(conns)
  base<-.vert_protected_moments(formula,data,conns,subset,fraction=40L,family="binomial",
    weights=weights,offset=offset,mode="score-base",retain=TRUE)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  terms<-base$recipe$terms;intercept<-attr(terms,"intercept")==1L
  columns<-vapply(base$columns,`[[`,character(1),"name");response<-columns[1];predictors<-columns[-1]
  design<-c(if(intercept)"(Intercept)",predictors);m<-base$moments
  xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
  if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
  scale<-setNames(vapply(design,function(name)if(name=="(Intercept)")m$mass else
    m$scatter[name,name]+m$mass*m$center[name]^2,numeric(1)),design)
  traffic<-attr(m,"traffic");fraction<-40L;tolerance<-1e-12;evaluations<-0L
  profiles<-list(attr(base$moments,"profiles"))
  series<-function(beta,kind) {
    bands<-.vert_model_call(conns,data,base$model,"bands",list(coefficients=as.list(beta)))
    radius<-vapply(bands,`[[`,numeric(1),"radius")
    args<-list(coefficients=as.list(beta),kind=kind,radius=as.list(radius),tolerance=tolerance)
    result<-.vert_model_call(conns[1],data,base$model,"series",args)[[1]]
    list(radius=as.list(radius),tolerance=tolerance,series=result$series)
  }
  run<-function(beta,kind) {
    approximation<-series(beta,kind)
    z<-.vert_score_pass(base,beta,kind,data,conns,fraction,approximation)
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    z$radius<-sum(unlist(approximation$radius));z
  }
  evaluate<-function(beta) {
    evaluations<<-evaluations+1L;message("Logistic score evaluation ",evaluations,".")
    z<-run(beta,"score")
    error<-z$error+c(m$mass*z$function_error["softplus"],sqrt(m$mass*scale)*z$function_error["mean"])
    list(value=z$value[1]-sum(beta*xy),gradient=z$value[-1]-xy,error=unname(error),radius=z$radius)
  }
  # The response is binary in this stage. Fractional/grouped responses require
  # their separate protected binomial normalization constant.
  expressions<-.vert_design_expressions(base)
  offsets<-c(attr(terms,"offset"),base$recipe$offset)
  yoffset<-yoffset_error<-0
  offset_formula<-NULL
  if(length(offsets)) {
    schemas<-.vert_model_call(conns,data,base$model,"schema")
    anchor<-setNames(vapply(sites,function(s)paste0("one(",s,"$",schemas[[s]]$columns[[1]],")"),character(1)),sites)
    weight<-as.list(anchor)
    if(!is.null(base$recipe$weight)) {
      e<-base$recipe$expressions[[base$recipe$weight]];weight[[e$site]]<-.vert_qualified_expression(e$text,e$site)
    }
    expressions_offset<-vapply(offsets,function(i) {
      e<-base$recipe$expressions[[i]];part<-weight
      y<-expressions[[1]];part[[y$site]]<-paste0("(",part[[y$site]],")*(",y$text,")")
      part[[e$site]]<-paste0("(",part[[e$site]],")*(",.vert_qualified_expression(e$text,e$site),")")
      paste0("I(",part[[1]],"):I(",part[[2]],")")
    },character(1))
    offset_formula<-stats::as.formula(paste("~",paste(expressions_offset,collapse="+")))
    z<-.vert_protected_moments(offset_formula,data,conns,
      subset,fraction,mode="totals")
    traffic<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<-z$profiles;yoffset<-sum(z$totals);yoffset_error<-sum(z$error)
  }
  start<-setNames(rep(0,length(design)),design)
  if(intercept)start[1]<-qlogis(m$center[response])
  if(any(!is.finite(start)))stop("A constant binomial outcome has no finite intercept estimate",call.=FALSE)
  epsilon<-if(is.null(control$epsilon))1e-10 else control$epsilon
  maxit<-if(is.null(control$maxit))100L else control$maxit
  curvature<-m$center[response]*(1-m$center[response])
  if(curvature==0)curvature<-.25
  if(length(offsets)&&intercept) {
    null_eval<-function(a) {
      beta<-start;beta[]<-0;beta[1]<-a;z<-evaluate(beta)
      z$gradient<-z$gradient[1];z$error<-z$error[1:2];z
    }
    null_fit<-.vert_bfgs(null_eval,start[1],m$mass,epsilon,maxit,
      curvature=curvature)
    if(!null_fit$converged)stop("The protected null-model score did not converge",call.=FALSE)
    null<-2*(null_fit$evaluation$value-yoffset);start[1]<-null_fit$coefficients
  } else if(!length(offsets)) {
    mean<-if(intercept)m$center[response] else .5
    null<- -2*m$mass*(m$center[response]*log(mean)+(1-m$center[response])*log1p(-mean))
  } else {
    beta<-start;beta[]<-0;null<-2*(evaluate(beta)$value-yoffset)
  }
  pairs<-unlist(lapply(seq_along(design),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
  iterations_total<-trials_total<-information_passes<-0L
  repeat {
    opt<-.vert_bfgs(evaluate,start,scale,epsilon,maxit,
      curvature=curvature)
    iterations_total<-iterations_total+opt$iterations;trials_total<-trials_total+opt$trials
    information_passes<-information_passes+1L
    if(!opt$converged)stop("The protected logistic score did not converge",call.=FALSE)
    message("Computing logistic information at the final coefficients.")
    info<-run(opt$coefficients,"information")
    info$error<-info$error+vapply(pairs,function(ij)sqrt(scale[ij[1]]*scale[ij[2]]),numeric(1))*info$function_error["information"]
    h<-matrix(0,length(design),length(design),dimnames=list(design,design))
    for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[k]}
    inverse<-.vert_inverse(h)
    certificate<-.vert_glm_certificate(m,h,inverse,opt$evaluation$gradient,opt$evaluation$error[-1],
      info$error,response,predictors,intercept)
    deviance<-2*(opt$evaluation$value-yoffset)
    deviance_error<-2*(opt$evaluation$error[1]+sum(abs(opt$coefficients)*certificate$xy)+
      yoffset_error+certificate$score*certificate$coef)
    if(certificate$valid&&deviance_error<=1e-8*max(1,abs(deviance)))break
    fraction<-fraction+4L;tolerance<-tolerance/16;epsilon<-epsilon/4;start<-opt$coefficients
    message("Increasing logistic approximation and accumulation precision to meet the inference error budget.")
    old<-base
    base<-.vert_protected_moments(formula,data,conns,subset,fraction=fraction,family="binomial",
      weights=weights,offset=offset,mode="score-base",retain=TRUE)
    .vert_model_call(conns,data,old$model,"close")
    .vert_request(conns,call("vertCloseDS",session=old$plan$session))
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns))stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    m<-base$moments;traffic<-Map(`+`,traffic,attr(m,"traffic"));profiles[[length(profiles)+1L]]<-attr(m,"profiles")
    xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
    if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
    if(!is.null(offset_formula)) {
      z<-.vert_protected_moments(offset_formula,data,conns,subset,fraction,mode="totals")
      traffic<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<-z$profiles
      yoffset<-sum(z$totals);yoffset_error<-sum(z$error)
    }
  }
  fit<-list(coefficients=opt$coefficients,covariance=inverse,se=sqrt(diag(inverse)),deviance=deviance,
    null.deviance=unname(null),dispersion=1,df.residual=m$n-length(design),rank=length(design),nobs=m$n,
    family=stats::binomial(),formula=stats::as.formula(formula),terms=terms,call=match.call(),converged=TRUE,
    iter=iterations_total,trials=trials_total,information.passes=information_passes,score.evaluations=evaluations,traffic=traffic,profiles=profiles,aic=deviance+2*length(design),df.null=m$n-as.integer(intercept),
    score.error=certificate$coef,se.error=certificate$se,deviance.error=deviance_error,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local moment arithmetic is not fully certified",
    stage="complete aligned cohort (draft 3, step 17)")
  class(fit)<-c("dsvert_glm","glm","lm");fit
}
