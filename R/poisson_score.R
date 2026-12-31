# Safeguarded BFGS accepts an objective/score search or a convex slope search.
# Curvature/information is requested once at the returned coefficients.
.vert_bfgs <- function(evaluate,start,scale,tolerance=1e-10,maxit=100L,curvature=1,initial_inverse=NULL,initial_evaluation=NULL,
                       slope_only=FALSE,stop_test=NULL,contraction_limit=1e-3,terminal_step=FALSE,terminal_radius=Inf) {
  if(terminal_step&&is.null(stop_test))stop("A terminal proposal needs a certificate stopping test",call.=FALSE)
  if(length(curvature)!=1L||!is.finite(curvature)||curvature<=0)
    stop("The initial optimizer scale must be positive and finite",call.=FALSE)
  metric<-pmax(scale*curvature,.Machine$double.eps)
  reset<-if(is.null(initial_inverse))diag(1/metric,length(start)) else initial_inverse
  if(!is.matrix(reset)||!identical(dim(reset),rep(length(start),2L))||any(!is.finite(reset)))
    stop("Invalid initial optimizer inverse",call.=FALSE)
  b<-start;current<-if(is.null(initial_evaluation))evaluate(b) else initial_evaluation
  h<-reset;trials<-0L
  terminal<-function(at,z,inverse,iteration) {
    candidate<-at-drop(inverse%*%z$gradient)
    if(any(!is.finite(candidate))||sqrt(sum((candidate-at)^2))>terminal_radius)return(NULL)
    refined<-evaluate(candidate);trials<<-trials+1L
    if(!isTRUE(refined$unresolved)&&isTRUE(stop_test(candidate,refined,inverse)))
      return(list(coefficients=candidate,evaluation=refined,iterations=iteration,trials=trials,converged=TRUE))
    NULL
  }
  if(terminal_step&&isTRUE(current$unresolved)) {
    proposed<-terminal(b,current,h,1L)
    if(!is.null(proposed))return(proposed)
    current<-evaluate(b);trials<-trials+1L
  }
  stopped<-function()if(is.null(stop_test))max(abs(current$gradient)/sqrt(pmax(scale,1)))<=tolerance else
    isTRUE(stop_test(b,current,h))
  for(iter in seq_len(maxit)) {
    if(stopped())break
    direction<- -drop(h%*%current$gradient)
    if(sum(direction*current$gradient)>=0||any(!is.finite(direction))) {
      h<-reset;direction<- -drop(h%*%current$gradient)
    }
    slope<-sum(direction*current$gradient);step<-1
    repeat {
      trial<-evaluate(b+step*direction);trials<-trials+1L
      if(terminal_step&&isTRUE(trial$unresolved)) {
        # A coarse root cannot authorize either a line-search acceptance or
        # termination. Try one corrected point at full score precision for
        # the caller's final certificate; otherwise refine the original point.
        proposed<-terminal(b+step*direction,trial,h,iter+1L)
        if(!is.null(proposed))return(proposed)
        trial<-evaluate(b+step*direction);trials<-trials+1L
      }
      if(slope_only) {
        # For a convex objective, its derivative along the step is increasing.
        # An upper bound on the endpoint derivative bounds the whole integral.
        endpoint<-sum(direction*trial$gradient)
        uncertainty<-sum(abs(direction)*trial$error[-1])+
          8*.Machine$double.eps*sum(abs(direction*trial$gradient))
        accepted<-is.finite(endpoint)&&endpoint+uncertainty<=1e-4*slope
        if(!accepted) {
          # A Newton-like step can cross the root by a tiny amount.
          # Accept a certified contraction of the fixed, scaled score norm
          # instead of repeatedly halving that useful step. Uncertainty enters
          # the trial's upper norm and the current point's lower norm. This is
          # an optimizer proposal; callers still require their fit certificate.
          unit<-sqrt(pmax(scale,1))
          upper<-sqrt(sum(((abs(current$gradient)+current$error[-1])/unit)^2))
          lower<-sqrt(sum((pmax(0,abs(current$gradient)-current$error[-1])/unit)^2))
          next_upper<-sqrt(sum(((abs(trial$gradient)+trial$error[-1])/unit)^2))
          accepted<-is.finite(next_upper)&&upper<=contraction_limit&&next_upper<=lower/2
        }
      } else {
        slack<-sum(c(current$error[1],trial$error[1]))+8*.Machine$double.eps*max(1,abs(current$value))
        accepted<-trial$value<=current$value+1e-4*step*slope
        if(!accepted&&trial$value<=current$value+slack&&sum(trial$gradient^2)<sum(current$gradient^2))accepted<-TRUE
        accepted<-is.finite(trial$value)&&accepted
      }
      if(!accepted&&slope_only&&!is.null(stop_test)&&isTRUE(stop_test(b+step*direction,trial,h))) {
        # A terminal candidate goes to the caller's full certificate. It is
        # not a line-search acceptance: that certificate must authorize it.
        return(list(coefficients=b+step*direction,evaluation=trial,
          iterations=iter+1L,trials=trials,converged=TRUE))
      }
      if(accepted)break
      step<-step/2
      if(step<2^-40)stop("The protected score line search did not converge",call.=FALSE)
    }
    s<-step*direction;change<-trial$gradient-current$gradient;curvature<-sum(s*change)
    if(curvature>sqrt(.Machine$double.eps)*sqrt(sum(s*s)*sum(change*change))) {
      rho<-1/curvature;v<-diag(1,length(b))-rho*tcrossprod(s,change)
      h<-v%*%h%*%t(v)+rho*tcrossprod(s)
    } else h<-reset
    b<-b+s;current<-trial
  }
  list(coefficients=b,evaluation=current,iterations=iter,trials=trials,
    converged=stopped())
}

.vert_poisson <- function(formula,data,weights,subset,offset,control,datasources,na.action="na.omit",model_options=list()) {
  terms<-stats::terms(stats::as.formula(formula))
  conns<-.dsvert_datasources(datasources);ipw<-model_options$ipw
  prepare<-function(fraction)do.call(.vert_protected_moments,c(list(formula=formula,data=data,datasources=conns,subset=subset,
    fraction=fraction,family="poisson",weights=weights,offset=offset,mode="score-base",retain=TRUE,normalize=TRUE,na.action=na.action),model_options))
  base<-prepare(40L);weight_error<-.vert_ipw_error(base$moments,ipw)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  columns<-vapply(base$columns,`[[`,character(1),"name")
  response<-columns[1];predictors<-columns[-1];intercept<-attr(terms,"intercept")==1L
  if(any(vapply(base$columns[-1],function(col)col$site=="joint",logical(1))))
    stop("This score producer requires locally held design columns",call.=FALSE)
  design<-setNames(as.list(predictors),predictors)
  if(intercept)design<-c(list("(Intercept)"="(Intercept)"),design)
  traffic<-attr(base$moments,"traffic");fraction<-40L
  constant_end<-length(conns)+2L;normalizer<-constant_end+1L
  profiles<-list(attr(base$moments,"profiles"));m<-base$moments
  totals<-function() {
    z<-.vert_score_pass(base,rep(0,length(design)),"constants",data,conns,fraction)
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    list(value=z$value,error=z$error)
  }
  constant_totals<-totals();constants<-constant_totals$value
  constants[1:2]<-constants[1:2]-sum(constants[3:constant_end])
  xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
  if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
  xy<-xy[names(design)]
  evaluations<-0L
  evaluate<-function(beta) {
    evaluations<<-evaluations+1L;message("Poisson score evaluation ",evaluations,".")
    z<-.vert_score_pass(base,beta,"score",data,conns,fraction)
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    list(value=z$value[1]-sum(beta*xy),gradient=z$value[-1]-xy,mu=z$value[1],error=z$error)
  }
  start<-setNames(rep(0,length(design)),names(design))
  if(intercept)start[1]<-log(max(m$mass*m$center[response]/constants[normalizer],.Machine$double.eps))
  scale<-vapply(seq_along(design),function(i)if(names(design)[i]=="(Intercept)")m$mass else
    m$scatter[names(design)[i],names(design)[i]]+m$mass*m$center[names(design)[i]]^2,numeric(1))
  epsilon<-if(is.null(control$epsilon))1e-10 else control$epsilon
  maxit<-if(is.null(control$maxit))100L else control$maxit
  pairs<-unlist(lapply(seq_along(design),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
  iterations_total<-trials_total<-information_passes<-0L
  row_bound<-NULL
  if(!is.null(ipw)) {
    # Propensity weights may lie below one: bound design rows locally.
    norms<-vapply(.vert_model_call(conns,data,base$model,"bands",list(design=TRUE,coefficients=as.list(unname(start)))),
      `[[`,numeric(1),"design_radius")
    if(any(!is.finite(norms)|norms<0))stop("Invalid local design norm bands",call.=FALSE)
    row_bound<-sqrt(sum(norms^2))
  }
  refine<-.vert_refinement("The Poisson fit",8L)
  repeat {
    refine()
    opt<-.vert_bfgs(evaluate,start,scale,tolerance=epsilon,maxit=maxit,
      curvature=if(m$center[response]>0)m$center[response] else 1)
    iterations_total<-iterations_total+opt$iterations;trials_total<-trials_total+opt$trials
    information_passes<-information_passes+1L
    if(!opt$converged)stop("The protected Poisson score did not converge",call.=FALSE)
    message("Computing Poisson information at the final coefficients.")
    info<-.vert_score_pass(base,opt$coefficients,"information",data,conns,fraction)
    traffic<-Map(`+`,traffic,info$traffic);profiles[[length(profiles)+1L]]<-info$profiles
    h<-matrix(0,length(design),length(design),dimnames=list(names(design),names(design)))
    for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[k]}
    inverse<-.vert_inverse(h)
    # sum(w*|y-mu|*||x||) <= row_bound*(sum(w*y)+sum(w*mu)).
    residual_mass<-if(weight_error>0)row_bound*(m$mass*m$center[response]+opt$evaluation$mu+opt$evaluation$error[1]+
      if(is.null(attr(m,"raw.error")))0 else attr(m,"raw.error")$first[response]) else 0
    shift<-NULL
    if(weight_error>0) {
      # A residual pass gives sum(w*(y-mu)^2); the first-order weight shift is
      # then radius*sqrt(sum(w*||x_ps||^2))*row_bound*sqrt(that) (Cauchy-Schwarz).
      z<-.vert_score_pass(base,opt$coefficients,"residual",data,conns,fraction)
      traffic<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<-z$profiles
      raw<-attr(m,"raw.error");y2<-m$scatter[response,response]+m$mass*m$center[response]^2
      y2_error<-if(is.null(raw))0 else raw$second[response,response]
      rss<-max(0,y2-2*z$value[1]+z$value[2])+y2_error+2*z$error[1]+z$error[2]
      shift<-.vert_ipw_poisson_shift(m,model_options$ipw,row_bound,rss,residual_mass,weight_error)
    }
    certificate<-.vert_glm_certificate(m,h,inverse,opt$evaluation$gradient,opt$evaluation$error[-1],
      info$error,response,predictors,intercept,row_bound,weight_error=weight_error,residual_mass=unname(residual_mass),
      weight_score=shift,coefficients=opt$coefficients)
    if(!certificate$valid&&weight_error>0) {
      plain<-.vert_glm_certificate(m,h,inverse,opt$evaluation$gradient,opt$evaluation$error[-1],
        info$error,response,predictors,intercept,row_bound,coefficients=opt$coefficients)
      if(plain$valid).vert_ipw_precision(.vert_ipw_factor(certificate,plain,1e-8))
    }
    deviance<-2*(constants[1]-sum(opt$coefficients*xy)-m$mass*m$center[response]+opt$evaluation$mu)
    raw_error<-attr(m,"raw.error")
    response_error<-if(is.null(raw_error))0 else raw_error$first[response]
    constant_error<-sum(constant_totals$error[c(1,3:constant_end)])
    deviance_error<-2*(constant_error+sum(abs(opt$coefficients)*certificate$xy)+response_error+
      opt$evaluation$error[1]+certificate$score*certificate$coef)+weight_error/(1-weight_error)*abs(deviance)
    if(certificate$valid&&deviance_error<=1e-8*max(1,abs(deviance)))break
    fraction<-fraction+4L;epsilon<-epsilon/4;start<-opt$coefficients
    message("Increasing Poisson accumulation precision to meet the inference error budget.")
    old<-base
    base<-prepare(fraction);weight_error<-.vert_ipw_error(base$moments,ipw)
    .vert_model_call(conns,data,old$model,"close")
    .vert_request(conns,call("vertCloseDS",session=old$plan$session))
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns))stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    m<-base$moments;traffic<-Map(`+`,traffic,attr(m,"traffic"));profiles[[length(profiles)+1L]]<-attr(m,"profiles")
    xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
    if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
    xy<-xy[names(design)]
    constant_totals<-totals();constants<-constant_totals$value
    constants[1:2]<-constants[1:2]-sum(constants[3:constant_end])
  }
  null_multiplier<-if(intercept)m$mass*m$center[response]/constants[normalizer] else 1
  null<-2*(constants[1]-m$mass*m$center[response]*log(null_multiplier)-m$mass*m$center[response]+constants[normalizer]*null_multiplier)
  fit<-list(coefficients=opt$coefficients,covariance=inverse,se=sqrt(diag(inverse)),deviance=deviance,
    null.deviance=null,dispersion=1,df.residual=m$n-length(design),rank=length(design),nobs=m$n,
    family=stats::poisson(),formula=stats::as.formula(formula),terms=terms,call=match.call(),
    converged=TRUE,iter=iterations_total,trials=trials_total,information.passes=information_passes,score.evaluations=evaluations,traffic=traffic,profiles=profiles,
    aic=2*(opt$evaluation$value+constants[2])+2*length(design),df.null=m$n-as.integer(intercept),
    score.error=certificate$coef,se.error=certificate$se,deviance.error=deviance_error,
    error.scope="Protected quantization and optimizer residual; local floating point is not fully certified",stage=attr(m,"stage"))
  if(!is.null(ipw)){fit$revisions<-lapply(base$prepared,`[[`,"revision");fit$weight.error<-weight_error}
  fit<-.vert_coordinate_fit(fit,m,certificate$reported)
  class(fit)<-c("dsvert_glm","glm","lm");fit
}
