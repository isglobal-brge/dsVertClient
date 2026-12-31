# N = theta^2 I_theta = sum_i w_i [sum_{j=0}^{y_i-1}
# (theta/(theta+j))^2 - theta*p_i^2 - y_i*(1-p_i)^2],
# p_i = mu_i/(theta+mu_i). For integer counts, differentiation gives
# |dN/deta_i| <= (8/27) w_i (y_i+theta) and
# |dN/dlog(theta)| <= (16/27) sum(w*y) + theta*sum(w).
# Integrate the joint beta/log(theta) gradient over its Euclidean root ball.
.vert_nb_theta_drift <- function(theta,mass,ysum,row_bound,radius) {
  if(!is.finite(radius)||radius<0)return(Inf)
  if(radius==0)return(0)
  upper<-theta*exp(radius)*mass
  beta<-(8/27)*(ysum+upper)*row_bound
  dispersion<-(16/27)*ysum+upper
  (1+64*.Machine$double.eps)*radius*sqrt(beta^2+dispersion^2)
}

.vert_nb <- function(formula,data,weights,subset,offset,control,datasources,na.action,init.theta=NULL) {
  conns<-.dsvert_datasources(datasources)
  base<-.vert_protected_moments(formula,data,conns,subset,fraction=52L,family="negative.binomial",
    weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  m<-base$moments;terms<-base$recipe$terms;intercept<-attr(terms,"intercept")==1L
  names<-vapply(base$columns,`[[`,character(1),"name");response<-names[1];predictors<-names[-1]
  design<-c(if(intercept)"(Intercept)",predictors);p<-length(design);mass<-m$mass;ysum<-mass*m$center[response]
  xy<-m$scatter[predictors,response]+mass*m$center[predictors]*m$center[response]
  gram<-m$scatter[predictors,predictors,drop=FALSE]+mass*outer(m$center[predictors],m$center[predictors])
  if(intercept) {xy<-c(ysum,xy);first<-mass*m$center[predictors];gram<-rbind(c(mass,first),cbind(first,gram))}
  raw_error<-attr(m,"raw.error")
  y_error<-if(is.null(raw_error))0 else raw_error$first[response]
  xy_error<-if(is.null(raw_error))rep(0,p) else c(if(intercept)y_error,raw_error$second[predictors,response])
  scale<-c(diag(gram),mass);traffic<-attr(m,"traffic");profiles<-list(attr(m,"profiles"))
  fraction<-52L;tolerance<-1e-14;row_bound<-0;evaluations<-0L;iterations<-0L;coefficient_goal<-1e-11;last_inverse<-NULL
  previous_error<-Inf;stagnant<-0L;score_budget<-if(length(conns)==3L)1e-7 else tolerance
  maxit<-if(is.null(control$maxit))100L else control$maxit
  start<-setNames(rep(0,p+1L),c(design,"log(theta)"))
  if(intercept)start[1]<-log(max(m$center[response],.Machine$double.eps))
  theta<-if(is.null(init.theta))max(.1,m$center[response]^2/max(m$scatter[response,response]/mass-m$center[response],.1)) else init.theta
  if(length(theta)!=1L||!is.finite(theta)||theta<=0)stop("Supply a positive finite init.theta",call.=FALSE)
  start[p+1L]<-log(theta)
  run<-function(b,kind,budget=tolerance) {
    beta<-b[seq_len(p)];theta<-exp(b[p+1L]);args<-list(coefficients=as.list(beta),theta=theta)
    bands<-.vert_model_call(conns,data,base$model,"bands",args)
    row_bound<<-sqrt(sum(vapply(bands,function(z)z$design_radius^2,numeric(1))))
    radius<-lapply(bands,`[[`,"radius")
    approx<-c(args,list(kind=kind,radius=radius,tolerance=budget))
    series<-.vert_model_call(conns[1],data,base$model,"series",approx)[[1]]$series
    z<-.vert_score_pass(base,beta,kind,data,conns,fraction,list(theta=theta,radius=radius,tolerance=budget,series=series))
    predictor_error<-sum(vapply(bands,function(x)if(is.null(x$predictor_error))0 else x$predictor_error,numeric(1)))
    z$function_error<-z$function_error+c(mean=.25,information=.25,softplus=1)[names(z$function_error)]*predictor_error
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    z$radius<-sum(unlist(radius));z
  }
  evaluate<-function(b) {
    evaluations<<-evaluations+1L;message("Negative-binomial score evaluation ",evaluations,".")
    used<-max(tolerance,score_budget)
    z<-run(b,"score",used);theta<-exp(b[p+1]);v<-z$value;e<-z$error;k<-p+2L
    gradient<-v[1L+seq_len(p)]-xy
    gt<-theta*(v[k]+v[k+3L])-v[k+1L]+ysum
    value<-v[1]-sum(b[seq_len(p)]*xy)+ysum*log(theta)-v[k+2L]-sum(v[k+3L+seq_along(conns)])
    score_scale<-sqrt(diag(gram))*(sqrt(m$scatter[response,response]+mass*m$center[response]^2)+theta*sqrt(mass))
    egrad<-e[1L+seq_len(p)]+score_scale*z$function_error["mean"]+xy_error
    et<-theta*(e[k]+e[k+3L]+mass*z$function_error["softplus"])+e[k+1L]+(ysum+theta*mass)*z$function_error["mean"]+y_error
    ev<-e[1]+(ysum+theta*mass)*z$function_error["softplus"]+e[k+2L]+sum(e[k+3L+seq_along(conns)])+sum(abs(b[seq_len(p)])*xy_error)+abs(log(theta))*y_error
    if(used>tolerance&&(sqrt(sum(c(gradient,gt)^2))<=4*sqrt(sum(c(egrad,et)^2))||
       max(abs(c(gradient,gt))/sqrt(pmax(scale,1)))<=1e-4)) {
      score_budget<<-tolerance
      return(evaluate(b))
    }
    list(value=value,gradient=c(gradient,gt),error=c(ev,egrad,et),radius=z$radius,accurate=used<=tolerance,
      score_intercept=v[k+1L]-ysum,intercept_error=e[k+1L]+(ysum+theta*mass)*z$function_error["mean"]+y_error,
      saturated=v[k+4L+length(conns)],saturated_error=e[k+4L+length(conns)])
  }
  pairs<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE);np<-length(pairs)
  unpack<-function(v) {h<-matrix(0,p,p,dimnames=list(design,design));for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-v[k]};h}
  inverse_bound<-function(h,inverse) {
    dim<-nrow(h);eps<-.Machine$double.eps
    residual<-max(rowSums(abs(diag(1,dim)-h%*%inverse)))+
      dim*eps/(1-dim*eps)*max(rowSums(abs(h)%*%abs(inverse)))
    list(norm=if(residual<1)max(rowSums(abs(inverse)))/(1-residual) else Inf,residual=residual)
  }
  refine<-.vert_refinement("The negative-binomial fit",8L)
  repeat {
    refine()
    theta<-exp(start[p+1]);curvature<-max(1e-4,theta*m$center[response]/(theta+m$center[response]))
    initial<-matrix(0,p+1,p+1);initial[seq_len(p),seq_len(p)]<-.vert_inverse(gram)/curvature;initial[p+1,p+1]<-1/mass
    if(!is.null(last_inverse))initial<-last_inverse
    opt<-.vert_bfgs(evaluate,start,scale,maxit=maxit,initial_inverse=initial,
      stop_test=function(b,z,h)isTRUE(z$accurate)&&(2*max(rowSums(abs(h)))*sqrt(sum(z$gradient^2))<coefficient_goal||
        sqrt(sum(z$gradient^2))<=2*sqrt(sum(z$error[-1]^2))))
    if(!opt$converged)stop("The protected negative-binomial score did not converge",call.=FALSE)
    iterations<-iterations+opt$iterations;b<-opt$coefficients;theta<-exp(b[p+1])
    message("Computing negative-binomial information at the final coefficients.")
    z<-run(b,"information")
    v<-z$value;e<-z$error;k<-2*np;hbeta<-unpack(v[seq_len(np)])
    expected<-theta*unpack(v[np+seq_len(np)])
    cross<-theta*v[k+seq_len(p)]-v[k+p+seq_len(p)]
    htheta<-opt$evaluation$gradient[p+1]+(v[k+2*p+1]-2*theta*v[k+2*p+2]+theta^2*v[k+2*p+3])
    score0<-opt$evaluation
    htheta<-htheta+score0$score_intercept
    h<-rbind(cbind(hbeta,cross),c(cross,htheta));inverse<-.vert_inverse(h)
    information_error<-(p+1)*max(e)+(p+1)*(ysum+theta*mass)*max(1,row_bound)^2*
      max(z$function_error)+8*theta^2*e[length(e)]
    inverse_error<-inverse_bound(h,inverse)
    lower<-1/inverse_error$norm-information_error
    g<-sqrt(sum((abs(score0$gradient)+score0$error[-1])^2));radius<-2*g/lower
    # Conservative third-derivative envelope on the candidate coefficient ball.
    # For integer y, polygamma differences telescope; t^j |difference| is
    # bounded by (j-1)! y. Link derivatives are bounded by one.
    lipschitz<-32*(ysum+theta*exp(max(0,radius))*mass*(score0$radius+max(1,row_bound)*max(0,radius)+2))*max(1,row_bound)^3
    parameter_error<-max(radius,theta*expm1(radius))
    valid<-is.finite(radius)&&radius>=0&&parameter_error<=1e-8&&lipschitz*radius<lower/2
    covariance<-.vert_inverse(expected);theta_info<-(htheta-score0$gradient[p+1])/theta^2
    se_theta<-1/sqrt(theta_info)
    # Bound covariance drift from the certified root ball and factor error.
    change<-p*theta*max(e[np+seq_len(np)])+p*theta*mass*row_bound^2*z$function_error["mean"]+
      max(rowSums(abs(expected)))*expm1((1+row_bound)*radius)
    expected_error<-inverse_bound(expected,covariance);norm<-expected_error$norm
    cov_error<-if(norm*change<1)norm^2*change/(1-norm*change)+norm*expected_error$residual else Inf
    se_error<-max(cov_error/(sqrt(diag(covariance))+sqrt(pmax(0,diag(covariance)-cov_error))))
    mass_error<-if(is.null(raw_error$mass))0 else raw_error$mass
    theta_change<-.vert_nb_theta_drift(theta,mass+mass_error,
      ysum+y_error+4*.Machine$double.eps*abs(ysum),row_bound,radius)
    theta_total_error<-e[k+2*p+1]+2*theta*e[k+2*p+2]+theta^2*e[k+2*p+3]+score0$intercept_error+
      (ysum+theta*mass)*z$function_error["information"]+2*theta*mass*z$function_error["mean"]
    theta_info_error<-exp(2*radius)*(theta_total_error+theta_change)/theta^2+
      abs(theta_info)*expm1(2*radius)
    theta_se_error<-if(theta_info>theta_info_error)theta_info_error/(sqrt(theta_info)*sqrt(theta_info-theta_info_error)*(sqrt(theta_info)+sqrt(theta_info-theta_info_error))) else Inf
    reported<-.vert_coordinate_report(.vert_coordinate_matrix(m,design),b[seq_len(p)],covariance,radius,cov_error)
    valid<-valid&&reported$coef<=1e-8&&reported$se<=1e-8
    if(valid&&is.finite(se_error)&&se_error<=1e-8&&is.finite(theta_se_error)&&theta_se_error<=1e-8&&
       score0$error[1]+g*radius<=1e-8*max(1,abs(score0$value)))break
    error_ratio<-max(parameter_error,se_error,theta_se_error)/1e-8
    stagnant<-if(is.finite(previous_error)&&error_ratio>=.9*previous_error)stagnant+1L else 0L
    previous_error<-error_ratio
    if(stagnant>=2L)stop("The negative-binomial numerical certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    fraction<-fraction+4L;tolerance<-tolerance/16;start<-b;coefficient_goal<-coefficient_goal/16;last_inverse<-inverse
    message("Refining negative-binomial precision to meet the inference error budget (coefficient bound ",
      signif(radius,3),", SE bound ",signif(se_error,3),", theta SE bound ",signif(theta_se_error,3),").")
    # XY is part of the score's error budget too. Refining only link passes
    # would leave the original moment error as an irreducible stopping floor.
    old<-base
    base<-.vert_protected_moments(formula,data,conns,subset,fraction=fraction,family="negative.binomial",
      weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action)
    .vert_model_call(conns,data,old$model,"close")
    .vert_request(conns,call("vertCloseDS",session=old$plan$session))
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns))stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    m<-base$moments;mass<-m$mass;ysum<-mass*m$center[response]
    traffic<-Map(`+`,traffic,attr(m,"traffic"));profiles[[length(profiles)+1L]]<-attr(m,"profiles")
    xy<-m$scatter[predictors,response]+mass*m$center[predictors]*m$center[response]
    gram<-m$scatter[predictors,predictors,drop=FALSE]+mass*outer(m$center[predictors],m$center[predictors])
    if(intercept){xy<-c(ysum,xy);first<-mass*m$center[predictors];gram<-rbind(c(mass,first),cbind(first,gram))}
    scale<-c(diag(gram),mass);raw_error<-attr(m,"raw.error")
    y_error<-if(is.null(raw_error))0 else raw_error$first[response]
    xy_error<-if(is.null(raw_error))rep(0,p) else c(if(intercept)y_error,raw_error$second[predictors,response])
  }
  deviance<-2*(score0$value-score0$saturated)
  null_start<-b;null_start[seq_len(p)]<-0
  if(intercept) {
    null_start[1]<-log(max(m$center[response],.Machine$double.eps))
    null_eval<-function(a) {q<-null_start;q[1]<-a;z<-evaluate(q);z$gradient<-z$gradient[1];z$error<-z$error[1:2];z}
    null_fit<-.vert_bfgs(null_eval,null_start[1],mass,maxit=maxit)
    if(!null_fit$converged)stop("The negative-binomial null model did not converge",call.=FALSE)
    null_value<-null_fit$evaluation$value
  } else null_value<-evaluate(null_start)$value
  fit<-list(deviance=deviance,null.deviance=2*(null_value-score0$saturated),coefficients=setNames(b[seq_len(p)],design),covariance=covariance,se=sqrt(diag(covariance)),
    theta=theta,SE.theta=se_theta,twologlik=-2*score0$value,aic=2*score0$value+2*(p+1),
    rank=p,df.residual=m$n-p,df.null=m$n-as.integer(intercept),nobs=m$n,dispersion=1,
    family=MASS::negative.binomial(theta),formula=stats::as.formula(formula),terms=terms,
    converged=TRUE,iter=iterations,score.evaluations=evaluations,traffic=traffic,profiles=profiles,
    score.error=radius,se.error=se_error,theta.error=theta*expm1(radius),theta.se.error=theta_se_error,
    logLik.error=score0$error[1]+g*radius,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local floating point is not fully certified")
  fit<-lapply(fit,function(value)if(is.numeric(value)&&length(value)==1L&&!is.matrix(value))unname(value) else value)
  fit<-.vert_coordinate_fit(fit,m,reported)
  class(fit)<-c("dsvert_negbin","dsvert_glm","negbin","glm","lm");fit
}

logLik.dsvert_negbin <- function(object,...)structure(object$twologlik/2,df=object$rank+1L,nobs=object$nobs,class="logLik")

summary.dsvert_negbin <- function(object,dispersion=1,...) {
  out<-c(summary.dsvert_glm(object,dispersion=dispersion,...),object[c("theta","SE.theta","twologlik")])
  class(out)<-c("summary.negbin","summary.glm");out
}

#' Negative-binomial regression with estimated dispersion
#' @export
ds.vert.glm.nb <- function(formula,data=NULL,weights=NULL,subset=NULL,na.action=NULL,
                           offset=NULL,control=list(),init.theta=NULL,datasources=NULL,...) {
  out<-ds.vert.nb(formula,data,weights,subset,na.action,offset,control,init.theta,datasources,...)
  out$call<-match.call();out
}
