# Discrete-time survival as the logistic glm on survSplit's person-period rows,
# fitted without expanding rows: every period effect is a public shift of the
# protected logistic factors and at-risk indicators stay at the time owner.
.vert_surv_formula <- function(formula) {
  if(is.character(formula))formula<-stats::as.formula(formula,env=baseenv())
  if(!inherits(formula,"formula")||length(formula)!=3L)stop("Supply a formula Surv(time, event) ~ terms",call.=FALSE)
  lhs<-formula[[2]];head<-if(is.call(lhs))lhs[[1]] else NULL
  if(is.null(head)||!(identical(head,quote(Surv))||identical(head,quote(survival::Surv)))||length(lhs)!=3L)
    stop("The response must be Surv(time, event)",call.=FALSE)
  if(!is.null(names(lhs))&&any(!names(lhs)[-1]%in%c("","time","event")))stop("Use Surv(time, event) for right-censored periods",call.=FALSE)
  time<-lhs[[2]];event<-lhs[[3]]
  if(!is.null(names(lhs))&&identical(names(lhs)[2],"event")){time<-lhs[[3]];event<-lhs[[2]]}
  intercept<-attr(stats::terms(formula),"intercept")==1L
  f<-formula;f[[2]]<-event
  if(!intercept)f<-stats::update(f,.~.+1)
  list(formula=f,time=paste(deparse(time),collapse=""),intercept=intercept)
}

.vert_survival <- function(formula,data,breaks,weights,subset,offset,control,datasources,na.action) {
  conns<-.dsvert_datasources(datasources);parsed<-.vert_surv_formula(formula)
  if(length(conns)!=2L)stop("Discrete-time survival currently needs two owners",call.=FALSE)
  if(!is.numeric(breaks)||!length(breaks)||any(!is.finite(breaks))||any(breaks<=0)||any(diff(breaks)<=0))
    stop("Supply positive increasing breaks, as the cut points of survival::survSplit",call.=FALSE)
  prepare<-function(fraction).vert_protected_moments(parsed$formula,data,conns,subset,fraction=fraction,family="survival",
    weights=weights,offset=offset,mode="score-gram",retain=TRUE,na.action=na.action,survival=list(time=parsed$time,breaks=breaks))
  fraction<-56L;base<-prepare(fraction)
  close<-function(base) {
    try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE)
    try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE)
  }
  on.exit(close(base),add=TRUE)
  m<-base$moments;k<-as.integer(base$plan$periods)
  predictors<-vapply(base$columns[-1],`[[`,character(1),"name");p<-length(predictors);size<-p+1L;dimension<-p+k
  labels<-c(predictors,paste0("period",seq_len(k)))
  gram<-m$scatter[predictors,predictors,drop=FALSE]+m$mass*outer(m$center[predictors],m$center[predictors])
  gram_bound<-diag(gram)
  if(!is.null(attr(m,"raw.error")))gram_bound<-gram_bound+diag(attr(m,"raw.error")$second[predictors,predictors,drop=FALSE])
  traffic<-attr(m,"traffic");profiles<-list(attr(m,"profiles"));tolerance<-1e-14
  evaluations<-iterations<-information_passes<-0L;row_bound<-0;coefficient_goal<-1e-11;last_inverse<-NULL
  maxit<-if(is.null(control$maxit))100L else control$maxit
  score_budget<-1e-6
  run<-function(b,kind,budget=tolerance) {
    coefficients<-c(0,b[seq_len(p)]);alpha<-b[p+seq_len(k)];approximation<-NULL
    if(kind!="constants") {
      args<-list(coefficients=as.list(unname(coefficients)),periods=as.list(unname(alpha)))
      bands<-.vert_model_call(conns,data,base$model,"bands",args)
      row_bound<<-sqrt(sum(vapply(bands,function(x)x$design_radius^2,numeric(1))))
      # One rectangle for every period lets the other owner keep one vector per
      # factor in score passes; it covers each period's shifted predictor.
      common<-lapply(bands,function(x)max(unlist(x$radius)))
      radius<-rep(list(common),k)
      args<-c(args,list(kind=kind,radius=radius,tolerance=budget))
      series<-.vert_model_call(conns[1],data,base$model,"series",args)[[1]]$series
      approximation<-list(periods=as.list(unname(alpha)),radius=radius,tolerance=budget,series=series)
    }
    z<-.vert_score_pass(base,unname(coefficients),kind,data,conns,fraction,approximation)
    if(kind!="constants")for(j in seq_len(k)) {
      error<-sum(vapply(bands,function(x)x$predictor_error[[j]],numeric(1)))
      for(fun in c("mean","information","softplus")) {
        label<-paste0(fun,j)
        if(label%in%names(z$function_error))z$function_error[label]<-z$function_error[label]+if(fun=="softplus")error else error/4
      }
    }
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles;z
  }
  events<-events_error<-risk<-risk_error<-person_periods<-linear<-linear_error<-yoffset<-offset_error<-NULL
  constants<-function() {
    z<-run(rep(0,dimension),"constants");v<-z$value;e<-z$error
    events<<-v[seq_len(k)];events_error<<-e[seq_len(k)]
    risk<<-v[k+seq_len(k)];risk_error<<-e[k+seq_len(k)]
    person_periods<<-v[2L*k+1L]
    if(abs(person_periods-round(person_periods))>e[2L*k+1L]||e[2L*k+1L]>=.25)stop("Inconsistent person-period total",call.=FALSE)
    person_periods<<-unname(round(person_periods))
    linear<<-v[2L*k+1L+seq_len(size)];linear_error<<-e[2L*k+1L+seq_len(size)]
    yoffset<<-sum(tail(v,2L));offset_error<<-sum(tail(e,2L))
  }
  constants()
  hazard<-events/risk
  if(any(!is.finite(hazard))||any(hazard<=0|hazard>=1))stop("Every survival period needs events and survivors",call.=FALSE)
  start<-setNames(c(rep(0,p),stats::qlogis(hazard)),labels)
  mass_bound<-sum(risk)+sum(risk_error)
  # Early score passes use a coarser certified link (cheaper series); a point
  # is never accepted as a root before its gradient is recomputed at full accuracy.
  evaluate<-function(b) {
    repeat {
      used<-max(tolerance,score_budget)
      evaluations<<-evaluations+1L;message("Survival score evaluation ",evaluations,".")
      z<-run(b,"gradient",used);v<-matrix(z$value,size,k);e<-matrix(z$error,size,k)
      gradient<-c(rowSums(v[-1,,drop=FALSE])-linear[-1],v[1,]-events)
      bound<-max(z$function_error)
      # Each person is at risk in at most k periods: sum over rows and periods of
      # w*|x| is at most sqrt(k * person-period mass * sum(w*x^2)).
      error<-c(rowSums(e[-1,,drop=FALSE])+linear_error[-1]+sqrt(k*mass_bound*gram_bound)*bound,
        e[1,]+events_error+(risk+risk_error)*bound)
      magnitude<-max(abs(gradient)/pmax(scale,1))
      score_budget<<-max(tolerance,min(score_budget,10^(floor(log10(max(magnitude,.Machine$double.xmin)))-2)))
      resolved<-sqrt(sum(gradient^2))>2*sqrt(sum(error^2))
      if((max(abs(gradient)/sqrt(pmax(scale,1)))>1e-6&&resolved)||used<=tolerance)break
      score_budget<<-tolerance
    }
    list(value=NA_real_,gradient=gradient,error=c(0,error),accurate=used<=tolerance)
  }
  pairs<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE);np<-length(pairs)
  assemble<-function(info) {
    h<-e<-matrix(0,dimension,dimension,dimnames=list(labels,labels));bound<-max(info$function_error)
    for(j in seq_along(pairs)) {
      ij<-pairs[[j]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[j]
      e[ij[1],ij[2]]<-e[ij[2],ij[1]]<-info$error[j]+k*sqrt(prod(gram_bound[ij]))*bound
    }
    v<-matrix(info$value[np+seq_len(size*k)],size,k);ve<-matrix(info$error[np+seq_len(size*k)],size,k)
    if(p) {
      h[seq_len(p),p+seq_len(k)]<-v[-1,,drop=FALSE];h[p+seq_len(k),seq_len(p)]<-t(v[-1,,drop=FALSE])
      cross_error<-ve[-1,,drop=FALSE]+sqrt(outer(gram_bound,risk+risk_error))*bound
      e[seq_len(p),p+seq_len(k)]<-cross_error;e[p+seq_len(k),seq_len(p)]<-t(cross_error)
    }
    h[p+seq_len(k),p+seq_len(k)]<-diag(v[1,],k)
    e[p+seq_len(k),p+seq_len(k)]<-diag(ve[1,]+(risk+risk_error)*bound,k)
    list(h=h,e=e)
  }
  scale<-c(diag(gram)*mean(risk)/max(m$mass,1),risk);previous_error<-Inf;stagnant<-0L
  repeat {
    # One information pass at the start is the BFGS metric; it costs about two
    # score passes and removes most of the curvature search.
    if(is.null(last_inverse)) {
      message("Computing survival information at the starting coefficients.")
      initial<-.vert_inverse(assemble(run(start,"information"))$h);information_passes<-information_passes+1L
    } else initial<-last_inverse
    opt<-.vert_bfgs(evaluate,start,scale,maxit=maxit,initial_inverse=initial,slope_only=TRUE,
      stop_test=function(b,z,h)(isTRUE(z$accurate)||is.null(z$accurate))&&(2*max(rowSums(abs(h)))*sqrt(sum(z$gradient^2))<=coefficient_goal||
        sqrt(sum(z$gradient^2))<=2*sqrt(sum(z$error[-1]^2))))
    if(!opt$converged)stop("The protected survival score did not converge",call.=FALSE)
    iterations<-iterations+opt$iterations;b<-opt$coefficients
    message("Computing survival information at the final coefficients.")
    info<-run(b,"information");information_passes<-information_passes+1L
    assembled<-assemble(info);h<-assembled$h;e<-assembled$e
    covariance<-.vert_inverse(h)
    # A period predictor moves by at most sqrt(||x||^2+1) times the coefficient change.
    certificate<-.vert_ordinal_certificate(h,covariance,opt$evaluation$gradient,opt$evaluation$error[-1],e,
      sqrt(row_bound^2+1),Inf)
    # Bounds for the reported (contrast) coefficients: |t'd| <= ||t||_1 ||d||_2 and
    # |t'(C-C*)t| <= ||t||_1^2 ||C-C*||_inf.
    reported<-.vert_survival_reported(b,covariance,certificate,p,k,parsed$intercept)
    certificate$valid<-certificate$valid&&reported$coef<=1e-8&&reported$se<=1e-8
    if(certificate$valid) {
      z<-run(b,"objective");alpha<-b[p+seq_len(k)]
      objective<-unname(sum(z$value)-sum(alpha*events)-sum(b[seq_len(p)]*linear[-1])-yoffset)
      objective_error<-sum(z$error)+mass_bound*max(z$function_error)+sum(abs(alpha)*events_error)+
        sum(abs(b[seq_len(p)])*linear_error[-1])+offset_error+certificate$score*certificate$coef
      if(objective_error<=1e-8*max(1,abs(objective)))break
    }
    ratio<-max(certificate$coef,certificate$se)/1e-8
    stagnant<-if(is.finite(previous_error)&&ratio>=.9*previous_error)stagnant+1L else 0L;previous_error<-ratio
    if(stagnant>=2L)stop("The survival numerical certificate needs tighter local arithmetic",call.=FALSE)
    fraction<-fraction+4L;tolerance<-tolerance/16;coefficient_goal<-coefficient_goal/8;start<-b;last_inverse<-covariance
    message("Refining survival precision to meet the inference error budget.")
    old<-base;base<-prepare(fraction);close(old)
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns)||!identical(as.integer(base$plan$periods),k))
      stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    traffic<-Map(`+`,traffic,attr(base$moments,"traffic"));profiles[[length(profiles)+1L]]<-attr(base$moments,"profiles")
    constants()
  }
  names<-c(if(parsed$intercept)c("(Intercept)",if(k>1L)paste0("period",2:k)) else paste0("period",seq_len(k)),predictors)
  coefficients<-setNames(reported$coefficients,names)
  vcov<-reported$covariance;dimnames(vcov)<-list(names,names)
  null<-.vert_survival_null(run,events,risk,yoffset,p,k,parsed$intercept,
    c(attr(base$recipe$terms,"offset"),base$recipe$offset),maxit)
  fit<-list(coefficients=coefficients,covariance=vcov,se=sqrt(diag(vcov)),deviance=2*objective,
    null.deviance=null,aic=2*objective+2*dimension,dispersion=1,rank=dimension,
    df.residual=person_periods-dimension,df.null=person_periods-as.integer(parsed$intercept),nobs=person_periods,
    family=stats::binomial(),formula=formula,terms=base$recipe$terms,breaks=breaks,periods=k,
    events=setNames(events,paste0("period",seq_len(k))),at.risk=setNames(risk,paste0("period",seq_len(k))),
    persons=m$n,converged=TRUE,iter=iterations,score.evaluations=evaluations,information.passes=information_passes,
    traffic=traffic,profiles=profiles,score.error=reported$coef,se.error=reported$se,deviance.error=2*objective_error,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local floating point is not fully certified",
    stage=attr(m,"stage"))
  class(fit)<-c("dsvert_survglm","dsvert_glm","glm","lm");fit
}

# glm's null deviance: the intercept (or nothing) plus any offset. Without an
# offset it has a closed form; with one, a one-dimensional protected score fit.
.vert_survival_null <- function(run,events,risk,yoffset,p,k,intercept,offsets,maxit) {
  total<-sum(risk);deaths<-sum(events)
  if(!length(offsets)) {
    if(!intercept)return(2*total*log(2))
    mean<-deaths/total;return(unname(-2*(deaths*log(mean)+(total-deaths)*log1p(-mean))))
  }
  objective<-function(a){z<-run(c(rep(0,p),rep(a,k)),"objective");unname(2*(sum(z$value)-a*deaths-yoffset))}
  if(!intercept)return(objective(0))
  evaluate<-function(a) {
    z<-run(c(rep(0,p),rep(a,k)),"gradient");v<-matrix(z$value,p+1L,k);e<-matrix(z$error,p+1L,k)
    list(value=NA_real_,gradient=sum(v[1,])-deaths,error=c(0,sum(e[1,])+total*max(z$function_error)))
  }
  q<-deaths/total
  fit<-.vert_bfgs(evaluate,stats::qlogis(q),total,maxit=maxit,curvature=q*(1-q),slope_only=TRUE,
    stop_test=function(b,z,h)abs(z$gradient)<=max(1e-10*deaths,2*z$error[2]))
  if(!fit$converged)stop("The protected survival null model did not converge",call.=FALSE)
  objective(fit$coefficients)
}

# glm(event ~ factor(period) + terms) on survSplit rows: the intercept is the
# first period and later periods are contrasts with it; slopes follow.
.vert_survival_reported <- function(b,covariance,certificate,p,k,intercept) {
  dimension<-p+k;transform<-matrix(0,dimension,dimension)
  for(j in seq_len(k))transform[j,p+j]<-1
  if(intercept&&k>1L)transform[2:k,p+1L]<- -1
  for(i in seq_len(p))transform[k+i,i]<-1
  vcov<-transform%*%covariance%*%t(transform);norm<-rowSums(abs(transform))
  variance<-diag(vcov);delta<-norm^2*certificate$covariance
  se<-if(is.finite(certificate$covariance))max(ifelse(variance>delta,delta/(sqrt(variance)+sqrt(pmax(0,variance-delta))),sqrt(delta))) else Inf
  list(coefficients=drop(transform%*%b),covariance=vcov,coef=max(norm)*certificate$coef,se=se)
}

#' Discrete-time survival regression
#'
#' Fits the logistic model of \code{glm(event ~ factor(period) + terms, binomial)}
#' on the person-period rows that \code{survival::survSplit(..., cut = breaks)}
#' would create, without forming those rows: each person contributes one term
#' per period at risk. The time and event must be held by one owner.
#'
#' @param formula \code{Surv(time, event) ~ terms}; without an intercept every
#'   period has its own coefficient.
#' @param data Aligned table name.
#' @param breaks Positive increasing cut points; period j is (breaks[j-1], breaks[j]].
#' @param weights,offset Optional server expressions for person weights and offset.
#' @param subset,na.action Row selection and missing-value action.
#' @param control Optimizer controls, including maxit.
#' @param datasources DataSHIELD connections (two owners).
#' @export
ds.vert.survglm <- function(formula,data=NULL,breaks,weights=NULL,subset=NULL,na.action=NULL,
                            offset=NULL,control=list(),datasources=NULL) {
  out<-.vert_survival(formula,data,breaks,weights,subset,offset,control,datasources,.vert_na_action(na.action))
  out$call<-match.call();out
}

print.dsvert_survglm <- function(x,...) {
  cat("Discrete-time logistic survival model:",x$periods,"periods,",x$persons,"people,",x$nobs,"person-periods\n\n")
  print(stats::coef(summary(x)),...)
  cat("\nResidual deviance:",format(x$deviance),"on",x$df.residual,"degrees of freedom; AIC:",format(x$aic),"\n")
  invisible(x)
}
