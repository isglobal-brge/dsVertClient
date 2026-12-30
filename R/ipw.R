# Inverse-probability weighting on the joint cohort of both models. The
# propensity coefficients are public; each owner forms its own weight factors
# and the weighted outcome uses only protected totals.

# Relative bound on exact/used weights: |log w| changes at most as fast as the
# propensity predictor, |x'(a-a*)| <= ||x||*radius, plus local evaluation.
.vert_ipw_error <- function(moments,ipw) {
  if(is.null(ipw))return(0)
  radius<-attr(moments,"ipw.design.radius");local<-attr(moments,"ipw.error")
  if(is.null(local))local<-0
  if(length(radius)!=1L||!is.finite(radius)||radius<0||length(ipw$radius)!=1L||!is.finite(ipw$radius)||ipw$radius<0)
    stop("Invalid propensity error bounds",call.=FALSE)
  tau<-radius*ipw$radius+local+16*.Machine$double.eps
  if(!is.null(ipw$share))tau<-tau+ipw$share_error/(min(ipw$share,1-ipw$share)-ipw$share_error)
  error<-expm1(tau)
  if(!is.finite(error)||error>=.5)stop("The propensity coefficients are not precise enough for their weights",call.=FALSE)
  error
}

# Signals that the propagated propensity error, not the outcome arithmetic,
# limits an outcome bound; factor is the requested reduction of its radius.
# Sharper score shift for bounded residuals |y-mu|<=1. With d=exp(s*u)-1,
# |s|<=1 and u=x'(a-a*)+f the propensity predictor error, Cauchy-Schwarz gives
# ||sum w* d r x|| <= (radius*sqrt(sum w||x_ps||^2) + (tau^2 e^tau/2 + rho)*
# sqrt(sum w)) * sqrt(sum w||x||^2) / (1-e), with tau the full and rho the
# coefficient-free part of the log-weight error.
.vert_ipw_score_shift <- function(moments,ipw,trace,error) {
  if(is.null(ipw)||error==0)return(0)
  square<-attr(moments,"ipw.square");radius<-attr(moments,"ipw.design.radius");local<-attr(moments,"ipw.error")
  if(is.null(square)||is.null(local))return(NULL)
  rho<-local+16*.Machine$double.eps
  if(!is.null(ipw$share))rho<-rho+ipw$share_error/(min(ipw$share,1-ipw$share)-ipw$share_error)
  tau<-radius*ipw$radius+rho;mass<-moments$mass
  raw<-attr(moments,"raw.error");mass_error<-if(is.null(raw$mass))0 else raw$mass
  (1+1e-6)*(ipw$radius*sqrt(square[["value"]]+square[["error"]])+(tau^2*exp(tau)/2+rho)*sqrt(mass+mass_error))*
    sqrt(trace)/(1-error)
}

# Poisson residuals are unbounded: the first-order shift uses the weighted
# residual sum of squares, the coefficient-free rest the L1 residual mass.
.vert_ipw_poisson_shift <- function(moments,ipw,row_bound,rss,residual_mass,error) {
  square<-attr(moments,"ipw.square");radius<-attr(moments,"ipw.design.radius");local<-attr(moments,"ipw.error")
  if(is.null(square)||is.null(local))return(NULL)
  rho<-local+16*.Machine$double.eps
  if(!is.null(ipw$share))rho<-rho+ipw$share_error/(min(ipw$share,1-ipw$share)-ipw$share_error)
  tau<-radius*ipw$radius+rho
  unname((1+1e-6)*(ipw$radius*sqrt(square[["value"]]+square[["error"]])*row_bound*sqrt(rss)+
    (tau^2*exp(tau)/2+rho)*residual_mass)/(1-error))
}

.vert_ipw_precision <- function(factor)
  stop(structure(class=c("dsvert_ipw_precision","error","condition"),
    list(message="The propensity certificate limits the outcome error bound",call=NULL,factor=factor)))

# Both bounds grow linearly with the propagated radius for small radii: aim the
# weight-induced parts at half of what the plain certificate leaves.
.vert_ipw_factor <- function(with,plain,goal) {
  f<-c(if(with$coef>plain$coef)(goal/2-plain$coef)/(with$coef-plain$coef),
    if(with$se>plain$se)(5e-9-plain$se)/(with$se-plain$se))
  f<-f[is.finite(f)]
  max(1e-4,min(c(.1,f/2)))
}

# Treated share for stabilized weights. Unweighted counts are integers, so a
# total known within 1/4 is rounded to its exact value.
.vert_response_share <- function(m,response) {
  raw<-attr(m,"raw.error");count<-m$mass*m$center[[response]];mass<-m$mass
  ec<-if(is.null(raw))attr(m,"quantization") else raw$first[[response]]
  em<-if(is.null(raw)||is.null(raw$mass))attr(m,"quantization") else raw$mass
  if(is.null(ec))ec<-Inf;if(is.null(em))em<-Inf
  if(ec<.25&&em<.25&&abs(count-round(count))<=ec&&abs(mass-round(mass))<=em) {
    count<-round(count);mass<-round(mass);error<-0
  } else error<-(ec+abs(count/mass)*em)/(mass-em)
  list(share=unname(count/mass),count=unname(count),mass=unname(mass),error=unname(error+2*.Machine$double.eps))
}

# sum(log w) on the admitted cohort, for the weighted Gaussian likelihood.
.vert_ipw_logweights <- function(base,ipw,data,conns,fraction,n) {
  approximation<-NULL;predictor_error<-0
  bands<-.vert_model_call(conns,data,base$model,"bands",list(ipw=TRUE))
  predictor_error<-sum(vapply(bands,`[[`,numeric(1),"predictor_error"))
  if(ipw$estimand=="ATE") {
    radius<-lapply(bands,`[[`,"radius");tolerance<-1e-14
    series<-.vert_model_call(conns[1],data,base$model,"series",list(ipw=TRUE,radius=radius,tolerance=tolerance))[[1]]$series
    approximation<-list(radius=radius,tolerance=tolerance,series=series)
  }
  z<-.vert_score_pass(base,numeric(),"ipw-log",data,conns,fraction,approximation)
  v<-z$value;e<-z$error
  value<-switch(ipw$estimand,ATE=v[1]-v[2]-v[3],ATT=v[1]+v[2],ATC=-v[1]-v[2])
  error<-sum(e)+n*(3*predictor_error+if(ipw$estimand=="ATE")z$function_error[["softplus"]] else 0)
  if(!is.null(ipw$share)) {
    value<-value+ipw$count*log(ipw$share)+(ipw$mass-ipw$count)*log1p(-ipw$share)
    error<-error+n*ipw$share_error/(min(ipw$share,1-ipw$share)-ipw$share_error)
  }
  list(value=unname(value),error=unname(error),traffic=z$traffic,profiles=z$profiles)
}

# Weighted least squares with exact weights w*=w(1+d), |d|<=e: X'WX(b-b*) =
# X'W*D r*, so ||b-b*|| <= e/(1-e) sqrt(RSS tr(G)) ||G^-1||; G and RSS change
# by relative factors within [1-e,1+e].
.vert_ipw_gaussian_bound <- function(m,fit,response,predictors,intercept,e) {
  if(e==0)return(list(coef=0,se=0,deviance=0))
  relative<-e/(1-e)
  g<-m$scatter[predictors,predictors,drop=FALSE]+m$mass*outer(m$center[predictors],m$center[predictors])
  if(intercept){first<-m$mass*m$center[predictors];g<-rbind(c(m$mass,first),cbind(first,g))}
  norm<-if(length(g))max(rowSums(abs(.vert_inverse(g)))) else 0
  coef<-(1+1e-6)*relative*sqrt(fit$deviance*sum(diag(g)))*norm
  list(coef=coef,se=(1+1e-6)*max(fit$se)*((1+e)/(1-e)-1),deviance=(1+1e-6)*relative*fit$deviance)
}

.vert_ipw_gaussian <- function(outcome,data,subset,na.action,conns,ipw) {
  fraction<-36L;traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list();value<-NULL
  close<-function(value)if(!is.null(value$model)) {
    try(.vert_model_call(conns,data,value$model,"close"),silent=TRUE)
    try(.vert_request(conns,call("vertCloseDS",session=value$plan$session)),silent=TRUE)
  }
  on.exit(close(value),add=TRUE)
  repeat {
    value<-.vert_protected_moments(outcome,data,conns,subset,fraction,mode="score-gram",retain=TRUE,na.action=na.action,ipw=ipw)
    profiles<-c(profiles,attr(value$moments,"profiles"))
    traffic<-Map(`+`,traffic,attr(value$moments,"traffic")[names(traffic)])
    terms<-value$recipe$terms;columns<-vapply(value$columns,`[[`,character(1),"name")
    if(attr(terms,"response")!=1L)stop("Supply a response in the formula",call.=FALSE)
    if(any(vapply(value$columns[-1],function(col)col$site=="joint",logical(1))))
      stop("Weighted IPW outcomes need locally held design columns",call.=FALSE)
    intercept<-attr(terms,"intercept")==1L
    fit<-.vert_gaussian(value$moments,columns[1],columns[-1],intercept)
    error<-.vert_gram_error(value$moments,fit,columns[1],columns[-1],intercept)
    if(error$coef<=1e-9&&error$se<=1e-9&&error$deviance<=1e-9*max(1,fit$deviance))break
    ratio<-max(error$coef/1e-9,error$se/1e-9,error$deviance/(1e-9*max(1,fit$deviance)))
    fraction<-fraction+if(is.finite(ratio))max(4L,ceiling(log2(ratio))+1L) else 16L
    message("Increasing protected accumulation precision to meet the numerical error budget.")
    close(value);value<-NULL
  }
  m<-value$moments;e<-.vert_ipw_error(m,ipw)
  weights<-.vert_ipw_gaussian_bound(m,fit,columns[1],columns[-1],intercept,e)
  if(weights$coef>2.5e-9||weights$se>2.5e-9).vert_ipw_precision(max(1e-4,min(.1,6e-10/max(weights$coef,weights$se))))
  message("Computing the propensity log-weights for the Gaussian likelihood.")
  logw<-.vert_ipw_logweights(value,ipw,data,conns,fraction,m$n)
  traffic<-Map(`+`,traffic,logw$traffic[names(traffic)]);profiles<-c(profiles,logw$profiles)
  # The used log-weights differ from the exact ones by at most log(1+e) per row.
  logw_error<-logw$error+m$n*log1p(e)
  fit$aic<-fit$nobs*(log(2*pi*fit$deviance/fit$nobs)+1)+2*(fit$rank+1)-logw$value
  deviance_error<-error$deviance+weights$deviance
  aic_error<-fit$nobs*deviance_error/max(fit$deviance-deviance_error,.Machine$double.xmin)+logw_error
  if(!is.finite(aic_error)||aic_error>1e-8*max(1,abs(fit$aic)))
    .vert_ipw_precision(max(1e-4,min(.1,2.5e-9*max(1,abs(fit$aic))/aic_error)))
  fit$quantization.error<-error
  fit$score.error<-error$coef+weights$coef;fit$se.error<-error$se+weights$se
  fit$deviance.error<-deviance_error;fit$aic.error<-aic_error;fit$weight.error<-e
  fit$error.scope<-"Protected quantization and propagated propensity error; local floating point is not fully certified"
  fit$family<-stats::gaussian();fit$terms<-terms;fit$formula<-value$recipe$formula
  fit$moments<-m;fit$response<-columns[1];fit$predictors<-columns[-1];fit$intercept<-intercept
  fit$traffic<-traffic;fit$profiles<-profiles;fit$converged<-TRUE;fit$stage<-attr(m,"stage")
  fit$df.null<-fit$nobs-as.integer(intercept);fit$revisions<-lapply(value$prepared,`[[`,"revision")
  class(fit)<-c("dsvert_glm","glm","lm");fit
}

#' Inverse-probability-weighted regression
#'
#' Fits the propensity model \code{treatment} by protected logistic regression,
#' forms inverse-probability weights inside the servers and fits the weighted
#' \code{outcome} model, as \code{glm(outcome, weights = w)} would on the pooled
#' data. Both models use the same admitted rows: complete for every variable of
#' both formulas and within \code{subset}. Row-level propensities and weights
#' never leave the servers.
#'
#' @param outcome Outcome model formula.
#' @param treatment Propensity model formula with a binary treatment response.
#' @param data Aligned table name.
#' @param family Outcome family: gaussian, binomial (logit) or poisson (log).
#' @param estimand "ATE" (1/e and 1/(1-e)), "ATT" (1 and e/(1-e)) or "ATC" ((1-e)/e and 1).
#' @param stabilize Multiply ATE weights by the treated or control share.
#' @param subset,na.action Row selection and missing-value action for both models.
#' @param control Optimizer settings passed to the outcome model.
#' @param datasources DataSHIELD connections.
#' @return An object of class \code{dsvert_ipw} with the \code{propensity} and
#'   \code{outcome} fits.
#' @export
ds.vert.ipw <- function(outcome,treatment,data=NULL,family=stats::gaussian(),estimand="ATE",
                        stabilize=FALSE,subset=NULL,na.action=NULL,control=list(),datasources=NULL) {
  conns<-.dsvert_datasources(datasources);na.action<-.vert_na_action(na.action)
  if(length(conns)!=2L)stop("IPW currently needs two owners",call.=FALSE)
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  kind<-paste(family$family,family$link)
  if(!kind%in%c("gaussian identity","binomial logit","poisson log"))
    stop("The IPW outcome supports gaussian, binomial (logit) and poisson (log) families",call.=FALSE)
  estimand<-match.arg(estimand,c("ATE","ATT","ATC"))
  if(!is.logical(stabilize)||length(stabilize)!=1L||is.na(stabilize))stop("stabilize must be TRUE or FALSE",call.=FALSE)
  if(stabilize&&estimand!="ATE")stop("Stabilized weights are defined here for the ATE",call.=FALSE)
  outcome<-stats::as.formula(outcome);treatment<-stats::as.formula(treatment)
  if(attr(stats::terms(treatment),"response")!=1L)stop("The treatment formula needs the treatment as response",call.=FALSE)
  # Weighted likelihood outcomes propagate the propensity radius through their
  # curvature as well, so they start from a tighter propensity certificate. A
  # 1e-16 link tolerance reaches the local predictor floor in one precise round.
  goal<-if(!is.null(control$propensity_goal))control$propensity_goal else if(kind=="gaussian identity")1e-11 else 3e-13
  options<-list(precise=TRUE,auxiliary=outcome,tolerance=if(kind=="gaussian identity")1e-14 else 1e-16)
  for(attempt in 1:3) {
    message("Fitting the propensity model.")
    ps<-.vert_binomial(treatment,data,NULL,subset,NULL,list(certificate_goal=goal),conns,na.action,model_options=options)
    ipw<-list(formula=treatment,coefficients=ps$coefficients,estimand=estimand,radius=ps$score.error)
    if(stabilize) {
      s<-ps$response.share
      if(!(s$share>0&&s$share<1))stop("Stabilized weights need both treated and control rows",call.=FALSE)
      ipw<-c(ipw,list(share=s$share,share_error=s$error,count=s$count,mass=s$mass))
    }
    message("Fitting the weighted outcome model.")
    fit<-tryCatch(switch(kind,
      "gaussian identity"=.vert_ipw_gaussian(outcome,data,subset,na.action,conns,ipw),
      "binomial logit"=.vert_binomial(outcome,data,NULL,subset,NULL,control,conns,na.action,model_options=list(ipw=ipw,precise=TRUE)),
      "poisson log"=.vert_poisson(outcome,data,NULL,subset,NULL,control,conns,na.action,model_options=list(ipw=ipw))),
      dsvert_ipw_precision=function(e)e)
    if(!inherits(fit,"dsvert_ipw_precision"))break
    if(attempt==3L)stop("The propensity certificate could not support the outcome error bound",call.=FALSE)
    goal<-min(goal/10,ps$score.error*fit$factor)
    # Warm restart at the reached precision from the fitted coefficients.
    options$fraction<-ps$fraction;options$tolerance<-ps$tolerance/16;options$start<-ps$coefficients
    message("Refitting the propensity model with a tighter certificate for the outcome weights.")
  }
  if(!identical(fit$revisions,ps$revisions))stop("Model data changed between the propensity and outcome fits; restart the analysis",call.=FALSE)
  fit$call<-call("glm",formula=outcome,family=call(family$family),weights=quote(ipw))
  ps$call<-call("glm",formula=treatment,family=quote(binomial))
  structure(list(propensity=ps,outcome=fit,estimand=estimand,stabilize=stabilize,
    coefficients=fit$coefficients,call=match.call()),class="dsvert_ipw")
}

coef.dsvert_ipw <- function(object,...)object$outcome$coefficients
vcov.dsvert_ipw <- function(object,...)object$outcome$covariance
nobs.dsvert_ipw <- function(object,...)object$outcome$nobs
summary.dsvert_ipw <- function(object,...)summary(object$outcome,...)
print.dsvert_ipw <- function(x,...) {
  cat("Inverse-probability-weighted ",x$outcome$family$family," model (",x$estimand,
    if(isTRUE(x$stabilize))", stabilized","), ",x$outcome$nobs," rows\n\nPropensity coefficients:\n",sep="")
  print(x$propensity$coefficients,...)
  cat("\nOutcome coefficients:\n");print(stats::coef(summary(x$outcome)),...)
  invisible(x)
}
