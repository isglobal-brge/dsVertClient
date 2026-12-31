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
  value<-switch(ipw$estimand,ATE=v[1]-sum(v[-1]),ATT=sum(v),ATC=-sum(v))
  error<-sum(e)+n*(3*predictor_error+if(ipw$estimand=="ATE")z$function_error[["softplus"]] else 0)
  if(!is.null(ipw$share)) {
    value<-value+ipw$count*log(ipw$share)+(ipw$mass-ipw$count)*log1p(-ipw$share)
    error<-error+n*ipw$share_error/(min(ipw$share,1-ipw$share)-ipw$share_error)
  }
  list(value=unname(value),error=unname(error),traffic=z$traffic,profiles=z$profiles)
}

# With W*=W(I+D), ||D||<=e, the weighted normal equations give
# ||b*-b||_G <= e/(1-e) sqrt(RSS), G=X'WX. Hence each coefficient is
# bounded by e/(1-e) sqrt(RSS * (G^-1)[j,j]). This energy-norm bound is
# invariant to centring/scaling and avoids multiplying two loose matrix norms.
.vert_ipw_gaussian_bound <- function(m,fit,response,predictors,intercept,e,quantization=NULL) {
  if(e==0)return(list(coef=0,se=0,deviance=0))
  relative<-e/(1-e);rss<-fit$deviance
  er<-if(is.null(quantization))0 else quantization$deviance
  es<-if(is.null(quantization))0 else quantization$se
  df<-m$n-length(predictors)-as.integer(intercept)
  ratio<-if(rss>er)(rss+er)/(rss-er) else if(rss==0&&er==0)0 else Inf
  # V=(RSS/df)G^-1; use the already certified reported-unit SE upper bound.
  se<-max(fit$se)+es
  coef<-if(!is.finite(ratio)||!is.finite(se))Inf else
    (1+64*.Machine$double.eps)*relative*se*sqrt(df*ratio)
  list(coef=coef,se=(1+1e-6)*se*((1+e)/(1-e)-1),deviance=(1+1e-6)*relative*(rss+er))
}

.vert_ipw_gaussian <- function(outcome,data,subset,na.action,conns,ipw,weights=NULL) {
  fraction<-36L;traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list();value<-NULL
  close<-function(value)if(!is.null(value$model)) {
    try(.vert_model_call(conns,data,value$model,"close"),silent=TRUE)
    try(.vert_request(conns,call("vertCloseDS",session=value$plan$session)),silent=TRUE)
  }
  on.exit(close(value),add=TRUE)
  refine<-.vert_refinement("The weighted Gaussian fit",8L)
  repeat {
    refine()
    value<-.vert_protected_moments(outcome,data,conns,subset,fraction,weights=weights,mode="score-gram",retain=TRUE,normalize="moments",na.action=na.action,ipw=ipw)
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
  weights<-.vert_ipw_gaussian_bound(m,fit,columns[1],columns[-1],intercept,e,error)
  if(weights$coef>2.5e-9||weights$se>2.5e-9).vert_ipw_precision(max(1e-4,min(.1,6e-10/max(weights$coef,weights$se))))
  message("Computing the propensity log-weights for the Gaussian likelihood.")
  logw<-.vert_ipw_logweights(value,ipw,data,conns,fraction,m$n)
  traffic<-Map(`+`,traffic,logw$traffic[names(traffic)]);profiles<-c(profiles,logw$profiles)
  # The used log-weights differ from the exact ones by at most log(1+e) per row.
  logw_error<-logw$error+m$n*log1p(e)
  # glm's Gaussian AIC subtracts sum(log prior weights): user weights times IPW weights.
  fit$aic<-fit$nobs*(log(2*pi*fit$deviance/fit$nobs)+1)+2*(fit$rank+1)-logw$value-attr(m,"log_weights")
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
#' @param weights Optional positive integer weights (one variable at one owner): the
#'   propensity model is \code{glm(treatment, binomial, weights = weights)} and the
#'   outcome uses \code{weights * ipw}, as sampling weights in WeightIt.
#' @param robust Also compute the HC0 sandwich covariance of the weighted outcome,
#'   as \code{sandwich::sandwich} on the weighted glm; \code{vcov(fit, type =
#'   "robust")} returns it. For a binary outcome its standard errors are
#'   certified within 1e-8 (\code{robust.se.error}).
#' @param subset,na.action Row selection and missing-value action for both models.
#' @param control Optimizer settings passed to the outcome model.
#' @param datasources DataSHIELD connections.
#' @param stacked Standard errors that also account for the propensity fit, from
#'   the stacked estimating equations of both models (M-estimation sandwich;
#'   binary outcome, unstabilized ATE); \code{vcov(fit, type = "stacked")}.
#' @return An object of class \code{dsvert_ipw} with the \code{propensity} and
#'   \code{outcome} fits.
#' @export
ds.vert.ipw <- function(outcome,treatment,data=NULL,family=stats::gaussian(),estimand="ATE",
                        stabilize=FALSE,weights=NULL,robust=FALSE,subset=NULL,na.action=NULL,control=list(),datasources=NULL,
                        stacked=FALSE) {
  conns<-.dsvert_datasources(datasources);na.action<-.vert_na_action(na.action)
  if(!length(conns)%in%2:3)stop("IPW needs two or three owners",call.=FALSE)
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  kind<-paste(family$family,family$link)
  if(!kind%in%c("gaussian identity","binomial logit","poisson log"))
    stop("The IPW outcome supports gaussian, binomial (logit) and poisson (log) families",call.=FALSE)
  if(length(conns)==3L&&(kind=="poisson log"||robust||stacked))
    stop("Three-owner IPW currently supports model-based Gaussian and binomial outcomes",call.=FALSE)
  estimand<-match.arg(estimand,c("ATE","ATT","ATC"))
  if(!is.null(weights)&&(!is.character(weights)||length(weights)!=1L||!nzchar(weights)))
    stop("Name one weight variable with weights=",call.=FALSE)
  if(!is.logical(stabilize)||length(stabilize)!=1L||is.na(stabilize))stop("stabilize must be TRUE or FALSE",call.=FALSE)
  if(!is.logical(robust)||length(robust)!=1L||is.na(robust))stop("robust must be TRUE or FALSE",call.=FALSE)
  if(!is.logical(stacked)||length(stacked)!=1L||is.na(stacked))stop("stacked must be TRUE or FALSE",call.=FALSE)
  if(stacked&&(kind!="binomial logit"||estimand!="ATE"||stabilize))
    stop("Stacked standard errors are available for unstabilized ATE weights of a binary outcome",call.=FALSE)
  if(stabilize&&estimand!="ATE")stop("Stabilized weights are defined here for the ATE",call.=FALSE)
  outcome<-stats::as.formula(outcome);treatment<-stats::as.formula(treatment)
  if(attr(stats::terms(treatment),"response")!=1L)stop("The treatment formula needs the treatment as response",call.=FALSE)
  # Weighted likelihood outcomes propagate the propensity radius through their
  # curvature as well, so they start from a tighter propensity target, one that
  # a single precise round usually reaches; a refit tightens it when needed.
  goal<-if(!is.null(control$propensity_goal))control$propensity_goal else if(kind=="gaussian identity")1e-11 else 3e-12
  options<-list(precise=TRUE,auxiliary=outcome)
  if(length(conns)==3L){options$fraction<-52L;options$tolerance<-1e-13}
  for(attempt in 1:3) {
    message("Fitting the propensity model.")
    ps<-.vert_binomial(treatment,data,weights,subset,NULL,list(certificate_goal=goal),conns,na.action,model_options=options)
    ipw<-list(formula=treatment,coefficients=ps$coefficients,estimand=estimand,radius=ps$score.error)
    if(!robust&&!stacked&&!is.null(ps$coordinates)) {
      ipw$coordinates<-ps$coordinates;ipw$coordinate.coefficients<-ps$coordinate.coefficients
      ipw$radius<-ps$coordinate.error
    }
    if(stabilize) {
      s<-ps$response.share
      if(!(s$share>0&&s$share<1))stop("Stabilized weights need both treated and control rows",call.=FALSE)
      ipw<-c(ipw,list(share=s$share,share_error=s$error,count=s$count,mass=s$mass))
    }
    message("Fitting the weighted outcome model.")
    outcome_options<-list(ipw=ipw,precise=TRUE)
    if(length(conns)==3L) {
      # Precise local predictors remain necessary for weight propagation.
      # The outcome's initial accumulation need not inherit the propensity's
      # much tighter coefficient target. Its complete certificate and the
      # ordinary precision-refinement fallback decide acceptance below.
      outcome_options$fraction<-48L;outcome_options$tolerance<-1e-10
    }
    fit<-tryCatch(switch(kind,
      "gaussian identity"=.vert_ipw_gaussian(outcome,data,subset,na.action,conns,ipw,weights),
      "binomial logit"=.vert_binomial(outcome,data,weights,subset,NULL,control,conns,na.action,model_options=outcome_options),
      "poisson log"=.vert_poisson(outcome,data,weights,subset,NULL,control,conns,na.action,model_options=list(ipw=ipw))),
      dsvert_ipw_precision=function(e)e)
    if(!inherits(fit,"dsvert_ipw_precision"))break
    if(attempt==3L)stop("The propensity certificate could not support the outcome error bound. Check for nearly redundant propensity columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    goal<-min(goal/10,ps$score.error*fit$factor)
    # Warm restart at the reached precision from the fitted coefficients.
    options$fraction<-ps$fraction+4L;options$tolerance<-ps$tolerance/16;options$start<-ps$coefficients
    message("Refitting the propensity model with a tighter certificate for the outcome weights.")
  }
  if(!identical(fit$revisions,ps$revisions))stop("Model data changed between the propensity and outcome fits; restart the analysis",call.=FALSE)
  passes<-if(kind=="binomial logit"&&(robust||stacked)) {
    message("Computing the protected meat",if(stacked)" and stacked derivatives"," of the weighted outcome.")
    .vert_logistic_passes(fit,outcome,data,weights,subset,na.action,conns,ipw,stack=stacked)
  }
  if(stacked) {
    message("Computing the propensity meat for stacked standard errors.")
    pp<-.vert_logistic_passes(ps,treatment,data,weights,subset,na.action,conns,NULL,auxiliary=outcome)
    st<-.vert_ipw_stacked(fit,ps,passes,pp)
    if(!st$valid)stop("The stacked standard errors could not be certified within 1e-8",call.=FALSE)
    fit$stacked.covariance<-st$covariance;fit$stacked.se<-st$se;fit$stacked.se.error<-st$se.error
    fit$traffic<-Map(`+`,fit$traffic,passes$traffic[names(fit$traffic)])
    fit$traffic<-Map(`+`,fit$traffic,pp$traffic[names(fit$traffic)])
    fit$stacked.scope<-"Stacked M-estimation sandwich of the propensity and weighted outcome scores; quantization, link approximation, coefficient and weight errors bounded"
  }
  if(robust) {
    message("Computing the robust (sandwich) covariance of the weighted outcome.")
    r<-if(kind=="binomial logit").vert_ipw_binomial_meat(fit,outcome,data,weights,subset,na.action,conns,ipw,passes=passes) else
      .vert_ipw_meat(fit,ps,ipw,outcome,treatment,data,weights,subset,na.action,conns,kind)
    if(kind=="binomial logit"&&stacked)r$traffic<-lapply(r$traffic,function(x)0)
    if(kind=="binomial logit"&&!isTRUE(r$valid))
      stop("The robust standard errors could not be certified within 1e-8",call.=FALSE)
    fit$robust.covariance<-r$covariance;fit$robust.se<-r$se;fit$robust.meat<-r$meat;fit$robust.se.error<-r$se.error
    fit$traffic<-Map(`+`,fit$traffic,r$traffic[names(fit$traffic)])
    fit$robust.scope<-if(kind=="binomial logit")
      "HC0 sandwich of the weighted outcome given the weights (propensity estimation not propagated); quantization, link approximation, coefficient and weight errors bounded" else
      "HC0 sandwich of the weighted outcome given the weights (propensity estimation not propagated); protected quantization only"
  }
  fit$call<-call("glm",formula=outcome,family=call(family$family),weights=if(is.null(weights))quote(ipw) else call("*",as.name(weights),quote(ipw)))
  ps$call<-if(is.null(weights))call("glm",formula=treatment,family=quote(binomial)) else
    call("glm",formula=treatment,family=quote(binomial),weights=as.name(weights))
  structure(list(propensity=ps,outcome=fit,estimand=estimand,stabilize=stabilize,
    coefficients=fit$coefficients,call=match.call()),class="dsvert_ipw")
}

coef.dsvert_ipw <- function(object,...)object$outcome$coefficients
vcov.dsvert_ipw <- function(object,type=c("model","robust","stacked"),...) {
  type<-match.arg(type)
  if(type=="robust"&&is.null(object$outcome$robust.covariance))stop("Fit with robust = TRUE for the sandwich covariance",call.=FALSE)
  if(type=="stacked"&&is.null(object$outcome$stacked.covariance))stop("Fit with stacked = TRUE for the stacked covariance",call.=FALSE)
  switch(type,robust=object$outcome$robust.covariance,stacked=object$outcome$stacked.covariance,object$outcome$covariance)
}
nobs.dsvert_ipw <- function(object,...)object$outcome$nobs
summary.dsvert_ipw <- function(object,...)summary(object$outcome,...)
print.dsvert_ipw <- function(x,...) {
  cat("Inverse-probability-weighted ",x$outcome$family$family," model (",x$estimand,
    if(isTRUE(x$stabilize))", stabilized","), ",x$outcome$nobs," rows\n\nPropensity coefficients:\n",sep="")
  print(x$propensity$coefficients,...)
  cat("\nOutcome coefficients:\n");print(stats::coef(summary(x$outcome)),...)
  invisible(x)
}

# Robust (HC0) covariance of the weighted outcome, as sandwich::sandwich(glm(
# outcome, weights = w)): bread B = (X'WX)^-1 from the fit and meat
# M = sum_i w_i^2 r_i^2 x_i x_i'. The meat is the Gram of the columns w r x_j,
# each a sum of products of one local expression per owner (propensity weight
# terms at public coefficients, residual parts at the released outcome
# coefficients), so only that Gram is released; rows stay at their owners.
.vert_ipw_design_parts <- function(formula,coefficients,schema) {
  terms<-stats::terms(stats::as.formula(formula));labels<-attr(terms,"term.labels")
  recipe<-.vert_model_recipe(stats::as.formula(formula),schema)
  variables<-vapply(as.list(attr(terms,"variables"))[-1L],function(e)paste(deparse(e),collapse=""),character(1))
  lookup<-function(label){i<-match(label,variables);if(is.na(i))stop("Robust standard errors need main-effect design terms",call.=FALSE);recipe$expressions[[i]]}
  out<-list();names<-names(coefficients)
  for(name in names) {
    if(name=="(Intercept)"){out[[name]]<-list(text="1",site=NA_character_);next}
    hit<-labels[vapply(labels,function(l)startsWith(name,l),logical(1))]
    if(!length(hit))stop("Robust standard errors need main-effect design terms",call.=FALSE)
    label<-hit[which.max(nchar(hit))];e<-lookup(label)
    text<-if(name==label)paste0("(",e$text,")") else
      paste0("as.numeric((",e$text,") == ",deparse(substring(name,nchar(label)+1L)),")")
    out[[name]]<-list(text=text,site=e$site)
  }
  offsets<-lapply(recipe$expressions[attr(terms,"offset")],function(e)list(text=paste0("(",e$text,")"),site=e$site))
  response<-if(attr(terms,"response")==1L)recipe$expressions[[1]] else NULL
  list(columns=out,offsets=offsets,response=response)
}

.vert_ipw_predictor_text <- function(parts,coefficients,site,first) {
  number<-function(v)paste0("(",formatC(v,digits=17,format="g"),")")
  pieces<-character()
  for(name in names(coefficients)) {
    col<-parts$columns[[name]]
    own<-if(is.na(col$site))first else identical(col$site,site)
    if(own)pieces<-c(pieces,if(name=="(Intercept)")number(coefficients[[name]]) else paste0(number(coefficients[[name]]),"*",col$text))
  }
  for(o in parts$offsets)if(identical(o$site,site))pieces<-c(pieces,o$text)
  if(length(pieces))paste0("(",paste(pieces,collapse="+"),")") else "0"
}

.vert_ipw_meat <- function(fit,ps,ipw,outcome,treatment,data,weights,subset,na.action,conns,kind) {
  model<-paste0("model-",paste(format(openssl::rand_bytes(16)),collapse=""))
  schema<-.vert_model_call(conns,data,model,"schema");sites<-names(conns)
  out<-.vert_ipw_design_parts(outcome,fit$coefficients,schema);prop<-.vert_ipw_design_parts(treatment,ps$coefficients,schema)
  if(is.null(out$response)||is.null(prop$response))stop("Robust standard errors need both responses",call.=FALSE)
  tsite<-prop$response$site;ysite<-out$response$site;other<-setdiff(sites,tsite)
  t<-paste0("(",prop$response$text,")");a<-ps$coefficients
  eta<-setNames(lapply(sites,function(s).vert_ipw_predictor_text(prop,a,s,s==tsite)),sites)
  share<-ipw$share;number<-function(v)paste0("(",formatC(v,digits=17,format="g"),")")
  # Weight terms c(T) exp(k eta) as (treatment-owner part, other-owner part).
  coef<-switch(ipw$estimand,
    ATE=if(is.null(share))list(`0`="1",`-1`=t,`1`=paste0("(1-",t,")")) else
      list(`0`=paste0("(",number(share),"*",t,"+",number(1-share),"*(1-",t,"))"),`-1`=paste0(number(share),"*",t),`1`=paste0(number(1-share),"*(1-",t,")")),
    ATT=list(`0`=t,`1`=paste0("(1-",t,")")),ATC=list(`0`=paste0("(1-",t,")"),`-1`=t))
  weight_terms<-lapply(names(coef),function(k) {
    k<-as.integer(k);part<-function(s)if(k==0L)character() else paste0("exp(",if(k<0)"-" else "",eta[[s]],")")
    setNames(lapply(sites,function(s)c(if(s==tsite)coef[[as.character(k)]],part(s))),sites)
  })
  # Residual parts r = y - mu, one local product each.
  b<-fit$coefficients
  residual<-if(kind=="gaussian identity") {
    fitted<-setNames(lapply(sites,function(s).vert_ipw_predictor_text(out,b,s,s==ysite)),sites)
    parts<-list(list(sign=1,parts=setNames(lapply(sites,function(s)if(s==ysite)paste0("((",out$response$text,")-",fitted[[s]],")") else character()),sites)))
    for(o in setdiff(sites,ysite))if(fitted[[o]]!="0")
      parts<-c(parts,list(list(sign=-1,parts=setNames(lapply(sites,function(s)if(s==o)fitted[[s]] else character()),sites))))
    parts
  } else {
    linear<-setNames(lapply(sites,function(s).vert_ipw_predictor_text(out,b,s,s==ysite)),sites)
    list(list(sign=1,parts=setNames(lapply(sites,function(s)if(s==ysite)paste0("(",out$response$text,")") else character()),sites)),
      list(sign=-1,parts=setNames(lapply(sites,function(s)paste0("exp(",linear[[s]],")")),sites)))
  }
  # A constant column at an owner without a factor in a product, by a qualified local column.
  anchor<-setNames(lapply(sites,function(s)schema[[s]]$columns[1]),sites)
  local<-function(factors,s){factors<-factors[factors!="1"]
    if(length(factors))paste0("I(",paste(factors,collapse="*"),")") else paste0("one(`",s,"`$`",anchor[[s]],"`)")}
  labels<-character();signs<-numeric();owner<-character()
  for(j in names(b)) {
    col<-out$columns[[j]]
    for(w in weight_terms)for(r in residual) {
      factors<-lapply(sites,function(s)c(w[[s]],r$parts[[s]],if(!is.na(col$site)&&col$site==s)col$text))
      labels<-c(labels,paste(vapply(seq_along(sites),function(i)local(factors[[i]],sites[i]),character(1)),collapse=":"))
      signs<-c(signs,r$sign);owner<-c(owner,j)
    }
  }
  if(anyDuplicated(labels))stop("Repeated robust meat column",call.=FALSE)
  formula<-stats::as.formula(paste("~",paste(labels,collapse=" + "),"- 1"),env=baseenv())
  square<-if(is.null(weights))NULL else paste0("I((",weights,")^2)")
  moments<-.vert_protected_moments(formula,data,conns,subset,fraction=52L,weights=square,mode="gram",na.action=na.action)
  m<-moments$moments
  if(m$n!=fit$nobs)stop("The robust meat used different rows from the outcome fit",call.=FALSE)
  raw<-m$scatter+m$mass*outer(m$center,m$center)
  if(nrow(raw)!=length(labels))stop("Unexpected robust meat layout",call.=FALSE)
  A<-matrix(0,length(labels),length(b));A[cbind(seq_along(labels),match(owner,names(b)))]<-signs
  meat<-crossprod(A,raw%*%A);dimnames(meat)<-list(names(b),names(b))
  bread<-if(kind=="gaussian identity")fit$covariance/fit$dispersion else fit$covariance
  V<-bread%*%meat%*%bread;V<-(V+t(V))/2
  list(covariance=V,se=sqrt(diag(V)),meat=meat,bread=bread,traffic=attr(m,"traffic"),columns=length(labels))
}

# HC0 sandwich of a weighted logistic outcome, as sandwich::sandwich on
# glm(outcome, binomial, weights = w): bread B = (X'W mu(1-mu) X)^-1 (the
# certified fit's covariance) and meat M = sum_i w_i^2 (y_i - mu_i)^2 x_i x_i'
# from one protected pass at the outcome coefficients. Exact against computed
# point (exact weights and coefficients, t = R r): every row of the meat
# scales by a factor in [c1, c2] = [(1-e)^2 e^-2t, (1+e)^2 e^2t] (y - mu moves
# by e^+-|dt| in ratio) and the information by [(1-e) e^-t, (1+e) e^t], so
# B* = B^1/2 (I+F) B^1/2 with ||F|| <= phi. For u = B^1/2 e_j:
# |V*_jj - V_jj| <= max(c2-1, 1-c1) V_jj + (2 phi + phi^2) c2 lambda_max(BM) B_jj,
# and V at the computed point is within the meat's quantization and link
# error and the bread's same-point inversion bound of the computed product.
.vert_ipw_robust_bound <- function(bread,same,meat,meat_error,radius,row_bound,weight_error) {
  two<-function(x)norm(as.matrix(x),"2");eps<-.Machine$double.eps;p<-nrow(meat)
  V<-bread%*%meat%*%bread;V<-(V+t(V))/2;v<-diag(V)
  if(any(!is.finite(c(same,radius,row_bound,weight_error,meat_error)))||weight_error>=1||same<0)
    return(list(covariance=V,error=Inf,se=Inf))
  t<-row_bound*radius;e<-weight_error
  c1<-(1-e)^2*exp(-2*t);c2<-(1+e)^2*exp(2*t);rel<-max(c2-1,1-c1)
  phi<-max(exp(t)/(1-e)-1,1-exp(-t)/(1+e))
  d1<-max(rowSums(meat_error));nB<-two(bread);nM<-two(meat)
  computed<-nB^2*d1+2*same*(nM+d1)*nB+same^2*(nM+d1)+4*p*eps*nB^2*nM
  # lambda_max(B_c M_c) <= lambda_max((B+sI)(M+d1 I)) for B_c <= B+sI, M_c <= M+d1 I.
  ev<-eigen(bread+same*diag(p),symmetric=TRUE);root<-ev$vectors%*%(sqrt(pmax(ev$values,0))*t(ev$vectors))
  K<-max(eigen(root%*%(meat+d1*diag(p))%*%root,symmetric=TRUE,only.values=TRUE)$values)*(1+1e-10)
  dV<-computed+rel*(v+computed)+(2*phi+phi^2)*c2*K*(diag(bread)+same)
  se<-max(ifelse(v>dV,dV/(sqrt(v)+sqrt(pmax(0,v-dV))),sqrt(dV)))
  list(covariance=V,error=dV,se=se)
}

# Protected passes of a precise logistic model at its coefficients: the meat
# with its entrywise error (quantization, link approximation, the owners'
# predictor error) and weighted squares, and optionally the stacked
# cross derivatives of an ATE-weighted outcome.
.vert_logistic_passes <- function(fit,formula,data,weights,subset,na.action,conns,ipw=NULL,auxiliary=NULL,stack=FALSE) {
  base<-.vert_protected_moments(formula,data,conns,subset,fit$fraction,family="binomial",weights=weights,
    mode="score-gram",retain=TRUE,na.action=na.action,ipw=ipw,precise=TRUE,auxiliary=auxiliary)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  if(!identical(lapply(base$prepared,`[[`,"revision"),fit$revisions))stop("Model data changed during the robust pass; restart the analysis",call.=FALSE)
  beta<-unname(fit$coefficients);p<-length(beta);names<-names(fit$coefficients);traffic<-NULL
  bands<-.vert_model_call(conns,data,base$model,"bands",list(coefficients=as.list(beta)))
  radius<-vapply(bands,`[[`,numeric(1),"radius");predictor_error<-sum(vapply(bands,`[[`,numeric(1),"predictor_error"))
  row_bound<-max(fit$row.bound,sqrt(sum(vapply(bands,`[[`,numeric(1),"design_radius")^2)))
  tolerance<-1e-14
  pass<-function(kind) {
    series<-.vert_model_call(conns[1],data,base$model,"series",list(coefficients=as.list(beta),kind=kind,
      radius=as.list(radius),tolerance=tolerance))[[1]]$series
    z<-.vert_score_pass(base,beta,kind,data,conns,fit$fraction,list(radius=as.list(radius),tolerance=tolerance,series=series))
    traffic<<-if(is.null(traffic))z$traffic else Map(`+`,traffic,z$traffic[names(traffic)]);z
  }
  z<-pass("meat")
  # The owners' predictors are off by at most predictor_error in t; mu and
  # mu(1-mu) change by at most a quarter of that.
  fe<-sum(z$function_error[c("mean","information")])+.5*predictor_error
  pairs<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE);np<-length(pairs)
  if(length(z$value)!=np+p)stop("Unexpected robust meat layout",call.=FALSE)
  meat<-error<-matrix(0,p,p,dimnames=list(names,names))
  squares<-z$value[np+seq_len(p)]+z$error[np+seq_len(p)]
  for(k in seq_along(pairs)) {
    ij<-pairs[[k]];meat[ij[1],ij[2]]<-meat[ij[2],ij[1]]<-z$value[k]
    error[ij[1],ij[2]]<-error[ij[2],ij[1]]<-z$error[k]+fe*sqrt(squares[ij[1]]*squares[ij[2]])
  }
  out<-list(meat=meat,error=error,squares=squares,row_bound=row_bound,traffic=traffic,predictor_error=predictor_error)
  if(stack) {
    z<-pass("stack");q<-length(ipw$coefficients);powers<-if(is.null(weights))1L else 1:2
    np2<-p*(p+1)/2;nq2<-q*(q+1)/2
    if(length(z$value)!=length(powers)*(p*q+p+q+q*np2+p*nq2))stop("Unexpected stacked layout",call.=FALSE)
    fm<-z$function_error[["mean"]]+.25*predictor_error;fi<-z$function_error[["information"]]+.25*predictor_error
    at<-0L;out$D<-list();take<-function(k){i<-at+seq_len(k);at<<-at+k;list(value=z$value[i],error=z$error[i])}
    for(k in powers) {
      d<-take(p*q);sx<-take(p);sz<-take(q);tt<-take(q*np2);ww<-take(p*nq2)
      # ||T[a,b,.]|| and ||W[a,b,.]|| with each entry's own error added.
      tn<-wn<-matrix(0,p,q);index<-0L
      for(b in seq_len(q)) {
        Tb<-Te<-matrix(0,p,p)
        for(a in seq_len(p))for(c in seq_len(a)){index<-index+1L;Tb[a,c]<-Tb[c,a]<-tt$value[index];Te[a,c]<-Te[c,a]<-tt$error[index]}
        tn[,b]<-sqrt(rowSums((abs(Tb)+Te)^2))
      }
      index<-0L;Wv<-We<-array(0,c(p,q,q))
      for(b in seq_len(q))for(c in seq_len(b))for(a in seq_len(p)){index<-index+1L
        Wv[a,b,c]<-Wv[a,c,b]<-ww$value[index];We[a,b,c]<-We[a,c,b]<-ww$error[index]}
      for(a in seq_len(p))for(b in seq_len(q))wn[a,b]<-sqrt(sum((abs(Wv[a,b,])+We[a,b,])^2))
      mass<-sqrt(outer(sx$value+sx$error,sz$value+sz$error))
      out$D[[k]]<-list(value=matrix(d$value,p,q),quantization=matrix(d$error,p,q),mass=mass,mean_error=fm,
        information_error=fi,outcome_slope=tn,propensity_slope=wn)
    }
    if(length(powers)==1L)out$D[[2]]<-out$D[[1]]
  }
  out
}

# 2-norm bound of exact minus computed meat: its entrywise errors, the
# coefficient radius r moving each (y - mu)^2 by at most R r / 2, and exact
# weights scaling each row by (1 + d)^2, |d| <= e.
.vert_meat_error <- function(passes,radius,weight_error) {
  d1<-max(rowSums(passes$error));d2<-passes$row_bound*radius/2*sum(passes$squares)
  d1+d2+(2*weight_error+weight_error^2)*(norm(passes$meat,"2")+d1+d2)
}

.vert_ipw_binomial_meat <- function(fit,outcome,data,weights,subset,na.action,conns,ipw,goal=1e-8,
                                    passes=.vert_logistic_passes(fit,outcome,data,weights,subset,na.action,conns,ipw)) {
  bound<-.vert_ipw_robust_bound(fit$covariance,fit$covariance.same,passes$meat,passes$error,fit$score.error,
    passes$row_bound,fit$weight.error)
  list(covariance=bound$covariance,se=sqrt(diag(bound$covariance)),se.error=bound$se,meat=passes$meat,traffic=passes$traffic,
    valid=isTRUE(is.finite(bound$se)&&bound$se<=goal))
}

# Stacked estimating equations for an ATE-weighted logistic outcome: with
# psi1 = u (T - e) z (propensity) and psi2 = u v (y - mu) x (outcome),
# A = [[-I_ps, 0], [D_1, -I_out]] and B the scores' cross products, the beta
# block of A^-1 B A^-T is B_o Q B_o, Q = M_out + R, R = D_1 P M_ps P D_1' -
# D_1 P D_2' - D_2 P D_1', with B_o and P the certified inverse informations,
# M the meats and D_k = sum u^k (dv/deta)(y - mu) x z' (v (T - e) = -dv/deta
# for ATE weights). The outer bread and M_out move by the relative factors of
# the robust bound; P, M_ps, the D_k and so R carry 2-norm bounds, and a
# product of factors within e_i of norms n_i is within prod(n_i+e_i)-prod(n_i).
.vert_ipw_stacked <- function(fit,ps,outcome_passes,propensity_passes,goal=1e-8) {
  two<-function(x)norm(as.matrix(x),"2");eps<-.Machine$double.eps
  fail<-function(V)list(covariance=V,se=sqrt(pmax(diag(V),0)),se.error=Inf,valid=FALSE)
  # A product moves, to first order, by each factor's error times the norms of
  # the products to its left and right; higher orders keep the crude bound.
  term<-function(mats,errors) {
    n<-vapply(mats,two,numeric(1));k<-length(mats)
    left<-function(i)if(i<=1L)1 else two(Reduce(`%*%`,mats[seq_len(i-1L)]))
    right<-function(i)if(i>=k)1 else two(Reduce(`%*%`,mats[seq.int(i+1L,k)]))
    first<-sum(vapply(seq_len(k),function(i)errors[i]*left(i)*right(i),numeric(1)))
    rest<-prod(n+errors)-prod(n)-sum(vapply(seq_len(k),function(i)errors[i]*prod(n[-i]),numeric(1)))
    list(value=Reduce(`%*%`,mats),error=first+max(0,rest))
  }
  e<-fit$weight.error;Bo<-fit$covariance;so<-fit$covariance.same;P<-ps$covariance;sp<-ps$covariance.same
  Mo<-outcome_passes$meat;Mp<-propensity_passes$meat;p<-nrow(Bo)
  local<-fit$ipw.local;Rz<-fit$ipw.design.radius
  if(any(!is.finite(c(e,so,sp,fit$score.error,ps$score.error,local,Rz)))||length(local)!=1L||e>=1)return(fail(Bo%*%Mo%*%Bo))
  r<-fit$score.error;ra<-ps$score.error;R<-outcome_passes$row_bound;tau<-log1p(e)
  D<-lapply(outcome_passes$D,function(d) {
    # First order in the coefficients through the derivative tensors T and W
    # (signed sums), the second order through row bounds (|mu''| <= 0.0962,
    # |exp(x) - 1 - x| <= x^2 e^|x|/2), the owners' local predictor error and
    # the link series.
    entry<-d$quantization+d$mean_error*d$mass+r*(d$outcome_slope+d$information_error*R*d$mass)+
      .0481*r^2*R^2*d$mass+ra*(d$propensity_slope+d$mean_error*Rz*d$mass)+(local+tau^2*exp(tau)/2+e*R*r/4)*d$mass
    list(value=d$value,error=sqrt(sum(entry^2)))
  })
  # Propensity pieces: inverse information and meat move by e^+-t_ps and e^+-2t_ps.
  tp<-propensity_passes$row_bound*ps$score.error
  eP<-sp+expm1(tp)*(two(P)+sp)
  d1p<-max(rowSums(propensity_passes$error));eMp<-d1p+expm1(2*tp)*(two(Mp)+d1p)
  t1<-term(list(D[[1]]$value,P,Mp,P,t(D[[1]]$value)),c(D[[1]]$error,eP,eMp,eP,D[[1]]$error))
  t2<-term(list(D[[1]]$value,P,t(D[[2]]$value)),c(D[[1]]$error,eP,D[[2]]$error))
  R<-t1$value-t2$value-t(t2$value);eR<-t1$error+2*t2$error;Q<-Mo+R
  V<-Bo%*%Q%*%Bo;V<-(V+t(V))/2;v<-diag(V);hc0<-diag(Bo%*%Mo%*%Bo)
  # Outer factors: the relative bounds of the robust sandwich.
  to<-outcome_passes$row_bound*fit$score.error
  c1<-(1-e)^2*exp(-2*to);c2<-(1+e)^2*exp(2*to);rel<-max(c2-1,1-c1)
  phi<-max(exp(to)/(1-e)-1,1-exp(-to)/(1+e))
  d1o<-max(rowSums(outcome_passes$error));nB<-two(Bo);nM<-two(Mo);nR<-two(R)
  computed<-nB^2*d1o+2*so*(nM+d1o)*nB+so^2*(nM+d1o)
  dR<-(nB+so)^2*(nR+eR)-nB^2*nR
  eQ<-d1o+rel*(nM+d1o)+eR
  ev<-eigen(Bo+so*diag(p),symmetric=TRUE);root<-ev$vectors%*%(sqrt(pmax(ev$values,0))*t(ev$vectors))
  K<-max(eigen(root%*%(Q+eQ*diag(p))%*%root,symmetric=TRUE,only.values=TRUE)$values)*(1+1e-10)
  dV<-(2*phi+phi^2)*c2*K*(diag(Bo)+so)+rel*(hc0+computed)+computed+dR+8*p*eps*nB^2*(nM+nR)
  if(any(!is.finite(c(dV,v)))||any(v<=0))return(fail(V))
  se<-max(ifelse(v>dV,dV/(sqrt(v)+sqrt(pmax(0,v-dV))),sqrt(dV)))
  dimnames(V)<-dimnames(Bo)
  list(covariance=V,se=sqrt(v),se.error=se,valid=isTRUE(se<=goal))
}
