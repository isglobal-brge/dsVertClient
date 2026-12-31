#' Fit a Gaussian model through the protected cross-sum core
#' @importFrom stats coef confint nobs vcov
#' @export
ds.vert.glm <- function(formula, data=NULL, family=stats::gaussian(),
                        weights=NULL, subset=NULL, na.action=NULL, offset=NULL,
                        control=list(), datasources=NULL, ...) {
  na.action<-.vert_na_action(na.action)
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  if(length(list(...)))stop("Unknown model argument",call.=FALSE)
  if(identical(family$family,"poisson")&&identical(family$link,"log")) {
    out<-.vert_poisson(formula,data,weights,subset,offset,control,datasources,na.action)
    out$call<-match.call();return(out)
  }
  if(identical(family$family,"binomial")&&identical(family$link,"logit")) {
    out<-.vert_binomial(formula,data,weights,subset,offset,control,datasources,na.action)
    out$call<-match.call();return(out)
  }
  if(!identical(family$family,"gaussian")||!identical(family$link,"identity"))
    stop("This staged producer currently supports the Gaussian identity family",call.=FALSE)
  fraction<-36L
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  profiles<-list()
  refine<-.vert_refinement("The Gaussian fit",8L)
  repeat {
    refine()
    value<-.vert_protected_moments(formula,data,datasources,subset,fraction,weights,offset,na.action=na.action,normalize="moments")
    profiles<-c(profiles,attr(value$moments,"profiles"))
    used<-attr(value$moments,"traffic")
    for(name in names(traffic))traffic[[name]]<-traffic[[name]]+used[[name]]
    fraction<-attr(value$moments,"fraction")
    terms<-value$recipe$terms;columns<-vapply(value$columns,`[[`,character(1),"name")
    if(attr(terms,"response")!=1L)stop("Supply a response in the formula",call.=FALSE)
    fit<-.vert_gaussian(value$moments,columns[1],columns[-1],attr(terms,"intercept")==1L)
    error<-.vert_gram_error(value$moments,fit,columns[1],columns[-1],attr(terms,"intercept")==1L)
    if(error$coef<=1e-9&&error$se<=1e-9&&error$deviance<=1e-9*max(1,fit$deviance))break
    ratio<-max(error$coef/1e-9,error$se/1e-9,error$deviance/(1e-9*max(1,fit$deviance)))
    fraction<-fraction+if(is.finite(ratio))max(4L,ceiling(log2(ratio))+1L) else 16L
    message("Increasing protected accumulation precision to meet the numerical error budget.")
  }
  fit$quantization.error<-error
  fit$error.scope<-"Protected quantization; local floating point is not fully certified"
  fit$family<-family;fit$call<-match.call();fit$terms<-terms;fit$formula<-value$recipe$formula
  fit$moments<-value$moments;fit$response<-columns[1];fit$predictors<-columns[-1]
  fit$intercept<-attr(terms,"intercept")==1L;fit$traffic<-traffic;fit$profiles<-profiles
  fit$converged<-TRUE;fit$stage<-attr(value$moments,"stage")
  fit$aic<-fit$nobs*(log(2*pi*fit$deviance/fit$nobs)+1)+2*(fit$rank+1)-attr(value$moments,"log_weights")
  if(!is.null(weights)&&fit$nobs<value$prepared[[1]]$n) {
    fit$cohort.aic<-fit$aic;fit$aic<-NA_real_
    fit$aic.reason<-"Base R zero-weight AIC requires a protected pre-weight cohort operation; cohort.aic describes the admitted positive-weight rows"
  }
  fit$df.null<-fit$nobs-as.integer(fit$intercept)
  class(fit)<-c("dsvert_glm","glm","lm")
  fit
}

#' Correlation from protected centered moments
#' @export
ds.vert.cor <- function(data, variables=NULL, use="everything", method="pearson",datasources=NULL,subset=NULL) {
  if(!identical(method,"pearson"))stop("Protected rank correlation is not implemented",call.=FALSE)
  if(!use%in%c("everything","all.obs","complete.obs","na.or.complete"))
    stop("Pairwise correlation requires its per-pair admission operation",call.=FALSE)
  if(is.null(variables))stop("Select columns with variables=",call.=FALSE)
  f<-stats::reformulate(variables)
  if(!is.null(subset)&&!use%in%c("complete.obs","na.or.complete"))
    stop("Use complete.obs for a privately subsetted correlation",call.=FALSE)
  # The Gaussian fit's producer: exact local coordinates, moments restored to
  # original units. Both share released moments, so a reuse equals a fresh run.
  z<-.vert_protected_moments(f,data,datasources,subset=subset,joint=use%in%c("complete.obs","na.or.complete"),normalize="moments")
  out<-.vert_cor(z$moments,vapply(z$columns,`[[`,character(1),"name"))
  attr(out,"traffic")<-attr(z$moments,"traffic");attr(out,"profiles")<-attr(z$moments,"profiles")
  attr(out,"nobs")<-z$moments$n;out
}

#' PCA from protected centered moments
#' @export
ds.vert.pca <- function(data, variables=NULL, center=TRUE, scale.=FALSE,datasources=NULL,subset=NULL,na.action=NULL) {
  if(is.null(variables))stop("Select columns with variables=",call.=FALSE)
  z<-.vert_protected_moments(stats::reformulate(variables),data,datasources,subset=subset,na.action=.vert_na_action(na.action),normalize="moments")
  out<-.vert_pca(z$moments,vapply(z$columns,`[[`,character(1),"name"),center,scale.)
  out$traffic<-attr(z$moments,"traffic");out$profiles<-attr(z$moments,"profiles");out$nobs<-z$moments$n;out
}

.vert_penalty_fit <- function(formula,data,lambda,alpha,standardize,datasources,...) {
  reused<-inherits(formula,"dsvert_glm")
  fit<-if(reused)formula else ds.vert.glm(formula,data,datasources=datasources,...)
  if(is.null(fit$moments)||fit$family$family!="gaussian")stop("Supply a protected Gaussian model for this penalty solver",call.=FALSE)
  out<-.vert_penalized(fit$moments,fit$response,fit$predictors,lambda,alpha,
    intercept=fit$intercept,standardize=standardize)
  structure(list(coefficients=do.call(cbind,lapply(out,`[[`,"coefficients")),
    deviance=vapply(out,`[[`,numeric(1),"deviance"),lambda=lambda,alpha=alpha,
    path=out,traffic=if(reused)list(cached=TRUE,keys=0,inputs=0,replies=0,relay_legs=0) else fit$traffic,
    nobs=fit$nobs,profiles=fit$profiles),class="dsvert_penalized")
}
#' Lasso: Gaussian from released Gram moments; binomial and Poisson from
#' certified protected scores, with glmnet's objective and scaling
#' @export
ds.vert.lasso <- function(formula,data=NULL,lambda=NULL,family=stats::gaussian(),standardize=TRUE,weights=NULL,
                          subset=NULL,na.action=NULL,offset=NULL,control=list(),datasources=NULL,nlambda=100L,
                          lambda.min.ratio=NULL,...) {
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  kind<-paste(family$family,family$link)
  if(kind=="gaussian identity"&&is.null(lambda))stop("Supply lambda for the Gaussian lasso",call.=FALSE)
  if(kind=="gaussian identity")return(.vert_penalty_fit(formula,data,lambda,1,standardize,datasources,
    weights=weights,subset=subset,na.action=na.action,offset=offset,...))
  if(!kind%in%c("binomial logit","poisson log"))stop("The lasso supports gaussian, binomial (logit) and poisson (log) families",call.=FALSE)
  if(length(list(...)))stop("Unknown lasso argument",call.=FALSE)
  if(!is.logical(standardize)||length(standardize)!=1L||is.na(standardize))stop("standardize must be TRUE or FALSE",call.=FALSE)
  fit<-.vert_lasso(formula,data,family,lambda,standardize,weights,subset,offset,control,datasources,.vert_na_action(na.action),
    nlambda=nlambda,lambda.min.ratio=lambda.min.ratio)
  out<-.vert_penalized_shape(fit,family,fit$lambda);out$call<-match.call();out
}
#' Gaussian ridge using released Gram moments
#' @export
ds.vert.ridge <- function(formula,data=NULL,lambda,standardize=TRUE,datasources=NULL,...) {
  .vert_penalty_fit(formula,data,lambda,0,standardize,datasources,...)
}

vcov.dsvert_glm <- function(object,...)object$covariance
nobs.dsvert_glm <- function(object,...)object$nobs
summary.dsvert_glm <- function(object,dispersion=NULL,...) {
  se<-object$se;stat<-object$coefficients/se
  table<-cbind(Estimate=object$coefficients,"Std. Error"=se,"t value"=stat,
    "Pr(>|t|)"=2*stats::pt(-abs(stat),object$df.residual))
  if(object$family$family!="gaussian") {
    table[,4]<-2*stats::pnorm(-abs(stat));colnames(table)[3:4]<-c("z value","Pr(>|z|)")
  }
  structure(list(call=object$call,terms=object$terms,family=object$family,
    coefficients=table,dispersion=object$dispersion,df=c(object$rank,object$df.residual,object$rank),
    deviance=object$deviance,aic=object$aic,null.deviance=object$null.deviance,
    df.null=object$df.null,df.residual=object$df.residual,aliased=is.na(object$coefficients),
    cov.unscaled=object$covariance/object$dispersion,cov.scaled=object$covariance),class="summary.glm")
}
confint.dsvert_glm <- function(object,parm,level=.95,...) {
  if(missing(parm))parm<-seq_along(object$coefficients)
  q<-stats::qnorm(c((1-level)/2,(1+level)/2))
  out<-object$coefficients[parm]+outer(object$se[parm],q)
  dimnames(out)<-list(names(object$coefficients)[parm],paste0(100*c((1-level)/2,(1+level)/2)," %"));out
}
coef.dsvert_penalized <- function(object,...)object$coefficients

.vert_na_action <- function(action) {
  if(is.null(action))action<-getOption("na.action","na.omit")
  if(is.character(action)&&length(action)==1L&&action%in%c("na.omit","na.exclude","na.fail","na.pass"))return(action)
  for(name in c("na.omit","na.exclude","na.fail","na.pass"))
    if(identical(action,get(name,asNamespace("stats"))))return(name)
  stop("Supply a named R missing-value action",call.=FALSE)
}
