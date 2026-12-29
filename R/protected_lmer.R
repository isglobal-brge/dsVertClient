# Gaussian grouped moments are cross sums of clear local design columns. No
# row membership, mode, or random effect is sent to another owner.
.vert_grouped <- function(formula,data,datasources) {
  if(!requireNamespace("reformulas",quietly=TRUE))stop("Install reformulas to parse mixed-model formulas",call.=FALSE)
  if(is.character(formula))formula<-stats::as.formula(formula,env=baseenv())
  bars<-reformulas::findbars(formula)
  if(length(bars)!=1L)stop("This grouped producer requires one random-effect grouping term",call.=FALSE)
  fixed<-reformulas::nobars(formula)
  text<-function(x)paste(deparse(x),collapse="")
  random<-stats::as.formula(paste("~",text(bars[[1]][[2]])),env=baseenv())
  rt<-stats::terms(random);slopes<-attr(rt,"term.labels")
  indicator<-paste0("groups(",text(bars[[1]][[3]]),")")
  extra<-c(indicator,paste0(indicator,":(",slopes,")"))[seq_len(1L+length(slopes))]
  augmented<-stats::update.formula(fixed,paste(". ~ . +",paste(extra,collapse=" + ")))
  z<-.vert_protected_moments(augmented,data,datasources,joint=FALSE)
  select_recipe<-function(f) {
    recipe<-z$recipe;recipe$terms<-stats::terms(f)
    labels<-vapply(as.list(attr(recipe$terms,"variables"))[-1L],text,character(1))
    index<-match(labels,vapply(recipe$expressions,`[[`,character(1),"label"))
    if(anyNA(index))stop("Incomplete grouped model basis",call.=FALSE)
    recipe$expressions<-recipe$expressions[index];recipe
  }
  fixed_columns<-.vert_expand_columns(select_recipe(fixed),z$prepared)
  random_columns<-.vert_expand_columns(select_recipe(random),z$prepared)
  # The old grouped engine accepts numeric random slopes. Factor slopes need
  # their separate contrast correspondence before this path can release them.
  if(length(random_columns)!=length(slopes))stop("Random factor slopes require their grouped contrast producer",call.=FALSE)
  group_expr<-Filter(function(e)identical(e$label,indicator),z$recipe$expressions)[[1]]
  gid<-group_expr$id
  G<-length(z$prepared[[group_expr$site]]$expressions[[gid]]$one)
  sig<-function(factors)paste(sort(vapply(factors,function(f)paste(f$id,f$code,f$column,sep="/"),character(1))),collapse=";")
  available<-vapply(z$columns,function(col)sig(col$factors),character(1))
  intercept<-attr(rt,"intercept")==1L
  components<-c(if(intercept)list(list()) else list(),lapply(random_columns,`[[`,"factors"))
  if(!length(components))stop("The random design has no columns",call.=FALSE)
  group_indices<-lapply(seq_len(G),function(g) {
    vapply(components,function(fs)match(sig(c(list(list(id=gid,code=1L,column=g)),fs)),available),integer(1))
  })
  if(anyNA(unlist(group_indices)))stop("Incomplete protected grouped moments",call.=FALSE)
  m<-z$moments;raw<-m$scatter+m$mass*outer(m$center,m$center)
  raw<-rbind(c(m$mass,m$mass*m$center),cbind(m$mass*m$center,raw))
  labels<-c("(Intercept)",names(m$center));dimnames(raw)<-list(labels,labels)
  fixed_names<-vapply(fixed_columns,`[[`,character(1),"name")
  response<-fixed_names[1];predictors<-fixed_names[-1]
  cn<-c(if(attr(stats::terms(fixed),"intercept"))"(Intercept)",predictors)
  indices<-lapply(group_indices,function(i)i+1L)
  group_mean<-vapply(seq_len(G),function(g) {
    i<-match(sig(list(list(id=gid,code=1L,column=g))),available)
    m$center[i]
  },numeric(1))
  sizes<-round(m$mass*group_mean)
  list(XtX=raw[cn,cn,drop=FALSE],Xty=raw[cn,response],yty=raw[response,response],
    n=m$n,sizes=sizes,q=length(components),
    ZtZ=lapply(indices,function(i)raw[i,i,drop=FALSE]),
    ZtXy=lapply(indices,function(i)raw[i,c(cn,response),drop=FALSE]),
    coefficient_names=cn,traffic=attr(m,"traffic"),moments=m,
    random_names=c(if(intercept)"(Intercept)",slopes),fixed=fixed)
}

#' Gaussian mixed models from protected grouped moments
#' @importFrom stats logLik
#' @export
ds.vert.lmer <- function(formula,data=NULL,REML=TRUE,control=list(),datasources=NULL) {
  if(!is.logical(REML)||length(REML)!=1L||is.na(REML))stop("REML must be logical",call.=FALSE)
  if(!is.list(control)||length(control)&&
     (is.null(names(control))||any(!names(control)%in%c("tol","maxit"))))
    stop("Supported mixed-model controls are tol and maxit",call.=FALSE)
  tol<-control$tol %||% 1e-12;maxit<-control$maxit %||% 1000L
  if(!is.numeric(tol)||length(tol)!=1L||!is.finite(tol)||tol<=0||
     !is.numeric(maxit)||length(maxit)!=1L||!is.finite(maxit)||maxit<1||maxit!=floor(maxit))
    stop("tol must be positive and maxit a positive integer",call.=FALSE)
  s<-.vert_grouped(formula,data,datasources)
  fit<-.dsvert_lmm_profile(s,reml=REML,tol=tol,max_iter=maxit)
  if(!isTRUE(fit$converged))stop("The mixed-model likelihood did not converge",call.=FALSE)
  dimnames(fit$random_covariance)<-list(s$random_names,s$random_names)
  fit$se<-fit$std_errors;fit$nobs<-s$n;fit$REML<-REML;fit$traffic<-s$traffic;fit$profiles<-attr(s$moments,"profiles")
  fit$logLik<--fit$criterion/2;fit$formula<-formula;fit$call<-match.call()
  fit$error.scope<-"Protected grouped moments; no whole-fit floating-point certificate"
  class(fit)<-"dsvert_lmer";fit
}
coef.dsvert_lmer <- function(object,...)object$coefficients
vcov.dsvert_lmer <- function(object,...)object$covariance
nobs.dsvert_lmer <- function(object,...)object$nobs
logLik.dsvert_lmer <- function(object,...)structure(object$logLik,
  df=length(object$coefficients)+1L+nrow(object$random_covariance)*(nrow(object$random_covariance)+1L)/2,
  nobs=object$nobs,class="logLik")
print.dsvert_lmer <- function(x,...) {
  cat("Gaussian mixed model from protected grouped moments\n")
  print(x$coefficients);invisible(x)
}
