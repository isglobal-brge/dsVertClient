# Inference on released fits: only coefficients, covariance, deviance and
# degrees of freedom already released by the protected fits are used, so these
# functions make no server call and release nothing new.

.vert_check_nested <- function(fits) {
  if(length(fits)<2L)stop("Supply two or more nested protected fits",call.=FALSE)
  family<-vapply(fits,function(f)paste(f$family$family,f$family$link),character(1))
  if(length(unique(family))!=1L)stop("Nested fits must share the family and link",call.=FALSE)
  nobs<-vapply(fits,function(f)f$nobs,numeric(1))
  if(length(unique(nobs))!=1L)stop("Nested fits must use the same admitted rows; fit them on one cohort",call.=FALSE)
  response<-vapply(fits,function(f)paste(deparse(stats::as.formula(f$formula)[[2]]),collapse=""),character(1))
  if(length(unique(response))!=1L)stop("Nested fits must share the response",call.=FALSE)
  if(any(vapply(fits,function(f)is.null(f$deviance)||is.null(f$df.residual),logical(1))))
    stop("These fits do not carry a deviance",call.=FALSE)
  invisible(TRUE)
}

#' Analysis of deviance for nested protected fits
#'
#' Likelihood-ratio comparison of nested fits on the same admitted rows, as
#' \code{anova(glm1, glm2, ...)}: chi-squared tests for families with known
#' dispersion and F tests otherwise, unless \code{test} says.
#' @param object,... Nested protected GLM fits (\code{ds.vert.glm} and friends).
#' @param dispersion,test As in \code{anova.glm}.
#' @export
anova.dsvert_glm <- function(object,...,dispersion=NULL,test=NULL) {
  fits<-c(list(object),Filter(function(x)inherits(x,"dsvert_glm"),list(...)))
  .vert_check_nested(fits)
  resdf<-vapply(fits,function(f)f$df.residual,numeric(1));resdev<-vapply(fits,function(f)f$deviance,numeric(1))
  table<-data.frame(resdf,resdev,c(NA,-diff(resdf)),c(NA,-diff(resdev)))
  formulas<-vapply(fits,function(f)paste(deparse(stats::as.formula(f$formula)),collapse="\n"),character(1))
  dimnames(table)<-list(seq_along(fits),c("Resid. Df","Resid. Dev","Df","Deviance"))
  big<-fits[[order(resdf)[1L]]]
  if(is.null(dispersion))dispersion<-if(is.null(big$dispersion))1 else big$dispersion
  if(is.null(test))test<-if(big$family$family%in%c("binomial","poisson"))"Chisq" else "F"
  if(!isFALSE(test)) {
    df.dispersion<-if(dispersion==1&&big$family$family%in%c("binomial","poisson"))Inf else min(resdf)
    if(test=="F"&&df.dispersion==Inf)test<-"Chisq"
    table<-stats::stat.anova(table=table,test=test,scale=dispersion,df.scale=df.dispersion,n=big$nobs)
  }
  structure(table,heading=c("Analysis of Deviance Table\n",paste0("Model ",format(seq_along(fits)),": ",formulas,collapse="\n")),
    class=c("anova","data.frame"))
}

#' @rdname anova.dsvert_glm
#' @export
ds.vert.anova <- function(object,...,dispersion=NULL,test=NULL)anova.dsvert_glm(object,...,dispersion=dispersion,test=test)

#' Wald confidence intervals for a protected fit
#'
#' The intervals of \code{confint.default}: estimate plus or minus a normal
#' quantile times the released standard error.
#' @param fit A protected fit; \code{parm}, \code{level} as in \code{confint}.
#' @export
ds.vert.confint <- function(fit,parm=NULL,level=.95) {
  if(is.null(parm))parm<-seq_along(fit$coefficients)
  stats::confint(fit,parm=parm,level=level)
}

.vert_wald <- function(estimate,covariance,null,name) {
  q<-length(estimate);difference<-estimate-null
  statistic<-drop(crossprod(difference,solve(covariance,difference)))
  structure(list(statistic=c(`Wald chi-squared`=statistic),parameter=c(df=q),
    p.value=stats::pchisq(statistic,q,lower.tail=FALSE),estimate=estimate,null.value=null,
    method="Wald test",data.name=name),class="htest")
}

#' Wald test that coefficients equal given values
#' @param fit A protected fit.
#' @param parm Coefficient names or indices.
#' @param null Hypothesised values (recycled).
#' @export
ds.vert.wald <- function(fit,parm,null=0) {
  b<-fit$coefficients;v<-stats::vcov(fit)
  index<-if(is.character(parm))match(parm,names(b)) else as.integer(parm)
  if(anyNA(index)||any(index<1|index>length(b)))stop("Unknown coefficient",call.=FALSE)
  .vert_wald(b[index],v[index,index,drop=FALSE],rep_len(null,length(index)),paste(names(b)[index],collapse=", "))
}

#' Linear contrasts of coefficients with z tests and a joint Wald test
#' @param fit A protected fit.
#' @param K Contrast matrix (one row per contrast, one column per coefficient), or a vector.
#' @param m Hypothesised values of \code{K beta} (default 0).
#' @return A list with the contrast table (estimate, standard error, z, p-value)
#'   and the joint Wald \code{htest}.
#' @export
ds.vert.contrast <- function(fit,K,m=NULL) {
  b<-fit$coefficients;v<-stats::vcov(fit)
  if(is.null(dim(K)))K<-matrix(K,1L)
  if(ncol(K)!=length(b))stop("K needs one column per coefficient",call.=FALSE)
  if(is.null(m))m<-rep(0,nrow(K))
  estimate<-drop(K%*%b);covariance<-K%*%v%*%t(K);se<-sqrt(diag(covariance));z<-(estimate-m)/se
  table<-cbind(Estimate=estimate,`Std. Error`=se,`z value`=z,`Pr(>|z|)`=2*stats::pnorm(-abs(z)))
  rownames(table)<-if(is.null(rownames(K)))paste0("C",seq_len(nrow(K))) else rownames(K)
  out<-list(coefficients=table,test=.vert_wald(estimate,covariance,m,"K beta = m"),K=K,m=m)
  class(out)<-"dsvert_contrast";out
}

print.dsvert_contrast <- function(x,...) {
  stats::printCoefmat(x$coefficients,...);print(x$test);invisible(x)
}
