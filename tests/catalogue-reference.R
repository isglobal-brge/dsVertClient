# Plain-R references with optimization error below the comparison tolerance.
catalogue_nb_reference <- function(formula,data,weights=NULL,...) {
  fit<-do.call(MASS::glm.nb,c(list(formula=formula,data=data,weights=weights,
    control=glm.control(epsilon=1e-13,maxit=100)),list(...)))
  fit$SE.theta<-unname(attr(MASS::theta.ml(fit$y,fitted(fit),weights=fit$prior.weights,
    limit=100,eps=1e-12),"SE"))
  fit
}

catalogue_polr_reference <- function(formula,data,weights=NULL,...) {
  # polr's BFGS objective can stop at machine precision while its score still
  # admits a ~1e-8 coefficient correction. Refine the independent MASS analytic
  # score with two ordinary R Newton steps, and reduce Hessian difference steps.
  fit_function<-getFromNamespace("polr.fit","MASS")
  fit_environment<-new.env(parent=environment(fit_function))
  fit_environment$optim<-function(par,fn,gr,...,control=list(),hessian=FALSE) {
    control<-utils::modifyList(control,list(reltol=1e-14,maxit=1000,ndeps=rep(1e-4,length(par))))
    out<-stats::optim(par,fn,gr,...,control=control,hessian=hessian)
    for(i in 1:2) {
      h<-stats::optimHess(out$par,fn,gr,control=list(ndeps=rep(1e-4,length(par))))
      step<-solve(h,gr(out$par))
      if(max(abs(step))>1e-4)stop("The plain-R ordinal reference has not reached its local optimum")
      out$par<-out$par-step
    }
    out$value<-fn(out$par)
    if(hessian)out$hessian<-stats::optimHess(out$par,fn,gr,control=list(ndeps=rep(1e-4,length(par))))
    out
  }
  environment(fit_function)<-fit_environment
  reference<-MASS::polr;reference_environment<-new.env(parent=environment(reference))
  reference_environment$polr.fit<-fit_function;environment(reference)<-reference_environment
  do.call(reference,c(list(formula=formula,data=data,weights=weights,Hess=TRUE),list(...)))
}
