# Plain-R references with optimization error below the comparison tolerance.
catalogue_nb_reference <- function(formula,data,weights=NULL,...) {
  fit<-do.call(MASS::glm.nb,c(list(formula=formula,data=data,weights=weights,
    control=glm.control(epsilon=1e-13,maxit=100)),list(...)))
  # Continue MASS's alternating fits beyond its deviance-change stop. That
  # stop can leave theta farther away than the protected fit's narrow radius.
  X<-model.matrix(fit);theta<-fit$theta;beta<-coef(fit)
  for(iteration in 1:30) {
    fixed<-glm.fit(X,fit$y,weights=fit$prior.weights,offset=fit$offset,
      family=MASS::negative.binomial(theta),start=beta,
      control=glm.control(epsilon=1e-15,maxit=100))
    next_theta<-unname(MASS::theta.ml(fit$y,fitted(fixed),weights=fit$prior.weights,limit=1000,eps=1e-14))
    change<-max(abs(next_theta-theta),abs(coef(fixed)-beta))
    theta<-next_theta;beta<-coef(fixed)
    if(change<1e-13)break
  }
  for(field in c('coefficients','linear.predictors','fitted.values','qr','weights','residuals'))fit[[field]]<-fixed[[field]]
  fit$theta<-theta;fit$family<-MASS::negative.binomial(theta)
  fit$deviance<-sum(fit$family$dev.resids(fit$y,fitted(fit),fit$prior.weights))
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

# glm's deviance stopping rule can leave a non-canonical score above the
# comparison tolerance. Polish the independent pooled-R observed score.
catalogue_cloglog_reference <- function(formula,data) {
  fit<-glm(formula,binomial('cloglog'),data,control=glm.control(epsilon=1e-15,maxit=200))
  X<-model.matrix(fit);y<-fit$y;w<-fit$prior.weights;b<-coef(fit)
  for(iteration in 1:20) {
    u<-exp(drop(X%*%b));E<-expm1(u)
    information<-crossprod(X,X*(w*ifelse(y==1,u*((u-1)*exp(u)+1)/E^2,u)))
    step<-solve(information,drop(crossprod(X,w*ifelse(y==1,-u/E,u))))
    if(max(abs(step))>1e-4)stop('The pooled cloglog reference has not reached its local optimum')
    b<-b-step
    if(max(abs(step))<1e-14)break
  }
  fit$coefficients<-b;fit$linear.predictors<-drop(X%*%b)
  fit$fitted.values<-fit$family$linkinv(fit$linear.predictors)
  fit$deviance<-sum(fit$family$dev.resids(y,fit$fitted.values,w))
  fit
}
