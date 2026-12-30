# Binomial and Poisson lasso: glmnet's objective
#   (1/sum w) * sum w*(b(eta) - y*eta) + lambda * sum_j sd_j |beta_j|
# (standardized penalty, unpenalized intercept), minimized by proximal Newton
# steps on protected scores and information. A certified KKT residual bounds the
# distance to the exact minimizer before a coefficient is returned.

# Coordinate descent for min_z a'z + z'Hz/2 + sum c|z|, local and exact enough.
.vert_lasso_quadratic <- function(a,h,c,start) {
  z<-start;d<-diag(h)
  for(sweep in seq_len(10000L)) {
    change<-0
    for(j in seq_along(z)) {
      u<- -(a[j]+sum(h[j,-j]*z[-j]))
      new<-sign(u)*max(abs(u)-c[j],0)/d[j]
      change<-max(change,abs(new-z[j])*sqrt(d[j]));z[j]<-new
    }
    if(change<=1e-15*max(1,sqrt(sum(d*z^2))))break
  }
  z
}

# Upper bound on the minimum-norm subgradient, given gradient and penalty errors.
.vert_lasso_residual <- function(beta,gradient,error,penalty,penalty_error) {
  ifelse(penalty==0,abs(gradient)+error,
    ifelse(beta!=0,abs(gradient+penalty*sign(beta))+error+penalty_error,
      pmax(0,abs(gradient)+error-(penalty-penalty_error))))
}

.vert_lasso <- function(formula,data,family,lambda,standardize,weights,subset,offset,control,datasources,na.action) {
  conns<-.dsvert_datasources(datasources);kind<-family$family
  if(length(conns)!=2L)stop("The binomial and Poisson lasso currently need two owners",call.=FALSE)
  if(!is.numeric(lambda)||!length(lambda)||any(!is.finite(lambda))||any(lambda<0))stop("Supply nonnegative finite lambda values",call.=FALSE)
  binomial<-identical(kind,"binomial")
  prepare<-function(fraction).vert_protected_moments(formula,data,conns,subset,fraction=fraction,family=kind,weights=weights,
    offset=offset,mode="score-gram",retain=TRUE,na.action=na.action,precise=binomial)
  fraction<-if(binomial)56L else 40L;tolerance<-1e-14
  base<-prepare(fraction)
  close<-function(base) {
    try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE)
    try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE)
  }
  on.exit(close(base),add=TRUE)
  traffic<-attr(base$moments,"traffic");profiles<-list(attr(base$moments,"profiles"));passes<-0L
  terms<-base$recipe$terms;intercept<-attr(terms,"intercept")==1L
  if(!intercept)stop("This lasso keeps glmnet's unpenalized intercept; remove -1 from the formula",call.=FALSE)
  columns<-vapply(base$columns,`[[`,character(1),"name");response<-columns[1];predictors<-columns[-1]
  if(any(vapply(base$columns[-1],function(col)col$site=="joint",logical(1))))
    stop("This lasso needs locally held design columns",call.=FALSE)
  design<-c("(Intercept)",predictors);p<-length(design);offsets<-c(attr(terms,"offset"),base$recipe$offset)
  setup<-function() {
    m<-base$moments;raw<-attr(m,"raw.error")
    xy<-c(m$mass*m$center[[response]],m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response])
    names(xy)<-design
    xy_error<-if(is.null(raw))rep(attr(m,"quantization")*sqrt(m$scatter[response,response]),p) else c(raw$first[[response]],raw$second[predictors,response])
    scale<-c(m$mass,diag(m$scatter[predictors,predictors,drop=FALSE])+m$mass*m$center[predictors]^2)
    spread<-diag(m$scatter[predictors,predictors,drop=FALSE])
    spread_error<-if(is.null(attr(m,"scatter.error")))rep(attr(m,"quantization"),length(predictors)) else diag(attr(m,"scatter.error"))[-1]
    mass_error<-if(is.null(raw)||is.null(raw$mass))attr(m,"quantization") else raw$mass
    # glmnet's penalty scale: weighted population standard deviation.
    sd<-if(standardize)sqrt(spread/m$mass) else rep(1,length(predictors))
    if(any(!is.finite(sd)|sd<=0))stop("A lasso predictor is constant in the admitted rows",call.=FALSE)
    list(m=m,xy=xy,xy_error=unname(xy_error),scale=unname(scale),sd=sd,spread=spread,spread_error=unname(spread_error),
      mass_error=unname(mass_error))
  }
  s<-setup();row_bound<-NULL
  bands<-function(beta) {
    out<-.vert_model_call(conns,data,base$model,"bands",if(binomial)list(coefficients=as.list(unname(beta))) else
      list(design=TRUE,coefficients=as.list(unname(beta))))
    norms<-vapply(out,`[[`,numeric(1),"design_radius")
    if(any(!is.finite(norms)|norms<0))stop("Invalid local design norm bands",call.=FALSE)
    row_bound<<-sqrt(sum(norms^2));out
  }
  run<-function(beta,kind) {
    approximation<-NULL;predictor_error<-0
    if(binomial) {
      b<-bands(beta);radius<-lapply(b,`[[`,"radius")
      predictor_error<-sum(vapply(b,`[[`,numeric(1),"predictor_error"))
      args<-list(coefficients=as.list(unname(beta)),kind=kind,radius=radius,tolerance=tolerance)
      series<-.vert_model_call(conns[1],data,base$model,"series",args)[[1]]$series
      approximation<-list(radius=radius,tolerance=tolerance,series=series)
    } else if(is.null(row_bound))bands(beta)
    z<-.vert_score_pass(base,unname(beta),kind,data,conns,fraction,approximation)
    passes<<-passes+1L
    if(binomial)z$function_error<-z$function_error+ifelse(names(z$function_error)=="softplus",1,.25)*predictor_error
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles;z
  }
  yoffset<-yoffset_error<-0;constant<-constant_error<-0
  constants<-function() {
    if(binomial&&!length(offsets))return(invisible())
    z<-.vert_score_pass(base,rep(0,p),"constants",data,conns,fraction)
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    if(binomial){yoffset<<-sum(z$value);yoffset_error<<-sum(z$error)} else {
      # Poisson: sum w*y*log(y) - sum w*y*offset, for the deviance.
      end<-length(conns)+2L;constant<<-z$value[1]-sum(z$value[3:end])-s$m$mass*s$m$center[[response]]
      constant_error<<-z$error[1]+sum(z$error[3:end])+s$xy_error[1]
    }
  }
  constants()
  # The smooth part on the totals scale: f(beta)=sum w*(b(eta)-y*eta).
  evaluate<-function(beta) {
    message("Lasso score evaluation ",passes+1L,".")
    z<-run(beta,"score")
    gradient<-z$value[-1]-s$xy
    error<-z$error[-1]+s$xy_error+if(binomial)sqrt(s$m$mass*s$scale)*z$function_error[["mean"]] else 0
    value<-z$value[1]-sum(beta*s$xy)-yoffset
    value_error<-z$error[1]+sum(abs(beta)*s$xy_error)+yoffset_error+if(binomial)s$m$mass*z$function_error[["softplus"]] else 0
    list(value=unname(value),gradient=unname(gradient),error=unname(error),value_error=unname(value_error),mu=z$value[1])
  }
  information<-function(beta) {
    message("Computing lasso information.")
    z<-run(beta,"information");h<-matrix(0,p,p,dimnames=list(design,design));e<-h;k<-0L
    for(i in seq_len(p))for(j in seq_len(i)) {
      k<-k+1L;h[i,j]<-h[j,i]<-z$value[k]
      e[i,j]<-e[j,i]<-z$error[k]+if(binomial)sqrt(s$scale[i]*s$scale[j])*z$function_error[["information"]] else 0
    }
    list(h=h,error=e)
  }
  mean<-s$m$center[[response]]
  beta<-setNames(c(if(binomial)stats::qlogis(mean) else log(mean),rep(0,p-1L)),design)
  if(!is.finite(beta[1]))stop("A constant outcome has no finite lasso intercept",call.=FALSE)
  current<-evaluate(beta);curvature<-information(beta)
  fit_lambda<-function(lam) {
    goal<-2e-9;refined<-0L
    repeat {
      mass<-s$m$mass
      # Penalty c_j = lambda*sqrt(mass*spread_j) (standardized) or lambda*mass.
      penalty<-c(0,if(standardize)lam*sqrt(mass*s$spread) else rep(lam*mass,length(s$sd)))
      penalty_error<-if(!is.finite(lam))rep(0,p) else c(0,if(standardize)
        lam*(mass*s$spread_error+s$spread*s$mass_error+s$mass_error*s$spread_error)/sqrt(mass*s$spread) else
        rep(lam*s$mass_error,length(s$sd)))
      charge<-function(b){active<-b!=0;sum(penalty[active]*abs(b[active]))}
      for(iteration in seq_len(if(is.null(control$maxit))100L else control$maxit)) {
        residual<-.vert_lasso_residual(beta,current$gradient,current$error,penalty,penalty_error)
        norm<-max(rowSums(abs(.vert_inverse(curvature$h))))
        if(2*norm*sqrt(sum(residual^2))<=goal||
           sqrt(sum(pmax(0,residual-current$error-penalty_error)^2))<=sqrt(sum((current$error+penalty_error)^2)))break
        z<-.vert_lasso_quadratic(current$gradient-drop(curvature$h%*%beta),curvature$h,penalty,beta)
        names(z)<-design;direction<-z-beta
        decrease<-sum(current$gradient*direction)+charge(z)-charge(beta)
        if(decrease>=0)break
        # Below the objective's resolution the full proximal Newton step is taken;
        # the certified subgradient, not the objective, then decides convergence.
        resolution<-current$value_error+16*.Machine$double.eps*(abs(current$value)+charge(beta))
        step<-1
        repeat {
          candidate<-beta+step*direction;trial<-evaluate(candidate)
          slack<-current$value_error+trial$value_error+8*.Machine$double.eps*(abs(current$value)+charge(beta))
          gained<-trial$value-current$value+charge(candidate)-charge(beta)
          if(-decrease<=resolution||gained<=1e-4*step*decrease+slack)break
          step<-step/2
          if(step<2^-30)stop("The protected lasso line search did not converge",call.=FALSE)
        }
        moved<-sqrt(sum((candidate-beta)^2));beta<<-candidate;current<<-trial
        if(step<1||moved*row_bound>.1)curvature<<-information(beta)
      }
      curvature<<-information(beta);h<-curvature$h;inverse<-.vert_inverse(h)
      residual<-.vert_lasso_residual(beta,current$gradient,current$error,penalty,penalty_error)
      eps<-.Machine$double.eps;dimension<-nrow(h)
      inverse_residual<-max(rowSums(abs(diag(1,dimension)-h%*%inverse)))+dimension*eps/(1-dimension*eps)*max(rowSums(abs(h)%*%abs(inverse)))
      lower<-(1-inverse_residual)/max(rowSums(abs(inverse)))-max(rowSums(curvature$error))
      # Strong monotonicity on the ball (curvature at most halves when radius*R<=log 2).
      radius<-if(lower>0)2*sqrt(sum(residual^2))/lower else Inf
      deviance<-2*(current$value+if(binomial)0 else constant)
      deviance_error<-2*(current$value_error+constant_error+sqrt(sum(residual^2))*radius)
      if(is.finite(radius)&&radius<=1e-8&&radius*row_bound<=log(2)&&deviance_error<=1e-8*max(1,abs(deviance)))
        return(list(coefficients=beta,deviance=deviance,deviance.error=deviance_error,lambda=lam,
          objective=(current$value+charge(beta))/mass,coefficient.error=radius,kkt=sqrt(sum(residual^2))))
      refined<-refined+1L
      if(refined>6L)stop("The lasso numerical certificate needs tighter local arithmetic",call.=FALSE)
      norm<-max(rowSums(abs(inverse)))
      if(2*norm*sqrt(sum(pmax(0,residual-current$error-penalty_error)^2))>goal/4){goal<-goal/16;next}
      fraction<<-fraction+4L;tolerance<<-tolerance/16;goal<-goal/4
      message("Increasing lasso approximation and accumulation precision to meet the coefficient error budget.")
      old<-base;base<<-prepare(fraction);close(old)
      if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||!identical(base$columns,old$columns))
        stop("Model data changed during the fit; restart the analysis",call.=FALSE)
      traffic<<-Map(`+`,traffic,attr(base$moments,"traffic"));profiles[[length(profiles)+1L]]<<-attr(base$moments,"profiles")
      s<<-setup();constants();current<<-evaluate(beta)
    }
  }
  results<-vector("list",length(lambda))
  for(index in order(lambda,decreasing=TRUE))results[[index]]<-fit_lambda(lambda[index])
  # glmnet's null deviance is the intercept-only model (with any offset).
  nulldev<-if(length(offsets)) {
    beta<-setNames(c(beta[1],rep(0,p-1L)),design);current<-evaluate(beta);fit_lambda(Inf)$deviance
  } else if(binomial)unname(-2*(s$m$mass*mean*log(mean)+s$m$mass*(1-mean)*log1p(-mean))) else
    unname(2*(constant+s$m$mass*mean-s$m$mass*mean*log(mean)))
  list(results=results,nulldev=nulldev,s=s,traffic=traffic,profiles=profiles,passes=passes,
    design=design,predictors=predictors,nobs=s$m$n,offset=length(offsets)>0L)
}

.vert_penalized_shape <- function(fit,family,lambda,alpha=1) {
  coefficients<-do.call(cbind,lapply(fit$results,`[[`,"coefficients"))
  colnames(coefficients)<-paste0("s",seq_along(lambda)-1L)
  deviance<-vapply(fit$results,`[[`,numeric(1),"deviance")
  structure(list(coefficients=coefficients,a0=coefficients[1,],beta=coefficients[-1,,drop=FALSE],
    df=as.integer(colSums(coefficients[-1,,drop=FALSE]!=0)),lambda=lambda,alpha=alpha,family=family,
    deviance=deviance,nulldev=fit$nulldev,dev.ratio=1-deviance/fit$nulldev,
    coefficient.error=vapply(fit$results,`[[`,numeric(1),"coefficient.error"),
    deviance.error=vapply(fit$results,`[[`,numeric(1),"deviance.error"),
    path=fit$results,traffic=fit$traffic,profiles=fit$profiles,nobs=fit$nobs,passes=fit$passes,offset=fit$offset),
    class="dsvert_penalized")
}
