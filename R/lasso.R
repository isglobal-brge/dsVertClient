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

# Convexity bounds the change in f + penalty by ||subgradient|| * radius.
# Removing the penalty adds its Lipschitz bound: the unpenalized likelihood
# need not be stationary at a lasso solution. Infinite penalties fix those
# coordinates at zero in both solutions, so they contribute no displacement.
.vert_lasso_deviance_shift <- function(residual,penalty,penalty_error,radius) {
  free<-is.finite(penalty)
  radius*(sqrt(sum(residual[free]^2))+sqrt(sum((penalty[free]+penalty_error[free])^2)))
}

.vert_lasso <- function(formula,data,family,lambda,standardize,weights,subset,offset,control,datasources,na.action,
                        nlambda=100L,lambda.min.ratio=NULL,at=NULL) {
  conns<-.dsvert_datasources(datasources);kind<-family$family
  if(length(conns)<2L)stop("The lasso needs at least two owners",call.=FALSE)
  if(length(conns)>3L&&!identical(kind,"poisson"))
    stop("A binomial lasso across four or more owners needs a wider separable-link producer",call.=FALSE)
  if(!is.null(lambda)&&(!is.numeric(lambda)||!length(lambda)||any(!is.finite(lambda))||any(lambda<0)))
    stop("Supply nonnegative finite lambda values",call.=FALSE)
  binomial<-identical(kind,"binomial")
  prepare<-function(fraction).vert_protected_moments(formula,data,conns,subset,fraction=fraction,family=kind,weights=weights,
    offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action,precise=binomial)
  # Three owners: the certified three-owner series and four quantized factors
  # start coarser; the coefficient certificate refines both when it must.
  three<-length(conns)==3L
  fraction<-if(binomial&&!three)56L else 40L;tolerance<-if(three)1e-11 else 1e-14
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
      b<-bands(beta);radius<-lapply(b,`[[`,"radius");last_radius<<-sum(unlist(radius))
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
  yoffset<-yoffset_error<-0;constant<-constant_error<-0;last_radius<-NA_real_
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
  if(!is.null(at)) {
    # Deviances at given coefficients (held-out folds of a cross-validation):
    # one protected score pass per column, nothing fitted.
    if(!is.matrix(at)||nrow(at)!=p)stop("The coefficient columns do not match the design",call.=FALSE)
    if(!is.null(rownames(at))&&!identical(unname(rownames(at)),design))stop("The held-out design differs from the training design",call.=FALSE)
    deviance<-error<-radius<-numeric(ncol(at))
    for(l in seq_len(ncol(at))) {
      z<-evaluate(setNames(drop(solve(.vert_coordinate_matrix(s$m,design),at[,l])),design))
      deviance[l]<-2*(z$value+if(binomial)0 else constant);error[l]<-2*(z$value_error+constant_error);radius[l]<-last_radius
    }
    return(list(deviance=deviance,deviance.error=error,radius=radius,mass=s$m$mass,mass.error=s$mass_error,nobs=s$m$n,
      traffic=traffic,profiles=profiles,passes=passes,design=design))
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
      penalty<-c(0,if(standardize)lam*sqrt(mass*s$spread) else lam*mass/attr(s$m,"coordinates")$scale[predictors])
      penalty_error<-if(!is.finite(lam))rep(0,p) else c(0,if(standardize)
        lam*(mass*s$spread_error+s$spread*s$mass_error+s$mass_error*s$spread_error)/sqrt(mass*s$spread) else
        lam*s$mass_error/attr(s$m,"coordinates")$scale[predictors])
      charge<-function(b){active<-b!=0;sum(penalty[active]*abs(b[active]))}
      # Penalty change coordinate by coordinate: |z|-|b| is exact for nearby
      # values, so tiny decreases are not lost in the difference of two totals.
      change<-function(z,b){moved<-z!=b;sum(penalty[moved]*(abs(z[moved])-abs(b[moved])))}
      for(iteration in seq_len(if(is.null(control$maxit))100L else control$maxit)) {
        residual<-.vert_lasso_residual(beta,current$gradient,current$error,penalty,penalty_error)
        norm<-max(rowSums(abs(.vert_inverse(curvature$h))))
        if(2*norm*sqrt(sum(residual^2))<=goal||
           sqrt(sum(pmax(0,residual-current$error-penalty_error)^2))<=sqrt(sum((current$error+penalty_error)^2)))break
        z<-.vert_lasso_quadratic(current$gradient-drop(curvature$h%*%beta),curvature$h,penalty,beta)
        names(z)<-design;direction<-z-beta
        decrease<-sum(current$gradient*direction)+change(z,beta)
        if(decrease>=0)break
        # Below the objective's resolution the full proximal Newton step is taken;
        # the certified subgradient, not the objective, then decides convergence.
        resolution<-current$value_error+16*.Machine$double.eps*(abs(current$value)+charge(beta))
        step<-1
        repeat {
          candidate<-beta+step*direction;trial<-evaluate(candidate)
          slack<-current$value_error+trial$value_error+8*.Machine$double.eps*(abs(current$value)+charge(beta))
          gained<-trial$value-current$value+change(candidate,beta)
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
      deviance_error<-2*(current$value_error+constant_error+.vert_lasso_deviance_shift(residual,penalty,penalty_error,radius))
      T<-.vert_coordinate_matrix(s$m,design)
      reported<-drop(T%*%beta);names(reported)<-design
      reported_error<-max(sqrt(rowSums(T*T))*radius+2*(p+1)*.Machine$double.eps*drop(abs(T)%*%abs(beta)))
      if(is.finite(radius)&&reported_error<=1e-8&&radius<=1e-8&&radius*row_bound<=log(2)&&deviance_error<=1e-8*max(1,abs(deviance)))
        return(list(coefficients=reported,deviance=deviance,deviance.error=deviance_error,lambda=lam,
          objective=(current$value+charge(beta))/mass,coefficient.error=reported_error,kkt=sqrt(sum(residual^2))))
      refined<-refined+1L
      if(refined>6L)stop("The lasso numerical certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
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
  # glmnet's null deviance is the intercept-only model (with any offset).
  closed<-if(binomial)unname(-2*(s$m$mass*mean*log(mean)+s$m$mass*(1-mean)*log1p(-mean))) else
    unname(2*(constant+s$m$mass*mean-s$m$mass*mean*log(mean)))
  path<-is.null(lambda);null<-NULL
  if(path||length(offsets))null<-fit_lambda(Inf)
  nulldev<-if(length(offsets))null$deviance else closed
  if(path) {
    # glmnet's sequence: lambda_max makes every slope zero at the null fit;
    # nlambda values decrease geometrically to lambda.min.ratio * lambda_max.
    penalty_scale<-if(standardize)sqrt(s$m$mass*s$spread) else s$m$mass/attr(s$m,"coordinates")$scale[predictors]
    lambda_max<-max(abs(current$gradient[-1])/penalty_scale)
    if(is.null(lambda.min.ratio))lambda.min.ratio<-if(s$m$n<p-1L)1e-2 else 1e-4
    lambda<-lambda_max*lambda.min.ratio^(seq.int(0L,nlambda-1L)/(nlambda-1L))
  }
  results<-vector("list",length(lambda));ratio<-numeric(length(lambda))
  # glmnet stops a default path once the deviance explained saturates
  # (fdev 1e-5, devmax 0.999, at least mnlam 5 values; glmnet.path's rules).
  first<-min(length(lambda),5L)
  for(index in order(lambda,decreasing=TRUE)) {
    results[[index]]<-if(path&&index==1L)null else fit_lambda(lambda[index])
    if(!path)next
    ratio[index]<-1-results[[index]]$deviance/nulldev
    if(index<first||index<2L)next
    gain<-if(binomial)ratio[index]-ratio[index-1L] else ratio[index]-ratio[index-first+1L]
    if(ratio[index]>.999||(binomial&&gain<1e-5)||(!binomial&&gain<1e-4*ratio[index])) {
      results<-results[seq_len(index)];lambda<-lambda[seq_len(index)];break
    }
  }
  if(path)results[[1]]$lambda<-lambda[1]
  list(results=results,nulldev=nulldev,s=s,traffic=traffic,profiles=profiles,passes=passes,
    design=design,predictors=predictors,nobs=s$m$n,offset=length(offsets)>0L,lambda=lambda)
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

# predict.glmnet's linear interpolation of a path in lambda (glmnet's lambda.interp).
.vert_lambda_interp <- function(beta,path,s) {
  k<-length(path)
  if(k==1L)return(beta[,rep(1L,length(s)),drop=FALSE])
  frac<-(path[1]-s)/(path[1]-path[k]);scaled<-(path[1]-path)/(path[1]-path[k])
  frac<-pmin(pmax(frac,min(scaled)),max(scaled))
  coord<-stats::approx(scaled,seq_along(scaled),frac)$y;left<-floor(coord);right<-ceiling(coord)
  frac<-(frac-scaled[right])/(scaled[left]-scaled[right])
  frac[left==right]<-1;frac[abs(scaled[left]-scaled[right])<.Machine$double.eps]<-1
  out<-beta[,left,drop=FALSE]%*%diag(frac,length(s))+beta[,right,drop=FALSE]%*%diag(1-frac,length(s))
  dimnames(out)<-list(rownames(beta),NULL);out
}

# K-fold cross-validation as cv.glmnet(type.measure = "deviance", grouped = TRUE):
# a training fit on each fold's complement (its own default path, or the given
# lambda), its solutions interpolated at the full-data lambdas as
# predict.glmnet does, then the protected deviance of the held-out fold there.
.vert_cv_lasso <- function(formula,data,family,foldid,nfolds,lambda,nlambda,lambda.min.ratio,standardize,weights,subset,
                           offset,control,datasources,na.action) {
  if(!is.character(foldid)||length(foldid)!=1L||!grepl("^[A-Za-z.][A-Za-z0-9._]*$",foldid))
    stop("Name the fold variable (values 1 to nfolds, held by one owner) with foldid=",call.=FALSE)
  if(!is.numeric(nfolds)||length(nfolds)!=1L||nfolds!=floor(nfolds)||nfolds<3)stop("Cross-validation needs at least three folds",call.=FALSE)
  if(!is.null(subset)&&(!is.character(subset)||length(subset)!=1L))stop("Supply the subset as one server expression",call.=FALSE)
  within<-function(extra)if(is.null(subset))extra else paste0("(",subset,") & (",extra,")")
  binomial<-identical(family$family,"binomial");given<-lambda
  if(!is.null(given))given<-sort(given,decreasing=TRUE)
  full<-.vert_lasso(formula,data,family,given,standardize,weights,subset,offset,control,datasources,na.action,
    nlambda=nlambda,lambda.min.ratio=lambda.min.ratio)
  lambda<-full$lambda;traffic<-full$traffic;passes<-full$passes
  folds<-lapply(seq_len(nfolds),function(k) {
    train<-.vert_lasso(formula,data,family,given,standardize,weights,within(sprintf("%s != %d",foldid,k)),offset,control,
      datasources,na.action,nlambda=nlambda,lambda.min.ratio=lambda.min.ratio)
    path<-do.call(cbind,lapply(train$results,`[[`,"coefficients"));rownames(path)<-train$design
    beta<-.vert_lambda_interp(path,train$lambda,lambda)
    held<-.vert_lasso(formula,data,family,NULL,standardize,weights,within(sprintf("%s == %d",foldid,k)),offset,control,
      datasources,na.action,at=beta)
    traffic<<-Map(`+`,traffic,Map(`+`,train$traffic,held$traffic));passes<<-passes+train$passes+held$passes
    list(deviance=held$deviance,error=held$deviance.error,mass=held$mass,nobs=held$nobs,radius=held$radius,
      coefficient.error=vapply(train$results,`[[`,numeric(1),"coefficient.error"))
  })
  D<-do.call(rbind,lapply(folds,`[[`,"deviance"));W<-vapply(folds,`[[`,numeric(1),"mass")
  if(sum(vapply(folds,`[[`,numeric(1),"nobs"))!=full$nobs)
    stop("The folds do not partition the admitted rows; give every row a fold from 1 to nfolds",call.=FALSE)
  raw<-D/W;cvm<-colSums(D)/sum(W)
  cvsd<-sqrt(colSums(W*sweep(raw,2,cvm)^2)/sum(W)/(nfolds-1L))
  fit<-.vert_penalized_shape(full,family,lambda)
  nzero<-setNames(fit$df,colnames(fit$coefficients))
  best<-min(cvm);lambda.min<-max(lambda[cvm<=best]);idmin<-match(lambda.min,lambda)
  lambda.1se<-max(lambda[cvm<=(cvm+cvsd)[idmin]]);id1se<-match(lambda.1se,lambda)
  clip<-if(binomial)max(unlist(lapply(folds,`[[`,"radius")))>stats::qlogis(1-1e-5) else FALSE
  if(isTRUE(clip))warning("A held-out linear predictor may exceed 11.5 in magnitude, where cv.glmnet clips probabilities ",
    "to [1e-5, 1 - 1e-5]; the protected binomial deviance is unclipped",call.=FALSE)
  structure(list(lambda=lambda,cvm=cvm,cvsd=cvsd,cvup=cvm+cvsd,cvlo=cvm-cvsd,nzero=nzero,
    name=c(deviance=if(binomial)"Binomial Deviance" else "Poisson Deviance"),glmnet.fit=fit,
    lambda.min=lambda.min,lambda.1se=lambda.1se,index=matrix(c(idmin,id1se),2,1,dimnames=list(c("min","1se"),"Lambda")),
    fold.deviance=D,fold.weight=W,fold.nobs=vapply(folds,`[[`,numeric(1),"nobs"),
    deviance.error=do.call(rbind,lapply(folds,`[[`,"error")),unclipped=clip,traffic=traffic,passes=passes),
    class="dsvert_cv_lasso")
}

#' Cross-validated binomial and Poisson lasso
#'
#' K-fold cross-validation as \code{cv.glmnet(x, y, family, foldid = foldid)}
#' with the deviance measure: the full-data path fixes lambda; each fold's
#' complement is fitted along it and the held-out deviance is a protected sum
#' at each training solution. \code{foldid} names a variable (values 1 to
#' \code{nfolds}) held by one owner, so both owners use the same folds; every
#' training and held-out fold passes the disclosure rules like any subset.
#' @param formula,data,family,lambda,nlambda,lambda.min.ratio,standardize,weights,subset,offset,control,datasources,na.action
#'   As in \code{ds.vert.lasso}; \code{subset}, if any, is one server expression.
#' @param foldid Name of the fold variable.
#' @param nfolds Number of folds (at least three).
#' @return A \code{cv.glmnet}-shaped list: \code{lambda}, \code{cvm}, \code{cvsd},
#'   \code{cvup}, \code{cvlo}, \code{nzero}, \code{name}, \code{glmnet.fit},
#'   \code{lambda.min}, \code{lambda.1se}, \code{index}, with the fold sums.
#' @export
ds.vert.cv.lasso <- function(formula,data=NULL,family=stats::binomial(),foldid,nfolds=10L,lambda=NULL,nlambda=100L,
                             lambda.min.ratio=NULL,standardize=TRUE,weights=NULL,subset=NULL,na.action=NULL,offset=NULL,
                             control=list(),datasources=NULL) {
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  if(!paste(family$family,family$link)%in%c("binomial logit","poisson log"))
    stop("Cross-validation supports the binomial (logit) and Poisson (log) lasso",call.=FALSE)
  out<-.vert_cv_lasso(formula,data,family,foldid,nfolds,lambda,nlambda,lambda.min.ratio,standardize,weights,subset,offset,
    control,datasources,.vert_na_action(na.action))
  out$call<-match.call();out
}

coef.dsvert_cv_lasso <- function(object,s=c("lambda.1se","lambda.min"),...) {
  s<-match.arg(s);object$glmnet.fit$coefficients[,object$index[if(s=="lambda.min")"min" else "1se",1],drop=FALSE]
}

print.dsvert_cv_lasso <- function(x,...) {
  cat("Cross-validated lasso (",names(x$name),": ",x$name,", ",length(x$fold.weight)," folds)\n\n",sep="")
  i<-x$index[,1];table<-cbind(Lambda=x$lambda[i],Index=i,Measure=x$cvm[i],SE=x$cvsd[i],Nonzero=x$nzero[i])
  rownames(table)<-c("min","1se");print(table,...);invisible(x)
}
