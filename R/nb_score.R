# N = theta^2 I_theta = sum_i w_i [sum_{j=0}^{y_i-1}
# (theta/(theta+j))^2 - theta*p_i^2 - y_i*(1-p_i)^2],
# p_i = mu_i/(theta+mu_i). For integer counts, differentiation gives
# |dN/deta_i| <= (8/27) w_i (y_i+theta) and
# |dN/dlog(theta)| <= (8/27) sum(w*y) + theta*sum(w*p).
# The two y-dependent terms in the latter derivative have opposite signs,
# and each lies between zero and (8/27)*sum(w*y). Also
# |dN/deta_i| <= (8/27)*w_i*max(y_i,theta), so admitted squares can replace
# a worst-row bound by Cauchy--Schwarz. On a component ball, sum(w*p) grows
# by at most exp(B*r_beta+r_theta), since |d log(p)/d logit(p)|<=1.
# Integrate over the joint root ball and its certified component enclosures.
# Each line segment to a root stays inside both enclosures, so either the
# Euclidean gradient bound or the sum of component bounds can be used.
.vert_nb_theta_drift <- function(theta,mass,ysum,row_bound,radius,beta_radius=radius,theta_radius=radius,
                                 design_square=NULL,response_square=NULL,probability_sum=NULL) {
  if(any(!is.finite(c(radius,beta_radius,theta_radius)))||min(radius,beta_radius,theta_radius)<0)return(Inf)
  if(radius==0)return(0)
  beta_radius<-min(radius,beta_radius);theta_radius<-min(radius,theta_radius)
  theta_upper<-theta*exp(theta_radius);upper<-theta_upper*mass
  beta<-(8/27)*(ysum+upper)*row_bound
  if(!is.null(design_square)||!is.null(response_square)) {
    if(length(design_square)!=1L||length(response_square)!=1L||
       any(!is.finite(c(design_square,response_square)))||min(design_square,response_square)<0)return(Inf)
    beta<-min(beta,(8/27)*sqrt((response_square+theta_upper^2*mass)*design_square)*(1+64*.Machine$double.eps))
  }
  if(!is.null(probability_sum)) {
    if(length(probability_sum)!=1L||!is.finite(probability_sum)||probability_sum<0)return(Inf)
    upper<-theta_upper*min(mass,exp(row_bound*beta_radius+theta_radius)*probability_sum)*(1+64*.Machine$double.eps)
  }
  dispersion<-(8/27)*ysum+upper
  (1+128*.Machine$double.eps)*min(radius*sqrt(beta^2+dispersion^2),beta*beta_radius+dispersion*theta_radius)
}

.vert_nb_squares <- function(m,response,predictors,intercept) {
  x<-.vert_raw_gram(m,predictors,intercept);y<-.vert_raw_gram(m,response,FALSE)
  if(is.null(x)||is.null(y))return(list(design=NULL,response=NULL))
  list(design=sum(diag(x$value)+diag(x$error))*(1+64*nrow(x$value)*.Machine$double.eps),
    response=unname(y$value[1,1]+y$error[1,1])*(1+64*.Machine$double.eps))
}

# A log-linear working model with Gaussian covariates gives
# Cov(X,Y) = E(Y) Cov(X) beta. It proposes a start using released moments
# only; neither this distribution nor its moment estimate of theta enters
# the protected likelihood or the final joint-information certificate.
.vert_nb_proposal <- function(m,response,predictors) {
  tryCatch({
    mean<-unname(m$center[response]);center<-unname(m$center[predictors])
    if(!is.finite(mean)||mean<=0||!length(predictors))return(NULL)
    covariance<-m$scatter[predictors,predictors,drop=FALSE]/m$mass
    beta<-drop(solve(covariance,m$scatter[predictors,response]/m$mass))/mean
    variance<-sum(beta*drop(covariance%*%beta))
    intercept<-log(mean)-sum(center*beta)-variance/2
    overdispersion<-(m$scatter[response,response]/m$mass+mean^2-mean)/(mean^2*exp(variance))-1
    theta<-if(is.finite(overdispersion)&&overdispersion>0)1/overdispersion else NULL
    if(any(!is.finite(c(intercept,beta))))return(NULL)
    list(beta=c(intercept,beta),theta=theta)
  },error=function(e)NULL)
}

.vert_nb <- function(formula,data,weights,subset,offset,control,datasources,na.action,init.theta=NULL) {
  conns<-.dsvert_datasources(datasources)
  base<-.vert_protected_moments(formula,data,conns,subset,fraction=52L,family="negative.binomial",
    weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  m<-base$moments;terms<-base$recipe$terms;intercept<-attr(terms,"intercept")==1L
  names<-vapply(base$columns,`[[`,character(1),"name");response<-names[1];predictors<-names[-1]
  design<-c(if(intercept)"(Intercept)",predictors);p<-length(design);mass<-m$mass;ysum<-mass*m$center[response]
  xy<-m$scatter[predictors,response]+mass*m$center[predictors]*m$center[response]
  gram<-m$scatter[predictors,predictors,drop=FALSE]+mass*outer(m$center[predictors],m$center[predictors])
  if(intercept) {xy<-c(ysum,xy);first<-mass*m$center[predictors];gram<-rbind(c(mass,first),cbind(first,gram))}
  raw_error<-attr(m,"raw.error")
  y_error<-if(is.null(raw_error))0 else raw_error$first[response]
  xy_error<-.vert_xy_error(m,response,predictors,intercept)
  scale<-c(diag(gram),mass);traffic<-attr(m,"traffic");profiles<-list(attr(m,"profiles"))
  three<-length(conns)==3L
  # First accurate proposal only; retain the former full-precision sequence
  # when any coefficient, SE, theta or statistic certificate rejects it.
  precision_proposal<-three
  fraction<-if(three)50L else 52L;tolerance<-if(three)1e-12 else 1e-14
  score_budget<-if(three)1e-6 else tolerance
  row_bound<-0;evaluations<-0L;iterations<-0L;coefficient_goal<-if(three)1e-9 else 1e-11;last_inverse<-NULL
  information_passes<-0L;information_target<-NULL
  previous_error<-Inf;stagnant<-0L
  maxit<-if(is.null(control$maxit))100L else control$maxit
  start<-setNames(rep(0,p+1L),c(design,"log(theta)"))
  if(intercept)start[1]<-log(max(m$center[response],.Machine$double.eps))
  theta<-if(is.null(init.theta))max(.1,m$center[response]^2/max(m$scatter[response,response]/mass-m$center[response],.1)) else init.theta
  if(length(theta)!=1L||!is.finite(theta)||theta<=0)stop("Supply a positive finite init.theta",call.=FALSE)
  start[p+1L]<-log(theta);starting_inverse<-NULL
  if(three&&intercept&&!length(base$plan$offsets)) {
    proposal<-.vert_nb_proposal(m,response,predictors)
    if(!is.null(proposal)) {
      start[seq_len(p)]<-proposal$beta
      if(is.null(init.theta)&&!is.null(proposal$theta))start[p+1L]<-log(proposal$theta)
      t<-exp(start[p+1L])
      working<-.vert_gaussian_information(m,predictors,proposal$beta,function(eta)t*stats::plogis(eta-log(t)))
      if(!is.null(working))starting_inverse<-tryCatch(chol2inv(chol(working)),error=function(e)NULL)
      if(!is.null(starting_inverse)&&any(!is.finite(starting_inverse)))starting_inverse<-NULL
    }
  }
  run<-function(b,kind,budget=tolerance) {
    beta<-b[seq_len(p)];theta<-exp(b[p+1L]);args<-list(coefficients=as.list(beta),theta=theta)
    bands<-.vert_model_call(conns,data,base$model,"bands",args)
    row_bound<<-sqrt(sum(vapply(bands,function(z)z$design_radius^2,numeric(1))))
    radius<-lapply(bands,`[[`,"radius")
    budget<-if(kind=="information")tolerance else max(tolerance,score_budget)
    approx<-c(args,list(kind=kind,radius=radius,tolerance=budget))
    series<-.vert_model_call(conns[1],data,base$model,"series",approx)[[1]]$series
    approximation<-list(theta=theta,radius=radius,tolerance=budget,series=series)
    pass_fraction<-fraction
    if(three&&kind=="score"&&budget>tolerance) {
      pass_fraction<-min(fraction,32L)
      approximation$quantization_target<-budget*min(mass,ysum+theta*mass)/4
    }
    if(three&&kind=="information"&&information_passes==0L&&!is.null(information_target)) {
      pass_fraction<-min(fraction,32L);approximation$quantization_target<-information_target
    }
    z<-.vert_score_pass(base,beta,kind,data,conns,pass_fraction,approximation)
    predictor_error<-sum(vapply(bands,function(x)if(is.null(x$predictor_error))0 else x$predictor_error,numeric(1)))
    if(!three)z$function_error<-z$function_error+c(mean=.25,information=.25,softplus=1)[names(z$function_error)]*predictor_error
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    z$radius<-sum(unlist(radius));z$accurate<-budget<=tolerance;z
  }
  evaluate<-function(b) {
    evaluations<<-evaluations+1L;message("Negative-binomial score evaluation ",evaluations,".")
    used<-max(tolerance,score_budget)
    z<-run(b,"score",used);theta<-exp(b[p+1]);v<-z$value;e<-z$error;k<-p+2L
    gradient<-v[1L+seq_len(p)]-xy
    gt<-theta*(v[k]+v[k+3L])-v[k+1L]+ysum
    value<-v[1]-sum(b[seq_len(p)]*xy)+ysum*log(theta)-v[k+2L]-sum(v[k+4:5])
    score_scale<-sqrt(diag(gram))*(sqrt(m$scatter[response,response]+mass*m$center[response]^2)+theta*sqrt(mass))
    egrad<-e[1L+seq_len(p)]+score_scale*z$function_error["mean"]+xy_error
    et<-theta*(e[k]+e[k+3L]+mass*z$function_error["softplus"])+e[k+1L]+(ysum+theta*mass)*z$function_error["mean"]+y_error
    ev<-e[1]+(ysum+theta*mass)*z$function_error["softplus"]+e[k+2L]+sum(e[k+4:5])+sum(abs(b[seq_len(p)])*xy_error)+abs(log(theta))*y_error
    if(three&&!z$accurate&&sqrt(sum(c(gradient,gt)^2))<=max(1e-5,4*sqrt(sum(c(egrad,et)^2)))) {
      score_budget<<-tolerance;return(evaluate(b))
    }
    list(value=value,gradient=c(gradient,gt),error=c(ev,egrad,et),radius=z$radius,accurate=z$accurate,
      score_intercept=v[k+1L]-ysum,intercept_error=e[k+1L]+(ysum+theta*mass)*z$function_error["mean"]+y_error,
      saturated=v[k+6L],saturated_error=e[k+6L])
  }
  pairs<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE);np<-length(pairs)
  unpack<-function(v) {h<-matrix(0,p,p,dimnames=list(design,design));for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-v[k]};h}
  inverse_bound<-function(h,inverse) {
    dim<-nrow(h);eps<-.Machine$double.eps
    residual<-max(rowSums(abs(diag(1,dim)-h%*%inverse)))+
      dim*eps/(1-dim*eps)*max(rowSums(abs(h)%*%abs(inverse)))
    list(norm=if(residual<1)max(rowSums(abs(inverse)))/(1-residual) else Inf,residual=residual)
  }
  refine<-.vert_refinement("The negative-binomial fit",if(three)9L else 8L)
  repeat {
    refine()
    theta<-exp(start[p+1]);curvature<-max(1e-4,theta*m$center[response]/(theta+m$center[response]))
    initial<-matrix(0,p+1,p+1);initial[seq_len(p),seq_len(p)]<-.vert_inverse(gram)/curvature
    if(!is.null(starting_inverse))initial[seq_len(p),seq_len(p)]<-starting_inverse
    # A null-model scale for log(theta), approaching the Poisson-limit Fisher
    # curvature. This only proposes BFGS steps; the objective search and final
    # joint-information certificate still decide acceptance.
    theta_curvature<-if(three)max(1e-4,.5*mass*(m$center[response]/(theta+m$center[response]))^2) else mass
    initial[p+1,p+1]<-1/theta_curvature
    if(!is.null(last_inverse))initial<-last_inverse
    final_metric<-initial
    opt<-.vert_bfgs(evaluate,start,scale,maxit=maxit,initial_inverse=initial,
      stop_test=function(b,z,h){final_metric<<-h;isTRUE(z$accurate)&&(2*max(rowSums(abs(h)))*sqrt(sum(z$gradient^2))<coefficient_goal||
        sqrt(sum(z$gradient^2))<=2*sqrt(sum(z$error[-1]^2)))})
    if(!opt$converged)stop("The protected negative-binomial score did not converge",call.=FALSE)
    iterations<-iterations+opt$iterations;b<-opt$coefficients;theta<-exp(b[p+1])
    message("Computing negative-binomial information at the final coefficients.")
    information_target<-.vert_information_budget(final_metric,1e-8)/(8*(p+1L)*max(1,theta^2,1/theta^2))
    if(!is.finite(information_target)||information_target<=0)information_target<-NULL
    z<-run(b,"information");information_passes<-information_passes+1L
    v<-z$value;e<-z$error;k<-2*np;hbeta<-unpack(v[seq_len(np)])
    expected<-theta*unpack(v[np+seq_len(np)])
    cross<-theta*v[k+seq_len(p)]-v[k+p+seq_len(p)]
    htheta<-opt$evaluation$gradient[p+1]+(v[k+2*p+1]-2*theta*v[k+2*p+2]+theta^2*v[k+2*p+3])
    score0<-opt$evaluation
    htheta<-htheta+score0$score_intercept
    h<-rbind(cbind(hbeta,cross),c(cross,htheta));inverse<-.vert_inverse(h)
    information_error<-.vert_nb_information_error(e,p,theta,ysum+theta*mass,mass,max(1,row_bound),
      z$function_error,score0$error[p+2L],score0$intercept_error)
    inverse_error<-inverse_bound(h,inverse)
    lower<-1/inverse_error$norm-information_error
    g<-sqrt(sum((abs(score0$gradient)+score0$error[-1])^2));radius<-2*g/lower
    # Conservative third-derivative envelope on the candidate coefficient ball.
    # For integer y, polygamma differences telescope; t^j |difference| is
    # bounded by (j-1)! y. Link derivatives are bounded by one.
    lipschitz<-32*(ysum+theta*exp(max(0,radius))*mass*(score0$radius+max(1,row_bound)*max(0,radius)+2))*max(1,row_bound)^3
    valid<-is.finite(radius)&&radius>=0&&lipschitz*radius<lower/2
    parameter_error<-.vert_nb_parameter_error(h,inverse,score0$gradient,score0$error[-1],information_error,lipschitz,radius)
    beta_radius<-min(radius,sqrt(sum(parameter_error[seq_len(p)]^2)))
    theta_radius<-min(radius,parameter_error[p+1L])
    theta_error<-theta*expm1(theta_radius)
    valid<-valid&&is.finite(beta_radius)&&beta_radius<=1e-8&&is.finite(theta_error)&&theta_error<=1e-8
    covariance<-.vert_inverse(expected);theta_info<-(htheta-score0$gradient[p+1])/theta^2
    se_theta<-1/sqrt(theta_info)
    # Bound covariance drift from the certified root ball and factor error.
    change<-p*theta*max(e[np+seq_len(np)])+p*theta*mass*row_bound^2*z$function_error["mean"]+
      max(rowSums(abs(expected)))*expm1(theta_radius+row_bound*beta_radius)
    expected_error<-inverse_bound(expected,covariance);norm<-expected_error$norm
    cov_error<-if(norm*change<1)norm^2*change/(1-norm*change)+norm*expected_error$residual else Inf
    se_error<-max(cov_error/(sqrt(diag(covariance))+sqrt(pmax(0,diag(covariance)-cov_error))))
    theta_total_error<-e[k+2*p+1]+2*theta*e[k+2*p+2]+theta^2*e[k+2*p+3]+score0$intercept_error+
      (ysum+theta*mass)*z$function_error["information"]+2*theta*mass*z$function_error["mean"]
    # I_theta = D - A, with D=sum(w*(trigamma(theta)-trigamma(y+theta)))
    # and A=sum(w*(y/(theta+mu)^2 + mu^2/(theta*(theta+mu)^2))).
    # D and A are nonnegative. On the coefficient ball their relative changes
    # are bounded by exp(2*r) and exp((3+2*B)*r), respectively.
    theta_same_error<-theta_total_error/theta^2
    theta_info_error<-.vert_nb_theta_error(v[k+2*p+3],e[k+2*p+3],theta_info,theta_same_error,row_bound,theta_radius,beta_radius)
    mass_error<-if(is.null(raw_error$mass))0 else raw_error$mass
    squares<-.vert_nb_squares(m,response,predictors,intercept)
    probability_sum<-(abs(v[k+2*p+2])+e[k+2*p+2]+(mass+mass_error)*z$function_error["mean"])*(1+64*.Machine$double.eps)
    theta_change<-.vert_nb_theta_drift(theta,mass+mass_error,
      ysum+y_error+4*.Machine$double.eps*abs(ysum),row_bound,radius,beta_radius,theta_radius,
      squares$design,squares$response,probability_sum)
    theta_info_error<-min(theta_info_error,exp(2*theta_radius)*(theta_total_error+theta_change)/theta^2+
      abs(theta_info)*expm1(2*theta_radius))
    reported<-.vert_coordinate_report(.vert_coordinate_matrix(m,design),b[seq_len(p)],covariance,beta_radius,cov_error)
    valid<-valid&&reported$coef<=1e-8&&reported$se<=1e-8
    theta_se_error<-if(theta_info>theta_info_error)theta_info_error/(sqrt(theta_info)*sqrt(theta_info-theta_info_error)*(sqrt(theta_info)+sqrt(theta_info-theta_info_error))) else Inf
    # Saturated NB likelihood also moves with theta. For integer y,
    # |d saturated/d log(theta)| = theta*(sum_{j=0}^{y-1}1/(theta+j)
    # - log1p(y/theta)) <= y. Charge its drift on the theta component ball.
    deviance_error<-2*(score0$error[1]+score0$saturated_error+g*radius+(ysum+y_error)*theta_radius)
    if(valid&&is.finite(se_error)&&se_error<=1e-8&&is.finite(theta_se_error)&&theta_se_error<=1e-8&&
       score0$error[1]+g*radius<=1e-8*max(1,abs(score0$value))&&
       deviance_error<=1e-8*max(1,abs(2*(score0$value-score0$saturated))))break
    error_ratio<-max(beta_radius,theta_error,se_error,theta_se_error,reported$coef,reported$se)/1e-8
    stagnant<-if(is.finite(previous_error)&&error_ratio>=.9*previous_error)stagnant+1L else 0L
    previous_error<-error_ratio
    if(stagnant>=2L)stop("The negative-binomial numerical certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    if(precision_proposal) {
      fraction<-56L;tolerance<-1e-14;precision_proposal<-FALSE
      previous_error<-Inf;stagnant<-0L
    } else {fraction<-fraction+4L;tolerance<-tolerance/16}
    score_budget<-tolerance;start<-b;coefficient_goal<-coefficient_goal/16;last_inverse<-inverse
    message("Refining negative-binomial precision to meet the inference error budget (coefficient bound ",
      signif(radius,3),", SE bound ",signif(se_error,3),", theta SE bound ",signif(theta_se_error,3),").")
    # XY is part of the score's error budget too. Refining only link passes
    # would leave the original moment error as an irreducible stopping floor.
    old<-base
    base<-.vert_protected_moments(formula,data,conns,subset,fraction=fraction,family="negative.binomial",
      weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action)
    .vert_model_call(conns,data,old$model,"close")
    .vert_request(conns,call("vertCloseDS",session=old$plan$session))
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns))stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    m<-base$moments;mass<-m$mass;ysum<-mass*m$center[response]
    traffic<-Map(`+`,traffic,attr(m,"traffic"));profiles[[length(profiles)+1L]]<-attr(m,"profiles")
    xy<-m$scatter[predictors,response]+mass*m$center[predictors]*m$center[response]
    gram<-m$scatter[predictors,predictors,drop=FALSE]+mass*outer(m$center[predictors],m$center[predictors])
    if(intercept){xy<-c(ysum,xy);first<-mass*m$center[predictors];gram<-rbind(c(mass,first),cbind(first,gram))}
    scale<-c(diag(gram),mass);raw_error<-attr(m,"raw.error")
    y_error<-if(is.null(raw_error))0 else raw_error$first[response]
    xy_error<-.vert_xy_error(m,response,predictors,intercept)
  }
  deviance<-2*(score0$value-score0$saturated)
  # The null fit has its own optimizer; keep its previous precision schedule.
  if(precision_proposal){fraction<-56L;tolerance<-1e-14;score_budget<-tolerance}
  null_start<-b;null_start[seq_len(p)]<-0
  if(intercept) {
    null_start[1]<-log(max(m$center[response],.Machine$double.eps))
    null_eval<-function(a) {q<-null_start;q[1]<-a;z<-evaluate(q);z$gradient<-z$gradient[1];z$error<-z$error[1:2];z}
    null_fit<-.vert_bfgs(null_eval,null_start[1],mass,maxit=maxit)
    if(!null_fit$converged)stop("The negative-binomial null model did not converge",call.=FALSE)
    null_value<-null_fit$evaluation$value
  } else null_value<-evaluate(null_start)$value
  fit<-list(deviance=deviance,null.deviance=2*(null_value-score0$saturated),coefficients=setNames(b[seq_len(p)],design),covariance=covariance,se=sqrt(diag(covariance)),
    theta=theta,SE.theta=se_theta,twologlik=-2*score0$value,aic=2*score0$value+2*(p+1),
    rank=p,df.residual=m$n-p,df.null=m$n-as.integer(intercept),nobs=m$n,dispersion=1,
    family=MASS::negative.binomial(theta),formula=stats::as.formula(formula),terms=terms,
    converged=TRUE,iter=iterations,score.evaluations=evaluations,information.passes=information_passes,traffic=traffic,profiles=profiles,
    score.error=beta_radius,se.error=se_error,theta.error=theta_error,theta.se.error=theta_se_error,
    logLik.error=score0$error[1]+g*radius,deviance.error=deviance_error,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local floating point is not fully certified")
  fit<-lapply(fit,function(value)if(is.numeric(value)&&length(value)==1L&&!is.matrix(value))unname(value) else value)
  fit<-.vert_coordinate_fit(fit,m,reported)
  class(fit)<-c("dsvert_negbin","dsvert_glm","negbin","glm","lm");fit
}

.vert_nb_information_error <- function(error,p,theta,response_mass,mass,row_bound,function_error,score_error,intercept_error) {
  np<-p*(p+1L)/2L;k<-2L*np
  beta<-max(error[seq_len(np)])+response_mass*row_bound^2*function_error['information']
  cross<-max(theta*error[k+seq_len(p)]+error[k+p+seq_len(p)])+
    row_bound*(theta*mass*function_error['mean']+response_mass*function_error['information'])
  dispersion<-error[k+2L*p+1L]+2*theta*error[k+2L*p+2L]+theta^2*error[k+2L*p+3L]+
    score_error+intercept_error+response_mass*function_error['information']+2*theta*mass*function_error['mean']
  max(p*beta+cross,p*cross+dispersion)*(1+64*.Machine$double.eps*(p+1L))
}

.vert_nb_parameter_error <- function(h,inverse,gradient,gradient_error,information_error,lipschitz,radius) {
  n<-length(gradient);eps<-.Machine$double.eps
  if(!is.finite(radius)||radius<0)return(rep(Inf,n))
  gamma<-n*eps/(1-n*eps)
  residual<-max(rowSums(abs(diag(1,n)-inverse%*%h)))+4*gamma*(1+max(rowSums(abs(inverse)%*%abs(h))))
  norm<-max(rowSums(abs(inverse)))
  correction<-abs(drop(inverse%*%gradient))+gamma*drop(abs(inverse)%*%abs(gradient))
  error<-drop(abs(inverse)%*%gradient_error)*(1+2*gamma)
  # For the already certified root ball, Taylor's formula gives
  # delta = -V*g + (I-V*H)*delta - V*remainder. The remainder is at most
  # L*r^2/2; same-point information error contributes ||V||*E*r.
  (correction+error+residual*radius+norm*(information_error*radius+lipschitz*radius^2/2))*(1+8*gamma+64*eps)
}

.vert_nb_theta_error <- function(D,D_error,information,information_error,row_bound,radius,beta_radius=radius) {
  if(!is.finite(radius)||radius<0||!is.finite(beta_radius)||beta_radius<0)return(Inf)
  upper<-max(0,D+D_error);A<-max(0,upper-information+information_error)
  information_error+upper*expm1(2*radius)+A*expm1(3*radius+2*row_bound*beta_radius)
}

logLik.dsvert_negbin <- function(object,...)structure(object$twologlik/2,df=object$rank+1L,nobs=object$nobs,class="logLik")

summary.dsvert_negbin <- function(object,dispersion=1,...) {
  out<-c(summary.dsvert_glm(object,dispersion=dispersion,...),object[c("theta","SE.theta","twologlik")])
  class(out)<-c("summary.negbin","summary.glm");out
}

#' Negative-binomial regression with estimated dispersion
#' @export
ds.vert.glm.nb <- function(formula,data=NULL,weights=NULL,subset=NULL,na.action=NULL,
                           offset=NULL,control=list(),init.theta=NULL,datasources=NULL,...) {
  out<-ds.vert.nb(formula,data,weights,subset,na.action,offset,control,init.theta,datasources,...)
  out$call<-match.call();out
}
