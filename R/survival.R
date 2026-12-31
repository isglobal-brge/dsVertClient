# Discrete-time survival as the logistic glm on survSplit's person-period rows,
# fitted without expanding rows: every period effect is a public shift of the
# protected logistic factors and at-risk indicators stay at the time owner.
.vert_surv_formula <- function(formula) {
  if(is.character(formula))formula<-stats::as.formula(formula,env=baseenv())
  if(!inherits(formula,"formula")||length(formula)!=3L)stop("Supply a formula Surv(time, event) ~ terms",call.=FALSE)
  lhs<-formula[[2]];head<-if(is.call(lhs))lhs[[1]] else NULL
  if(is.null(head)||!(identical(head,quote(Surv))||identical(head,quote(survival::Surv)))||length(lhs)!=3L)
    stop("The response must be Surv(time, event)",call.=FALSE)
  if(!is.null(names(lhs))&&any(!names(lhs)[-1]%in%c("","time","event")))stop("Use Surv(time, event) for right-censored periods",call.=FALSE)
  time<-lhs[[2]];event<-lhs[[3]]
  if(!is.null(names(lhs))&&identical(names(lhs)[2],"event")){time<-lhs[[3]];event<-lhs[[2]]}
  intercept<-attr(stats::terms(formula),"intercept")==1L
  f<-formula;f[[2]]<-event
  if(!intercept)f<-stats::update(f,.~.+1)
  list(formula=f,time=paste(deparse(time),collapse=""),intercept=intercept)
}

.vert_survival <- function(formula,data,breaks,weights,subset,offset,control,datasources,na.action,link="logit") {
  conns<-.dsvert_datasources(datasources);parsed<-.vert_surv_formula(formula)
  if(!link%in%c("logit","cloglog"))stop("Use the logit or complementary log-log link",call.=FALSE)
  cloglog<-link=="cloglog"
  if(!length(conns)%in%2:3)stop("Discrete-time survival needs two or three owners",call.=FALSE)
  if(!is.numeric(breaks)||!length(breaks)||any(!is.finite(breaks))||any(breaks<=0)||any(diff(breaks)<=0))
    stop("Supply positive increasing breaks, as the cut points of survival::survSplit",call.=FALSE)
  prepare<-function(fraction).vert_protected_moments(parsed$formula,data,conns,subset,fraction=fraction,family="survival",
    weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action,
    survival=list(time=parsed$time,breaks=breaks,link=if(cloglog)"cloglog"))
  # Three owners: the certified three-owner series and four quantized factors
  # start coarser, as for the logistic; the certificate refines both.
  three<-length(conns)==3L
  fraction<-if(three)48L else 56L;base<-prepare(fraction)
  close<-function(base) {
    try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE)
    try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE)
  }
  on.exit(close(base),add=TRUE)
  m<-base$moments;k<-as.integer(base$plan$periods)
  predictors<-vapply(base$columns[-1],`[[`,character(1),"name");p<-length(predictors);size<-p+1L;dimension<-p+k
  labels<-c(predictors,paste0("period",seq_len(k)))
  gram<-m$scatter[predictors,predictors,drop=FALSE]+m$mass*outer(m$center[predictors],m$center[predictors])
  gram_bound<-diag(gram)
  if(!is.null(attr(m,"raw.error")))gram_bound<-gram_bound+diag(attr(m,"raw.error")$second[predictors,predictors,drop=FALSE])
  traffic<-attr(m,"traffic");profiles<-list(attr(m,"profiles"));tolerance<-if(three)1e-11 else 1e-14
  score_budget<-if(three)1e-7 else tolerance
  evaluations<-iterations<-information_passes<-0L;row_bound<-0;coefficient_goal<-1e-11;last_inverse<-NULL
  initial_evaluation<-NULL;information_target<-NULL
  predictor_error<-0
  # Lipschitz constants of each link function in t, for the local predictor
  # error; the cloglog slopes 1/2, 0.63 and 0.43 are certified by MPFR
  # intervals in dsVert's tests (1 is used for 0.63).
  lipschitz<-if(cloglog)c(cmean=.5,cinformation=1,csoftplus=1,cobserved=.43) else c(mean=.25,information=.25,softplus=1)
  maxit<-if(is.null(control$maxit))100L else control$maxit
  run<-function(b,kind,budget=tolerance) {
    coefficients<-c(0,b[seq_len(p)]);alpha<-b[p+seq_len(k)];approximation<-NULL
    if(kind!="constants") {
      args<-list(coefficients=as.list(unname(coefficients)),periods=as.list(unname(alpha)))
      bands<-.vert_model_call(conns,data,base$model,"bands",args)
      row_bound<<-sqrt(sum(vapply(bands,function(x)x$design_radius^2,numeric(1))))
      # One rectangle for every period lets the other owner keep one vector per
      # factor in score passes; it covers each period's shifted predictor.
      common<-lapply(bands,function(x)max(unlist(x$radius)))
      radius<-rep(list(common),k)
      args<-c(args,list(kind=kind,radius=radius,tolerance=budget))
      series<-.vert_model_call(conns[1],data,base$model,"series",args)[[1]]$series
      approximation<-list(periods=as.list(unname(alpha)),radius=radius,tolerance=budget,series=series)
      if(three&&cloglog&&kind=="gradient")approximation$gradient_sum<-TRUE
    }
    pass_fraction<-fraction
    if(three&&kind=="gradient"&&budget>tolerance) {
      pass_fraction<-min(fraction,32L)
      approximation$quantization_target<-budget*m$mass/4
    }
    if(three&&kind%in%c("information","observed")&&information_passes==0L&&!is.null(information_target)) {
      pass_fraction<-min(fraction,32L);approximation$quantization_target<-information_target
    }
    z<-.vert_score_pass(base,unname(coefficients),kind,data,conns,pass_fraction,approximation)
    if(kind!="constants")for(j in seq_len(k)) {
      error<-sum(vapply(bands,function(x)x$predictor_error[[j]],numeric(1)));predictor_error<<-max(predictor_error,error)
      for(fun in names(lipschitz)) {
        label<-paste0(fun,j)
        if(!three&&label%in%names(z$function_error))z$function_error[label]<-z$function_error[label]+lipschitz[[fun]]*error
      }
    }
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles;z
  }
  events<-events_error<-risk<-risk_error<-person_periods<-linear<-linear_error<-yoffset<-offset_error<-NULL
  constants<-function() {
    z<-run(rep(0,dimension),"constants");v<-z$value;e<-z$error
    events<<-v[seq_len(k)];events_error<<-e[seq_len(k)]
    risk<<-v[k+seq_len(k)];risk_error<<-e[k+seq_len(k)]
    person_periods<<-v[2L*k+1L]
    if(abs(person_periods-round(person_periods))>e[2L*k+1L]||e[2L*k+1L]>=.25)stop("Inconsistent person-period total",call.=FALSE)
    person_periods<<-unname(round(person_periods))
    linear<<-v[2L*k+1L+seq_len(size)];linear_error<<-e[2L*k+1L+seq_len(size)]
    yoffset<<-sum(tail(v,length(conns)));offset_error<<-sum(tail(e,length(conns)))
  }
  constants()
  hazard<-events/risk
  if(any(!is.finite(hazard))||any(hazard<=0|hazard>=1))stop("Every survival period needs events and survivors",call.=FALSE)
  start<-setNames(c(rep(0,p),if(cloglog)log(-log1p(-hazard)) else stats::qlogis(hazard)),labels)
  if(three&&cloglog) {
    # Decide when to buy information in the reported coefficient units. This
    # is only a stopping proposal; the final coefficient and SE bounds decide.
    unit<-.vert_survival_reported(rep(0,dimension),diag(dimension),
      list(coef=1,covariance=0,same=0,exponent=0),p,k,parsed$intercept,m)$coef
    coefficient_goal<-1e-8/max(1,unit)
  }
  mass_bound<-sum(risk)+sum(risk_error)
  evaluate<-function(b) {
    evaluations<<-evaluations+1L;message("Survival score evaluation ",evaluations,".")
    used<-max(tolerance,score_budget)
    z<-run(b,"gradient",used);bound<-max(z$function_error)
    result<-function(gradient,error) {
      if(used>tolerance&&(sqrt(sum(gradient^2))<=4*sqrt(sum(error^2))||
         max(abs(gradient)/sqrt(pmax(scale,1)))<=1e-4)) {
        score_budget<<-tolerance
        return(evaluate(b))
      }
      list(value=NA_real_,gradient=gradient,error=c(0,error),accurate=used<=tolerance)
    }
    if(cloglog) {
      # Exact exponentials of the at-risk rows without an event, minus the
      # event rows' certified u/expm1(u) totals; no linear term.
      if(three) {
        gradient<-z$value
        error<-z$error+c(sqrt(k*mass_bound*gram_bound)*bound,(events+events_error)*bound)
      } else {
        v<-matrix(z$value[seq_len(size*k)],size,k)-matrix(z$value[size*k+seq_len(size*k)],size,k)
        e<-matrix(z$error[seq_len(size*k)],size,k)+matrix(z$error[size*k+seq_len(size*k)],size,k)
        gradient<-c(rowSums(v[-1,,drop=FALSE]),v[1,])
        error<-c(rowSums(e[-1,,drop=FALSE])+sqrt(k*mass_bound*gram_bound)*bound,e[1,]+(events+events_error)*bound)
      }
      return(result(gradient,error))
    }
    # Three owners return each period's intercept total and the slope totals
    # summed over periods; two owners every period's totals.
    if(three){total<-z$value[seq_len(k)];total_error<-z$error[seq_len(k)];slope<-z$value[k+seq_len(p)];slope_error<-z$error[k+seq_len(p)]} else {
      v<-matrix(z$value,size,k);e<-matrix(z$error,size,k)
      total<-v[1,];total_error<-e[1,];slope<-rowSums(v[-1,,drop=FALSE]);slope_error<-rowSums(e[-1,,drop=FALSE])
    }
    gradient<-c(slope-linear[-1],total-events)
    # Each person is at risk in at most k periods: sum over rows and periods of
    # w*|x| is at most sqrt(k * person-period mass * sum(w*x^2)).
    error<-c(slope_error+linear_error[-1]+sqrt(k*mass_bound*gram_bound)*bound,
      total_error+events_error+(risk+risk_error)*bound)
    result(gradient,error)
  }
  pairs<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE);np<-length(pairs)
  # Bounds on sum over person-periods of w*|x_a*x_b| for every information
  # entry: the function error and the cloglog curvature drift scale by them.
  mass_matrix<-function() {
    m<-matrix(0,dimension,dimension)
    if(p)m[seq_len(p),seq_len(p)]<-k*sqrt(outer(gram_bound,gram_bound))
    if(p){cross<-sqrt(outer(gram_bound,risk+risk_error));m[seq_len(p),p+seq_len(k)]<-cross;m[p+seq_len(k),seq_len(p)]<-t(cross)}
    m[p+seq_len(k),p+seq_len(k)]<-diag(risk+risk_error,k);m
  }
  # Event rows only: each person has at most one, so sum w|x_a x_b| <= sqrt(G_aa G_bb).
  event_mass<-function() {
    m<-matrix(0,dimension,dimension);mass<-events+events_error
    if(p)m[seq_len(p),seq_len(p)]<-sqrt(outer(gram_bound,gram_bound))
    if(p){cross<-sqrt(outer(gram_bound,mass));m[seq_len(p),p+seq_len(k)]<-cross;m[p+seq_len(k),seq_len(p)]<-t(cross)}
    m[p+seq_len(k),p+seq_len(k)]<-diag(mass,k);m
  }
  # One information layout (Fisher, or the observed information after it):
  # the series error scales by the at-risk masses, or by the event masses for
  # the observed information, whose rows without an event are exact.
  assemble<-function(info,observed=FALSE) {
    h<-e<-matrix(0,dimension,dimension,dimnames=list(labels,labels))
    at<-if(observed)np+size*k else 0L
    labels_error<-grep(if(observed)"^cobserved" else "information",names(info$function_error),value=TRUE)
    bound<-if(length(labels_error))max(info$function_error[labels_error]) else 0
    mass<-if(observed)event_mass() else mass_matrix()
    for(j in seq_along(pairs)) {
      ij<-pairs[[j]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[at+j]
      e[ij[1],ij[2]]<-e[ij[2],ij[1]]<-info$error[at+j]+mass[ij[1],ij[2]]*bound
    }
    v<-matrix(info$value[at+np+seq_len(size*k)],size,k);ve<-matrix(info$error[at+np+seq_len(size*k)],size,k)
    if(p) {
      h[seq_len(p),p+seq_len(k)]<-v[-1,,drop=FALSE];h[p+seq_len(k),seq_len(p)]<-t(v[-1,,drop=FALSE])
      cross_error<-ve[-1,,drop=FALSE]+mass[seq_len(p),p+seq_len(k),drop=FALSE]*bound
      e[seq_len(p),p+seq_len(k)]<-cross_error;e[p+seq_len(k),seq_len(p)]<-t(cross_error)
    }
    h[p+seq_len(k),p+seq_len(k)]<-diag(v[1,],k)
    e[p+seq_len(k),p+seq_len(k)]<-diag(ve[1,]+diag(mass)[p+seq_len(k)]*bound,k)
    list(h=h,e=e)
  }
  scale<-c(diag(gram)*mean(risk)/max(m$mass,1),risk);previous_error<-Inf;stagnant<-0L
  refine<-.vert_refinement("The survival fit",8L)
  repeat {
    refine()
    # One information pass at the start is the BFGS metric; it costs about two
    # score passes and removes most of the curvature search.
    if(is.null(last_inverse)&&three) {
      # Three owners: an information pass costs about three score passes, so
      # the metric is the Gram at the null hazards (block diagonal); BFGS
      # corrects it, as for the logistic, and the final information certifies.
      q<-if(cloglog){u<- -log1p(-hazard);u^2/expm1(u)} else hazard*(1-hazard)
      metric<-matrix(0,dimension,dimension)
      if(p)metric[seq_len(p),seq_len(p)]<-gram*sum(risk*q)/max(m$mass,1)
      metric[cbind(p+seq_len(k),p+seq_len(k))]<-risk*q
      initial<-.vert_inverse(metric)
    } else if(is.null(last_inverse)) {
      message("Computing survival information at the starting coefficients.")
      initial<-.vert_inverse(assemble(run(start,"information"))$h);information_passes<-information_passes+1L
    } else initial<-last_inverse
    final_metric<-initial
    opt<-.vert_bfgs(evaluate,start,scale,maxit=maxit,initial_inverse=initial,initial_evaluation=initial_evaluation,slope_only=TRUE,contraction_limit=Inf,
      stop_test=function(b,z,h){final_metric<<-h;isTRUE(z$accurate)&&(2*max(rowSums(abs(h)))*sqrt(sum(z$gradient^2))<=coefficient_goal||
        sqrt(sum(z$gradient^2))<=2*sqrt(sum(z$error[-1]^2)))})
    initial_evaluation<-NULL
    if(!opt$converged)stop("The protected survival score did not converge",call.=FALSE)
    iterations<-iterations+opt$iterations;b<-opt$coefficients
    message("Computing survival information at the final coefficients.")
    information_target<-.vert_information_budget(final_metric,1e-8)/(8*dimension)
    if(!is.finite(information_target)||information_target<=0)information_target<-NULL
    # Cloglog: Fisher's information for the standard errors and the observed
    # information, the score's Jacobian, for the coefficient radius.
    info<-run(b,if(cloglog)"observed" else "information");information_passes<-information_passes+1L
    assembled<-assemble(info);h<-assembled$h;e<-assembled$e
    covariance<-.vert_inverse(h)
    # A period predictor moves by at most sqrt(||x||^2+1) times the coefficient
    # change; the logistic information changes by at most exp(|dt|), the
    # cloglog Fisher information by at most |dt| per person-period (slope 0.63).
    if(cloglog) {
      observed<-assemble(info,TRUE);observed_inverse<-.vert_inverse(observed$h)
      # Rows without an event use exp(t) at the owners' predictors, which are
      # off by at most predictor_error in t: a relative error of the exact sums.
      relative<-expm1(predictor_error)+8*.Machine$double.eps
      certificate<-.vert_cloglog_certificate(h,covariance,opt$evaluation$gradient,opt$evaluation$error[-1],e,
        sqrt(row_bound^2+1)*max(rowSums(mass_matrix())),observed$h,observed_inverse,observed$e,
        sqrt(row_bound^2+1),event_mass(),relative,k)
    } else certificate<-
      .vert_survival_sharpen(.vert_ordinal_certificate(h,covariance,opt$evaluation$gradient,opt$evaluation$error[-1],e,
        sqrt(row_bound^2+1),Inf),h,covariance,e,sqrt(row_bound^2+1))
    # Bounds for the reported (contrast) coefficients: |t'd| <= ||t||_1 ||d||_2 and
    # |t'(C-C*)t| <= ||t||_1^2 ||C-C*||_inf.
    reported<-.vert_survival_reported(b,covariance,certificate,p,k,parsed$intercept,m)
    certificate$valid<-certificate$valid&&reported$coef<=1e-8&&reported$se<=1e-8
    if(certificate$valid) {
      z<-run(b,"objective");alpha<-b[p+seq_len(k)]
      objective<-if(cloglog)unname(sum(z$value)) else unname(sum(z$value)-sum(alpha*events)-sum(b[seq_len(p)]*linear[-1])-yoffset)
      objective_error<-if(cloglog)sum(z$error)+(sum(events)+sum(events_error))*max(z$function_error)+certificate$score*certificate$coef else
        sum(z$error)+mass_bound*max(z$function_error)+sum(abs(alpha)*events_error)+
        sum(abs(b[seq_len(p)])*linear_error[-1])+offset_error+certificate$score*certificate$coef
      if(objective_error<=1e-8*max(1,abs(objective)))break
    }
    if(cloglog&&!certificate$valid&&
       sqrt(sum(opt$evaluation$gradient^2))>4*sqrt(sum(opt$evaluation$error[-1]^2))) {
      # Use the final observed metric if the optimizer residual still prevents
      # certification. This does not require more link or quantization precision.
      coefficient_goal<-coefficient_goal/4
      start<-b;last_inverse<-observed_inverse;initial_evaluation<-opt$evaluation
      message("Continuing the survival score with the observed information.")
      next
    }
    ratio<-max(certificate$coef,certificate$se)/1e-8
    stagnant<-if(is.finite(previous_error)&&ratio>=.9*previous_error)stagnant+1L else 0L;previous_error<-ratio
    if(stagnant>=2L)stop("The survival numerical certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    fraction<-fraction+4L;tolerance<-tolerance/16;coefficient_goal<-coefficient_goal/8;start<-b
    last_inverse<-if(cloglog)observed_inverse else covariance
    message("Refining survival precision to meet the inference error budget.")
    old<-base;base<-prepare(fraction);close(old)
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns)||!identical(as.integer(base$plan$periods),k))
      stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    traffic<-Map(`+`,traffic,attr(base$moments,"traffic"));profiles[[length(profiles)+1L]]<-attr(base$moments,"profiles")
    constants()
  }
  names<-c(if(parsed$intercept)c("(Intercept)",if(k>1L)paste0("period",2:k)) else paste0("period",seq_len(k)),predictors)
  coefficients<-setNames(reported$coefficients,names)
  vcov<-reported$covariance;dimnames(vcov)<-list(names,names)
  null<-.vert_survival_null(run,events,risk,yoffset,p,k,parsed$intercept,
    c(attr(base$recipe$terms,"offset"),base$recipe$offset),maxit,link,three)
  fit<-list(coefficients=coefficients,covariance=vcov,se=sqrt(diag(vcov)),deviance=2*objective,
    null.deviance=null,aic=2*objective+2*dimension,dispersion=1,rank=dimension,
    df.residual=person_periods-dimension,df.null=person_periods-as.integer(parsed$intercept),nobs=person_periods,
    family=stats::binomial(link),formula=formula,terms=base$recipe$terms,breaks=breaks,periods=k,
    events=setNames(events,paste0("period",seq_len(k))),at.risk=setNames(risk,paste0("period",seq_len(k))),
    persons=m$n,converged=TRUE,iter=iterations,score.evaluations=evaluations,information.passes=information_passes,
    traffic=traffic,profiles=profiles,score.error=reported$coef,se.error=reported$se,deviance.error=2*objective_error,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local floating point is not fully certified",
    stage=attr(m,"stage"))
  class(fit)<-c("dsvert_survglm","dsvert_glm","glm","lm");fit
}

# Cloglog is not canonical: the score's Jacobian is the observed information,
# with weight u on at-risk rows without the event and
# g(u)=u((u-1)e^u+1)/expm1(u)^2 >= 0 on event rows, not Fisher's u^2/expm1(u).
# The coefficient radius uses the observed information O: on a ball of radius
# r, |dt| <= L r per person-period (L = sqrt(R^2+1)); the exact rows move by a
# factor within exp(-L r) and g by at most 0.43 L r (its certified slope), so
# O stays above lower - (1-exp(-L r))||N|| - 0.43 L r ||S|| with N <= O the rows
# without the event and S the event rows' mass. Where that is at least half of
# lower, the score bounds the distance to the minimizer. Standard errors keep
# Fisher's information F: u^2/expm1(u) moves by at most |dt| (slope 0.63),
# so F drifts by at most drift*r. 'relative' bounds the exact rows' relative
# error from the owners' predictors; 'periods' is the number of period effects.
.vert_cloglog_certificate <- function(h,inverse,gradient,gradient_error,information_error,drift,
                                      observed,observed_inverse,observed_error,L,event_mass,relative=0,periods=0L,goal=1e-8) {
  n<-nrow(h);eps<-.Machine$double.eps
  bounds<-function(a,ai) {
    residual<-max(rowSums(abs(diag(1,n)-a%*%ai)))+n*eps/(1-n*eps)*max(rowSums(abs(a)%*%abs(ai)))
    list(residual=residual,norm=if(residual<1)max(rowSums(abs(ai)))/(1-residual) else Inf)
  }
  fisher<-bounds(h,inverse);o<-bounds(observed,observed_inverse)
  if(!is.finite(relative)||relative<0||relative>=1)return(list(valid=FALSE,coef=Inf,se=Inf,score=Inf,covariance=Inf))
  # ||O||_2 and ||N||_2 (N <= O) at the exact point, then O's error there.
  top<-(max(rowSums(abs(observed)))+max(rowSums(observed_error)))/(1-relative)
  oerror<-max(rowSums(observed_error))+relative*top
  # The exact rows' relative error also moves the score: sum w|x_a|u <=
  # sqrt(N_aa * sum_j N_jj) by Cauchy-Schwarz, and N_jj for a period effect.
  diagonal<-(abs(diag(observed))+diag(observed_error))/(1-relative)
  slopes<-seq_len(n-periods);effects<-n-periods+seq_len(periods)
  shift<-relative*c(sqrt(diagonal[slopes]*sum(diagonal[effects])),diagonal[effects])
  score<-sqrt(sum((abs(gradient)+gradient_error+shift)^2))
  lower<-1/o$norm-oerror;radius<-if(lower>0)2*score/lower else Inf
  t<-L*radius
  curvature<-if(is.finite(t))-expm1(-t)*top+.43*t*max(rowSums(event_mass)) else Inf
  error<-max(rowSums(information_error));change<-drift*radius+error
  ce<-if(is.finite(change)&&fisher$norm*change<1)fisher$norm^2*change/(1-fisher$norm*change)+fisher$norm*fisher$residual else Inf
  se<-if(is.finite(ce))max(ce/(sqrt(diag(inverse))+sqrt(pmax(0,diag(inverse)-ce)))) else Inf
  valid<-is.finite(o$norm)&&lower>0&&radius<=goal&&curvature<=lower/2&&se<=goal
  list(valid=isTRUE(valid),coef=radius,se=se,score=score,covariance=ce,lower=lower,curvature=curvature)
}

# glm's null deviance: the intercept (or nothing) plus any offset. Without an
# offset it has a closed form; with one, a one-dimensional protected score fit.
.vert_survival_null <- function(run,events,risk,yoffset,p,k,intercept,offsets,maxit,link="logit",three=FALSE) {
  total<-sum(risk);deaths<-sum(events);cloglog<-identical(link,"cloglog")
  if(!length(offsets)) {
    # One constant hazard, the same for either link. Without an intercept the
    # predictor is zero: cloglog's hazard is then 1-exp(-1) in every period.
    if(!intercept)return(if(cloglog)2*(total-deaths*log(expm1(1))) else 2*total*log(2))
    mean<-deaths/total;return(unname(-2*(deaths*log(mean)+(total-deaths)*log1p(-mean))))
  }
  objective<-function(a){z<-run(c(rep(0,p),rep(a,k)),"objective");unname(2*(if(cloglog)sum(z$value) else sum(z$value)-a*deaths-yoffset))}
  if(!intercept)return(objective(0))
  evaluate<-function(a) {
    z<-run(c(rep(0,p),rep(a,k)),"gradient");size<-p+1L
    if(cloglog) {
      if(three)return(list(value=NA_real_,gradient=sum(z$value[p+seq_len(k)]),
        error=c(0,sum(z$error[p+seq_len(k)])+total*max(z$function_error))))
      v<-matrix(z$value[seq_len(size*k)],size,k)-matrix(z$value[size*k+seq_len(size*k)],size,k)
      e<-matrix(z$error[seq_len(size*k)],size,k)+matrix(z$error[size*k+seq_len(size*k)],size,k)
      return(list(value=NA_real_,gradient=sum(v[1,]),error=c(0,sum(e[1,])+total*max(z$function_error))))
    }
    first<-if(three)z$value[seq_len(k)] else matrix(z$value,size,k)[1,]
    first_error<-if(three)z$error[seq_len(k)] else matrix(z$error,size,k)[1,]
    list(value=NA_real_,gradient=sum(first)-deaths,error=c(0,sum(first_error)+total*max(z$function_error)))
  }
  q<-deaths/total
  fit<-.vert_bfgs(evaluate,if(cloglog)log(-log1p(-q)) else stats::qlogis(q),total,maxit=maxit,curvature=q*(1-q),slope_only=TRUE,
    stop_test=function(b,z,h)abs(z$gradient)<=max(1e-10*deaths,2*z$error[2]))
  if(!fit$converged)stop("The protected survival null model did not converge",call.=FALSE)
  objective(fit$coefficients)
}

# Logit survival: every person-period's mu(1-mu) changes by a factor within
# exp(+-|dt|), |dt| <= sqrt(R^2+1) times the coefficient radius, so the exact
# covariance lies between exp(-t) and exp(t) times the same-point covariance in
# Loewner order. Keep the same-point inversion error separately (as the GLM
# certificate does); the reported standard errors then use both.
.vert_survival_sharpen <- function(certificate,h,inverse,information_error,L) {
  n<-nrow(h);eps<-.Machine$double.eps
  residual<-max(rowSums(abs(diag(1,n)-h%*%inverse)))+n*eps/(1-n*eps)*max(rowSums(abs(h)%*%abs(inverse)))
  norm<-if(residual<1)max(rowSums(abs(inverse)))/(1-residual) else Inf
  error<-max(rowSums(information_error))
  certificate$same<-if(is.finite(norm)&&norm*error<1)norm^2*error/(1-norm*error)+norm*residual else Inf
  certificate$exponent<-L*certificate$coef
  # The coefficient ball conditions stay; the reported standard errors (crude
  # or sharp, whichever is smaller) are then checked against 1e-8.
  certificate$valid<-isTRUE(certificate$coef<=1e-8&&certificate$exponent<=log(2))
  certificate
}

# glm(event ~ factor(period) + terms) on survSplit rows: the intercept is the
# first period and later periods are contrasts with it; slopes follow.
.vert_survival_reported <- function(b,covariance,certificate,p,k,intercept,m=NULL) {
  dimension<-p+k;transform<-matrix(0,dimension,dimension)
  for(j in seq_len(k))transform[j,p+j]<-1
  if(intercept&&k>1L)transform[2:k,p+1L]<- -1
  for(i in seq_len(p))transform[k+i,i]<-1
  if(!is.null(m)&&!is.null(attr(m,"coordinates"))) {
    coordinate<-attr(m,"coordinates");predictors<-names(m$center)[-1L]
    C<-diag(1,dimension)
    diag(C)[seq_len(p)]<-1/coordinate$scale[predictors]
    for(j in p+seq_len(k))C[j,seq_len(p)]<- -coordinate$center[predictors]/coordinate$scale[predictors]
    transform<-transform%*%C
  }
  .vert_coordinate_report(transform,b,covariance,certificate$coef,certificate$covariance,
    certificate$same,certificate$exponent)
}

#' Discrete-time survival regression
#'
#' Fits the logistic model of \code{glm(event ~ factor(period) + terms, binomial)}
#' on the person-period rows that \code{survival::survSplit(..., cut = breaks)}
#' would create, without forming those rows: each person contributes one term
#' per period at risk. The time and event must be held by one owner.
#'
#' @param formula \code{Surv(time, event) ~ terms}; without an intercept every
#'   period has its own coefficient.
#' @param data Aligned table name.
#' @param breaks Positive increasing cut points; period j is (breaks[j-1], breaks[j]].
#' @param weights,offset Optional server expressions for person weights and offset.
#' @param subset,na.action Row selection and missing-value action.
#' @param control Optimizer controls, including maxit.
#' @param datasources DataSHIELD connections (two or three owners).
#' @param link \code{"logit"} (default) or \code{"cloglog"}, the complementary
#'   log-log link of \code{binomial(link = "cloglog")}.
#' @export
ds.vert.survglm <- function(formula,data=NULL,breaks,weights=NULL,subset=NULL,na.action=NULL,
                            offset=NULL,control=list(),datasources=NULL,link=c("logit","cloglog")) {
  out<-.vert_survival(formula,data,breaks,weights,subset,offset,control,datasources,.vert_na_action(na.action),match.arg(link))
  out$call<-match.call();out
}

print.dsvert_survglm <- function(x,...) {
  cat("Discrete-time logistic survival model:",x$periods,"periods,",x$persons,"people,",x$nobs,"person-periods\n\n")
  print(stats::coef(summary(x)),...)
  cat("\nResidual deviance:",format(x$deviance),"on",x$df.residual,"degrees of freedom; AIC:",format(x$aic),"\n")
  invisible(x)
}
