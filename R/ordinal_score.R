.vert_ordinal <- function(formula,data,weights,subset,offset,control,datasources,na.action) {
  conns<-.dsvert_datasources(datasources)
  formula<-stats::as.formula(formula)
  if(attr(stats::terms(formula),"intercept")!=1L)stop("A proportional-odds model requires cutpoint intercepts",call.=FALSE)
  base<-.vert_protected_moments(formula,data,conns,subset,fraction=56L,family="ordinal",
    weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  m<-base$moments;levels<-unlist(base$plan$levels,use.names=FALSE);k<-length(levels)-1L
  predictors<-vapply(base$columns[-1],`[[`,character(1),"name");p<-length(predictors);size<-p+1L;dimension<-p+k
  labels<-c(predictors,paste(levels[-length(levels)],levels[-1],sep="|"))
  gram<-m$scatter[predictors,predictors,drop=FALSE]+m$mass*outer(m$center[predictors],m$center[predictors])
  gram_bound<-diag(gram)
  if(!is.null(attr(m,"raw.error")))gram_bound<-gram_bound+diag(attr(m,"raw.error")$second[predictors,predictors,drop=FALSE])
  three<-length(conns)==3L
  traffic<-attr(m,"traffic");profiles<-list(attr(m,"profiles"));fraction<-56L;tolerance<-if(three)1e-11 else 1e-14
  score_budget<-if(three)1e-6 else tolerance
  evaluations<-iterations<-information_passes<-0L;row_bound<-0;coefficient_goal<-if(three)2.5e-9 else 1e-11;last_inverse<-NULL
  information_target<-NULL
  maxit<-if(is.null(control$maxit))100L else control$maxit
  run<-function(b,kind,budget=tolerance) {
    coefficients<-c(0,b[seq_len(p)]);cuts<-b[p+seq_len(k)];approximation<-NULL
    pass_kind<-if(three&&kind=="gradient")"gradient-sum" else kind
    if(kind!="constants") {
      args<-list(coefficients=as.list(coefficients),cutpoints=as.list(cuts))
      bands<-.vert_model_call(conns,data,base$model,"bands",args)
      row_bound<<-sqrt(sum(vapply(bands,function(x)x$design_radius^2,numeric(1))))
      radius<-lapply(seq_len(k),function(j)lapply(bands,function(x)x$radius[[j]]))
      budget<-if(kind=="gradient")max(tolerance,score_budget) else tolerance
      args<-c(args,list(kind=pass_kind,radius=radius,tolerance=budget))
      series<-.vert_model_call(conns[1],data,base$model,"series",args)[[1]]$series
      approximation<-list(cutpoints=as.list(cuts),radius=radius,tolerance=budget,series=series)
    }
    pass_fraction<-fraction
    if(three&&kind=="gradient"&&budget>tolerance) {
      pass_fraction<-min(fraction,32L)
      approximation$quantization_target<-budget*m$mass/4
    }
    if(three&&kind=="information"&&information_passes==0L&&!is.null(information_target)) {
      pass_fraction<-min(fraction,32L);approximation$quantization_target<-information_target
    }
    z<-.vert_score_pass(base,coefficients,pass_kind,data,conns,pass_fraction,approximation)
    if(kind!="constants"&&!three)for(j in seq_len(k)) {
      error<-sum(vapply(bands,function(x)x$predictor_error[[j]],numeric(1)))
      for(fun in c("mean","information","softplus")) {
        label<-paste0(fun,j)
        if(!three&&label%in%names(z$function_error))z$function_error[label]<-z$function_error[label]+if(fun=="softplus")error else error/4
      }
    }
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    z$accurate<-kind=="constants"||budget<=tolerance;z
  }
  constants<-function() {
    z<-run(rep(0,dimension),"constants");counts<<-z$value[seq_len(k+1L)];count_error<<-z$error[seq_len(k+1L)]
    linear<<-z$value[k+1L+seq_len(size)];linear_error<<-z$error[k+1L+seq_len(size)]
    yoffset<<-sum(tail(z$value,length(conns)));offset_error<<-sum(tail(z$error,length(conns)))
    mass<<-sum(counts);mass_bound<<-mass+sum(count_error)
  }
  counts<-count_error<-linear<-linear_error<-mass<-mass_bound<-yoffset<-offset_error<-NULL;constants()
  start<-setNames(c(rep(0,p),stats::qlogis(cumsum(counts)[seq_len(k)]/mass)),labels)
  gap_terms<-function(cuts) {
    gradient<-error<-numeric(k);h<-he<-matrix(0,k,k);value<-value_error<-0
    for(j in seq.int(2L,k)) {
      gap<-cuts[j]-cuts[j-1];r<-exp(-gap);denominator<- -expm1(-gap)
      first<-r/denominator;second<-r/denominator^2;index<-c(j-1L,j)
      gradient[index]<-gradient[index]+counts[j]*first*c(1,-1)
      error[index]<-error[index]+count_error[j]*first
      block<-matrix(c(1,-1,-1,1),2)
      h[index,index]<-h[index,index]+counts[j]*second*block
      he[index,index]<-he[index,index]+count_error[j]*second*abs(block)
      value<-value-counts[j]*log(denominator);value_error<-value_error+count_error[j]*abs(log(denominator))
    }
    list(value=value,error=value_error,gradient=gradient,gradient_error=error,hessian=h,hessian_error=he)
  }
  evaluate<-function(b) {
    if(any(diff(b[p+seq_len(k)])<=0))return(list(value=Inf,gradient=rep(Inf,dimension),error=rep(0,dimension+1L)))
    evaluations<<-evaluations+1L;message("Ordinal score evaluation ",evaluations,".")
    if(three&&evaluations==1L&&k==2L&&all(b[seq_len(p)]==0)&&
       !is.null(base$plan$offsets)&&!length(base$plan$offsets)&&is.null(base$plan$weight)) {
      # For three categories, the already admitted YX and upper-category X
      # totals determine both active-category X totals at the null model.
      # This initializes the optimizer only; an infinite error and accurate=FALSE
      # force a protected score before any stopping certificate can be accepted.
      response<-base$columns[[1]]$name
      first<-m$mass*m$center[predictors]
      xy<-m$scatter[predictors,response]+first*m$center[response]
      gradient<-.vert_ordinal_null_gradient(first,xy,counts,linear,b[p+seq_len(k)])
      return(list(value=NA_real_,gradient=gradient,error=rep(Inf,dimension+1L),accurate=FALSE))
    }
    z<-run(b,"gradient");gap<-gap_terms(b[p+seq_len(k)])
    if(three) {
      slope<-z$value[seq_len(p)];cut<-z$value[p+seq_len(k)]
      slope_error<-z$error[seq_len(p)];cut_error<-z$error[p+seq_len(k)]
    } else {
      v<-matrix(z$value,size,k);e<-matrix(z$error,size,k)
      slope<-rowSums(v[-1,,drop=FALSE]);cut<-v[1,]
      slope_error<-rowSums(e[-1,,drop=FALSE]);cut_error<-e[1,]
    }
    gradient<-c(linear[-1]-slope,cut-counts[seq_len(k)]+gap$gradient)
    bound<-max(z$function_error)
    error<-c(linear_error[-1]+slope_error+2*sqrt(mass_bound*gram_bound)*bound,
      cut_error+count_error[seq_len(k)]+mass_bound*bound+gap$gradient_error)
    if(three&&!z$accurate&&sqrt(sum(gradient^2))<=max(1e-5,4*sqrt(sum(error^2)))) {
      score_budget<<-tolerance;return(evaluate(b))
    }
    list(value=NA_real_,gradient=gradient,error=c(0,error),accurate=z$accurate)
  }
  pairs<-unlist(lapply(seq_len(p),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE);np<-length(pairs)
  scale<-c(diag(gram),rep(mass,k));previous_error<-Inf;stagnant<-0L
  refine<-.vert_refinement("The ordinal fit",8L)
  repeat {
    refine()
    cuts<-start[p+seq_len(k)];q<-plogis(cuts)
    initial<-matrix(0,dimension,dimension)
    if(p)initial[seq_len(p),seq_len(p)]<-2*.vert_inverse(gram)
    initial[p+seq_len(k),p+seq_len(k)]<-.vert_inverse(diag((counts[seq_len(k)]+counts[1L+seq_len(k)])*q*(1-q),k)+gap_terms(cuts)$hessian)
    if(three) {
      curvature<-(counts[seq_len(k)]+counts[1L+seq_len(k)])*q*(1-q)
      expected<-matrix(0,dimension,dimension)
      if(p) {
        expected[seq_len(p),seq_len(p)]<-gram*sum(curvature)/mass
        expected[seq_len(p),p+seq_len(k)]<- -outer(m$mass*m$center[predictors],curvature/mass)
        expected[p+seq_len(k),seq_len(p)]<-t(expected[seq_len(p),p+seq_len(k),drop=FALSE])
      }
      expected[p+seq_len(k),p+seq_len(k)]<-diag(curvature,k)+gap_terms(cuts)$hessian
      initial<-.vert_inverse(expected)
    }
    if(!is.null(last_inverse))initial<-last_inverse
    final_metric<-initial
    opt<-.vert_bfgs(evaluate,start,scale,maxit=maxit,initial_inverse=initial,slope_only=TRUE,contraction_limit=Inf,
      stop_test=function(b,z,h){final_metric<<-h;isTRUE(z$accurate)&&(2*max(rowSums(abs(h)))*sqrt(sum(z$gradient^2))<=coefficient_goal||
        sqrt(sum(z$gradient^2))<=2*sqrt(sum(z$error[-1]^2)))})
    if(!opt$converged)stop("The protected ordinal score did not converge",call.=FALSE)
    iterations<-iterations+opt$iterations;b<-opt$coefficients;cuts<-b[p+seq_len(k)];gap<-gap_terms(cuts)
    message("Computing ordinal information at the final coefficients.")
    information_target<-.vert_information_budget(final_metric,1e-8)/(8*dimension)
    if(!is.finite(information_target)||information_target<=0)information_target<-NULL
    info<-run(b,"information");information_passes<-information_passes+1L
    h<-e<-matrix(0,dimension,dimension,dimnames=list(labels,labels));bound<-max(info$function_error)
    for(j in seq_along(pairs)) {
      ij<-pairs[[j]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[j]
      e[ij[1],ij[2]]<-e[ij[2],ij[1]]<-info$error[j]+2*sqrt(prod(gram_bound[ij]))*bound
    }
    v<-matrix(info$value[np+seq_len(size*k)],size,k);ve<-matrix(info$error[np+seq_len(size*k)],size,k)
    if(p) {
      h[seq_len(p),p+seq_len(k)]<- -v[-1,,drop=FALSE];h[p+seq_len(k),seq_len(p)]<- -t(v[-1,,drop=FALSE])
      cross_error<-ve[-1,,drop=FALSE]+sqrt(mass_bound*gram_bound)*bound
      e[seq_len(p),p+seq_len(k)]<-cross_error;e[p+seq_len(k),seq_len(p)]<-t(cross_error)
    }
    h[p+seq_len(k),p+seq_len(k)]<-diag(v[1,],k)+gap$hessian
    e[p+seq_len(k),p+seq_len(k)]<-diag(ve[1,]+mass_bound*bound,k)+gap$hessian_error
    covariance<-.vert_inverse(h)
    gap_min<-min(diff(cuts));L<-max(sqrt(row_bound^2+1),sqrt(2)*(1+exp(-gap_min/2))/(-expm1(-gap_min/2)))
    certificate<-.vert_ordinal_certificate(h,covariance,opt$evaluation$gradient,opt$evaluation$error[-1],e,L,gap_min)
    reported<-.vert_coordinate_report(.vert_coordinate_matrix(m,labels,ordinal=TRUE),b,covariance,
      certificate$coef,certificate$covariance,same=certificate$same,exponent=L*certificate$coef)
    certificate$valid<-certificate$valid&&reported$coef<=1e-8&&reported$se<=1e-8
    if(certificate$valid) {
      z<-run(b,"objective")
      objective<-unname(sum(z$value)-sum(cuts*counts[seq_len(k)])+sum(b[seq_len(p)]*linear[-1])+yoffset+gap$value)
      objective_error<-sum(z$error)+2*mass_bound*max(z$function_error)+sum(abs(cuts)*count_error[seq_len(k)])+
        sum(abs(b[seq_len(p)])*linear_error[-1])+offset_error+gap$error+certificate$score*certificate$coef
      if(objective_error<=1e-8*max(1,abs(objective)))break
    }
    ratio<-max(certificate$coef,certificate$se)/1e-8
    stagnant<-if(is.finite(previous_error)&&ratio>=.9*previous_error)stagnant+1L else 0L;previous_error<-ratio
    if(stagnant>=2L)stop("The ordinal numerical certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    fraction<-fraction+4L;tolerance<-tolerance/16;score_budget<-tolerance;coefficient_goal<-coefficient_goal/8;start<-b;last_inverse<-covariance
    message("Refining ordinal precision to meet the inference error budget.");constants()
  }
  b<-reported$coefficients;cuts<-b[p+seq_len(k)];covariance<-reported$covariance
  fit<-list(coefficients=setNames(b[seq_len(p)],predictors),zeta=setNames(cuts,labels[p+seq_len(k)]),
    covariance=covariance,Hessian=h,se=sqrt(diag(covariance)),deviance=2*objective,aic=2*objective+2*dimension,
    edf=dimension,df.residual=mass-dimension,n=m$n,nobs=mass,lev=levels,method="logistic",
    formula=formula,terms=base$recipe$terms,convergence=0L,converged=TRUE,niter=iterations,
    score.evaluations=evaluations,information.passes=information_passes,traffic=traffic,profiles=profiles,
    score.error=reported$coef,se.error=reported$se,deviance.error=2*objective_error,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local floating point is not fully certified")
  class(fit)<-c("dsvert_polr","polr");fit
}

.vert_ordinal_null_gradient <- function(first,xy,counts,linear,cuts) {
  q<-plogis(cuts);gap<-diff(cuts);r<-exp(-gap)
  cut<-q*(counts[1:2]+counts[2:3])-counts[1:2]+counts[2]*r/(-expm1(-gap))*c(1,-1)
  c((1-sum(q))*linear[-1]-q[2]*xy+2*q[2]*first,cut)
}

.vert_ordinal_certificate <- function(h,inverse,gradient,gradient_error,information_error,L,gap) {
  n<-nrow(h);eps<-.Machine$double.eps
  residual<-max(rowSums(abs(diag(1,n)-h%*%inverse)))+n*eps/(1-n*eps)*max(rowSums(abs(h)%*%abs(inverse)))
  norm<-if(residual<1)max(rowSums(abs(inverse)))/(1-residual) else Inf
  error<-max(rowSums(information_error));lower<-1/norm-error
  score<-sqrt(sum((abs(gradient)+gradient_error)^2));radius<-if(lower>0)2*score/lower else Inf
  change<-expm1(L*radius)*(max(rowSums(abs(h)))+error)+error
  ce<-if(is.finite(change)&&norm*change<1)norm^2*change/(1-norm*change)+norm*residual else Inf
  se<-if(is.finite(ce))max(ce/(sqrt(diag(inverse))+sqrt(pmax(0,diag(inverse)-ce)))) else Inf
  # Every row/cutpoint and gap contribution is a nonnegative weight times
  # a fixed rank-one matrix. Their relative variation is bounded by exp(L*r),
  # so the same Loewner-order SE bound as the GLM applies to this root ball.
  same<-if(norm*error<1)norm^2*error/(1-norm*error)+norm*residual else Inf
  se<-min(se,.vert_se_ball(diag(inverse),same,L*radius))
  if(is.finite(same)&&is.finite(radius))ce<-min(ce,expm1(L*radius)*norm+exp(L*radius)*same)
  list(valid=isTRUE(radius<=1e-8&&radius*L<=log(2)&&radius<=gap/(2*sqrt(2))&&se<=1e-8),coef=radius,se=se,score=score,covariance=ce,same=same)
}

vcov.dsvert_polr <- function(object,...)object$covariance
logLik.dsvert_polr <- function(object,...)structure(-object$deviance/2,df=object$edf,nobs=object$nobs,class="logLik")

#' Proportional-odds ordinal regression
#' @export
ds.vert.polr <- function(formula,data=NULL,weights=NULL,subset=NULL,na.action=NULL,
                         offset=NULL,method="logistic",Hess=TRUE,control=list(),datasources=NULL,...) {
  if(!identical(method,"logistic"))stop("This proportional-odds producer uses the logistic link",call.=FALSE)
  if(length(list(...)))stop("Unknown ordinal model argument",call.=FALSE)
  out<-.vert_ordinal(formula,data,weights,subset,offset,control,datasources,.vert_na_action(na.action))
  out$call<-match.call();out
}
