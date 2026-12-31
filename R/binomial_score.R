# A starting proposal from already released moments. The common-covariance
# discriminant start and a Gaussian working metric cost no protected pass.
# Neither distributional assumption enters the likelihood or its certificate:
# the actual protected score must improve before this proposal is used.
.vert_binomial_proposal <- function(m,response,predictors) {
  tryCatch({
    n<-m$mass;mu<-unname(m$center[response]);curvature<-mu*(1-mu)
    center<-unname(m$center[predictors]);covariance<-m$scatter[predictors,predictors,drop=FALSE]/n
    cross<-unname(m$scatter[predictors,response])/n
    linear<-drop(solve(covariance,cross))/curvature
    explained<-sum(cross*linear)
    # A nearly singular within-class covariance is a poor starting proposal.
    if(!is.finite(explained)||explained<0||explained>=.5)return(NULL)
    slopes<-linear/(1-explained)
    start<-c(qlogis(mu)-sum((center+.5*(1-2*mu)*cross/curvature)*slopes),slopes)
    H<-.vert_gaussian_information(m,predictors,start,function(eta)stats::plogis(eta)*stats::plogis(-eta))
    if(is.null(H))return(NULL)
    inverse<-chol2inv(chol(H))
    if(any(!is.finite(c(start,inverse))))return(NULL)
    list(start=start,inverse=inverse)
  },error=function(e)NULL)
}

# Gaussian quadrature proposes a working metric from released moments only.
# It is not an information estimate or an error certificate for the fitted
# model. Callers still evaluate protected scores and certify final inference.
.vert_gaussian_information <- function(m,predictors,start,weight) {
  tryCatch({
    n<-m$mass;center<-unname(m$center[predictors])
    covariance<-m$scatter[predictors,predictors,drop=FALSE]/n
    C<-rbind(0,cbind(0,covariance));a<-c(1,center)
    variance<-sum(start*drop(C%*%start))
    if(!is.finite(variance)||variance<=.Machine$double.eps)return(NULL)
    k<-drop(C%*%start)/sqrt(variance)
    J<-matrix(0,20L,20L)
    J[cbind(1:19,2:20)]<-J[cbind(2:20,1:19)]<-sqrt(1:19)
    rule<-eigen(J,symmetric=TRUE);nodes<-rule$values;weights<-rule$vectors[1L,]^2
    eta<-sum(a*start)+sqrt(variance)*nodes;q<-weight(eta)
    if(length(q)!=length(nodes)||any(!is.finite(q)|q<=0))return(NULL)
    m0<-sum(weights*q);m1<-sum(weights*q*nodes);m2<-sum(weights*q*nodes^2)
    n*(m0*(C+tcrossprod(a))+m1*(tcrossprod(a,k)+tcrossprod(k,a))+(m2-m0)*tcrossprod(k))
  },error=function(e)NULL)
}

# Local-column IPW information repeats middle-owner products most often.
# Put the smallest block there and the largest at the input owner. This is
# only a work proposal; every owner verifies the reordered series and graph.
.vert_ipw_information_order <- function(columns,sites) {
  if(length(sites)!=3L)return(NULL)
  owners<-vapply(columns[-1L],function(z)if(is.null(z$site))"" else z$site,character(1))
  if(!length(owners)||any(!owners%in%sites))return(NULL)
  counts<-tabulate(match(owners,sites),nbins=3L)
  if(max(counts)==min(counts))return(NULL)
  last<-which.max(counts);remaining<-setdiff(seq_len(3L),last)
  middle<-remaining[which.min(counts[remaining])]
  sites[c(setdiff(remaining,middle),middle,last)]
}

.vert_binomial <- function(formula,data,weights,subset,offset,control,datasources,na.action="na.omit",model_options=list()) {
  conns<-.dsvert_datasources(datasources)
  # fraction, tolerance and start tune a precise fit (a propensity score or its
  # warm restart); the remaining options describe the protected model.
  moment_options<-model_options[setdiff(names(model_options),c("fraction","tolerance","start"))]
  prepare<-function(fraction)do.call(.vert_protected_moments,c(list(formula=formula,data=data,datasources=conns,
    subset=subset,fraction=fraction,family="binomial",weights=weights,offset=offset,mode="score-gram",retain=TRUE,normalize=TRUE,na.action=na.action),moment_options))
  precise<-isTRUE(model_options$precise);ipw<-model_options$ipw
  # Three owners multiply four quantized factors over many slots. At 44 bits the
  # score quantization bound (1.4e-8 at n=200) dominates the coefficient radius
  # at the optimizer's stopping point and forces a refinement round; 48 bits
  # certify the first stop.
  fraction<-if(!is.null(model_options$fraction))as.integer(model_options$fraction) else if(precise)56L else if(length(conns)==3L)48L else 40L
  base<-prepare(fraction);weight_error<-.vert_ipw_error(base$moments,ipw)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  terms<-base$recipe$terms;intercept<-attr(terms,"intercept")==1L
  columns<-vapply(base$columns,`[[`,character(1),"name");response<-columns[1];predictors<-columns[-1]
  design<-c(if(intercept)"(Intercept)",predictors);m<-base$moments
  xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
  if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
  scale<-setNames(vapply(design,function(name)if(name=="(Intercept)")m$mass else
    m$scatter[name,name]+m$mass*m$center[name]^2,numeric(1)),design)
  traffic<-attr(m,"traffic");evaluations<-0L;row_bound<-NULL
  # Three owners: certified series on wider rectangles cost much more; the
  # coefficient certificate tightens this starting tolerance when it must.
  tolerance<-if(!is.null(model_options$tolerance))model_options$tolerance else if(precise)1e-14 else if(length(conns)==3L)1e-11 else 1e-12
  coarse_objective<-length(conns)==3L&&tolerance<1e-9
  # A starting proposal only: standard errors usually scale as n^(-1/2),
  # while the matrix error bound grows with dimension. The certificate below
  # independently decides whether this proposal is sufficient.
  information_tolerance<-min(1e-8,1e-9*sqrt(m$n/1000)*20/length(design))
  gram_bound<-.vert_design_gram_bound(m,base$columns,intercept)
  if(!is.null(gram_bound))information_tolerance<-min(1e-7,1e-8*sqrt(m$n/1000))
  if(precise&&length(conns)!=3L)information_tolerance<-tolerance
  score_budget<-if(length(conns)==3L&&precise)1e-5 else 1e-6
  profiles<-list(attr(base$moments,"profiles"));information_budget<-NULL
  series<-function(beta,kind) {
    bands<-.vert_model_call(conns,data,base$model,"bands",list(coefficients=as.list(beta)))
    norms<-vapply(bands,`[[`,numeric(1),"design_radius")
    if(any(!is.finite(norms)|norms<0))stop("Invalid local design norm bands",call.=FALSE)
    # Weighted (IPW) outcomes receive row-norm bands; ||x||^2 sums over owners.
    row_bound<<-if(!is.null(ipw))sqrt(sum(norms^2)) else if(any(norms>0))max(norms)*2^ceiling(log2(sum(norms>0))/2) else 0
    radius<-vapply(bands,`[[`,numeric(1),"radius")
    budget<-if(kind=="information")information_tolerance else
      if(kind=="objective"&&coarse_objective)1e-9 else max(tolerance,score_budget)
    site_order<-NULL
    if(length(conns)==3L&&!is.null(ipw)&&kind=="information") {
      site_order<-.vert_ipw_information_order(base$columns,names(radius))
      if(!is.null(site_order))radius<-radius[site_order]
    }
    if(length(conns)==3L&&(is.null(ipw)||kind!="information")) {
      # Keep the input owner fixed: moving it can enlarge the inner rank.
      # Swapping the first two owners leaves the inner rectangle unchanged.
      site_order<-names(radius)[if(radius[2L]<radius[1L])c(2L,1L,3L) else seq_len(3L)]
      radius<-radius[site_order]
    }
    args<-list(coefficients=as.list(beta),kind=kind,radius=as.list(radius),tolerance=budget,site_order=as.list(site_order))
    if(is.null(site_order))args$site_order<-NULL
    result<-.vert_model_call(conns[1],data,base$model,"series",args)[[1]]
    list(radius=as.list(radius),tolerance=budget,series=result$series,site_order=if(!is.null(site_order))as.list(site_order),
      predictor_error=if(precise)sum(vapply(bands,`[[`,numeric(1),"predictor_error")) else 0)
  }
  run<-function(beta,kind) {
    approximation<-series(beta,kind)
    pass_fraction<-fraction
    if(length(conns)==3L&&kind=="gradient"&&
       approximation$tolerance>tolerance&&min(scale)>0) {
      # Early link proposals need only a coarse score. Start their protected
      # accumulation lower, then let its actual factor/error bounds raise the
      # precision to a quarter of the smallest coordinate's link-error budget.
      pass_fraction<-min(fraction,32L)
      approximation$quantization_target<-approximation$tolerance*sqrt(m$mass*min(scale))/4
    }
    if(kind=="information"&&!is.null(information_budget)) {
      approximation$quantization_target<-information_budget/(4*length(design))
      # Its first accumulation can use the same adaptive budget. Any failed
      # certificate buys subsequent information at the full base precision.
      if(information_passes==1L)
        pass_fraction<-min(fraction,32L)
    }
    if(kind=="objective"&&coarse_objective) {
      pass_fraction<-min(fraction,32L)
      approximation$quantization_target<-m$mass*approximation$tolerance/4
    }
    z<-.vert_score_pass(base,beta,kind,data,conns,pass_fraction,approximation)
    if(precise&&length(conns)!=3L) {
      derivatives<-ifelse(names(z$function_error)=="softplus",1,.25)
      z$function_error<-z$function_error+derivatives*approximation$predictor_error
      z$function_rounding<-z$function_rounding+derivatives*approximation$predictor_error
    }
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    z$radius<-sum(unlist(approximation$radius));z
  }
  evaluate<-function(beta,objective=FALSE) {
    refine_score<-.vert_refinement("The logistic score",3L)
    unresolved<-FALSE
    repeat {
      refine_score()
      evaluations<<-evaluations+1L;message("Logistic score evaluation ",evaluations,".")
      # A precise propensity near its final score can buy the full enclosure
      # now, so the subsequent information may certify a Newton correction.
      if(length(conns)==3L&&precise&&is.null(ipw)&&score_budget<=128*tolerance)
        score_budget<<-tolerance
      used<-max(tolerance,score_budget)
      z<-run(beta,if(objective)"score" else "gradient")
      if(!objective) { z$value<-c(NA_real_,z$value);z$error<-c(0,z$error) }
      error<-z$error+c(if(objective)m$mass*z$function_error["softplus"] else 0,
        sqrt(m$mass*scale)*z$function_error["mean"])
      gradient<-z$value[-1]-xy
      size<-max(abs(gradient)/pmax(scale,1))
      score_budget<<-max(tolerance,min(score_budget,10^(floor(log10(max(size,.Machine$double.xmin)))-2)))
      # Tighten with the measured residual. Jumping straight from the first
      # coarse score to propensity precision repeats expensive fine rows while
      # the optimizer is still far from its root. An unresolved coarse score
      # cannot authorize termination. Three owners may propose a corrected
      # terminal point at full precision; a failed proposal refines this same
      # point before the ordinary search resumes.
      resolved<-sqrt(sum(gradient^2))>2*sqrt(sum(error[-1]^2))
      if((resolved&&(length(conns)==3L||max(abs(gradient)/sqrt(pmax(scale,1)))>1e-6))||used<=tolerance)break
      score_budget<<-tolerance
      if(length(conns)==3L&&!objective){unresolved<-TRUE;break}
    }
    list(value=z$value[1]-sum(beta*xy),gradient=gradient,error=unname(error),radius=z$radius,accurate=used<=tolerance,
      unresolved=unresolved,
      link=if(length(conns)==3L)list(error=unname(z$function_error["mean"]),quantization=unname(z$error[-1])) else NULL)
  }
  # The response is binary in this stage. Fractional/grouped responses require
  # their separate protected binomial normalization constant.
  offsets<-c(attr(terms,"offset"),base$recipe$offset)
  # Null-model optimization stops on the intercept alone. Keep its full link
  # accuracy even when the remaining coefficient gradients are large.
  if(length(offsets))score_budget<-tolerance
  yoffset<-yoffset_error<-0
  constants<-function() {
    z<-.vert_score_pass(base,rep(0,length(design)),"constants",data,conns,fraction)
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    yoffset<<-sum(z$value);yoffset_error<<-sum(z$error)
  }
  if(length(offsets))constants()
  start<-setNames(rep(0,length(design)),design)
  if(intercept)start[1]<-qlogis(m$center[response])
  if(!is.null(model_options$start)&&identical(names(model_options$start),design))start[]<-solve(.vert_coordinate_matrix(m,design),model_options$start)
  if(any(!is.finite(start)))stop("A constant binomial outcome has no finite intercept estimate",call.=FALSE)
  epsilon<-if(is.null(control$epsilon))1e-10 else control$epsilon
  maxit<-if(is.null(control$maxit))100L else control$maxit
  curvature<-m$center[response]*(1-m$center[response])
  if(curvature==0)curvature<-.25
  if(length(offsets)&&intercept) {
    null_eval<-function(a) {
      beta<-start;beta[]<-0;beta[1]<-a;z<-evaluate(beta,objective=TRUE)
      z$gradient<-z$gradient[1];z$error<-z$error[1:2];z
    }
    null_fit<-.vert_bfgs(null_eval,start[1],m$mass,epsilon,maxit,
      curvature=curvature)
    if(!null_fit$converged)stop("The protected null-model score did not converge",call.=FALSE)
    null<-2*(null_fit$evaluation$value-yoffset);start[1]<-null_fit$coefficients
  } else if(!length(offsets)) {
    mean<-if(intercept)m$center[response] else .5
    null<- -2*m$mass*(m$center[response]*log(mean)+(1-m$center[response])*log1p(-mean))
  } else {
    beta<-start;beta[]<-0;null<-2*(evaluate(beta,objective=TRUE)$value-yoffset)
  }
  pairs<-unlist(lapply(seq_along(design),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
  iterations_total<-trials_total<-information_passes<-0L
  certificate_goal<-if(is.null(control$certificate_goal))1e-8 else control$certificate_goal
  # This is only the proposal to buy information. The full certificate still
  # decides whether another score/precision round is necessary.
  divisor<-if(length(conns)==3L&&!precise&&is.null(attr(m,"raw.error")))4 else 16
  coefficient_goal<-min(2e-9,certificate_goal/divisor);best<-Inf;increases<-0L
  strict_coefficient_goal<-coefficient_goal
  polish_enabled<-length(conns)==3L&&precise&&!length(offsets)&&!is.null(attr(m,"raw.error"))
  if(polish_enabled)coefficient_goal<-min(2e-8,max(coefficient_goal,256*certificate_goal))
  initial<-NULL
  # The null-model score is the optimizer's first evaluation only at the null
  # start; a supplied start (a warm restart) is evaluated afresh.
  if(!length(offsets)&&is.null(attr(m,"raw.error"))&&is.null(model_options$start)) {
    mean<-if(intercept)m$center[response] else .5
    first<-m$mass*m$center[predictors]
    if(intercept)first<-c(m$mass,first)
    initial<-list(value=NA_real_,gradient=unname(mean*first-xy),
      error=c(0,8*.Machine$double.eps*(abs(mean*first)+abs(xy))),radius=abs(if(intercept)start[1] else 0))
  }
  refine<-.vert_refinement("The logistic fit")
  repeat {
    refine()
    gram<-m$scatter[predictors,predictors,drop=FALSE]+m$mass*outer(m$center[predictors],m$center[predictors])
    if(intercept) {
      first<-m$mass*m$center[predictors]
      gram<-rbind(c(m$mass,first),cbind(first,gram))
    }
    initial_inverse<-.vert_inverse(gram)/curvature
    if(length(conns)==3L&&!length(offsets)&&iterations_total==0L&&
       is.null(model_options$start)&&intercept&&length(predictors)) {
      proposal<-.vert_binomial_proposal(m,response,predictors)
      if(!is.null(proposal)) {
        candidate<-setNames(proposal$start,design)
        # Weighted/private moments also propose a start. With no exact null
        # score, BFGS evaluates that proposal before making any decision.
        if(is.null(initial)) {
          start<-candidate;initial_inverse<-proposal$inverse
        } else {
          trial<-evaluate(candidate);unit<-sqrt(pmax(scale,1))
          upper<-sqrt(sum(((abs(trial$gradient)+trial$error[-1L])/unit)^2))
          lower<-sqrt(sum((pmax(0,abs(initial$gradient)-initial$error[-1L])/unit)^2))
          if(is.finite(upper)&&upper<lower) {
          start<-candidate;initial<-trial;initial_inverse<-proposal$inverse
          }
        }
      }
    }
    # The inverse BFGS metric proposes when to buy final information. Only the
    # unchanged information certificate below can authorize a returned fit.
    final_metric<-initial_inverse
    stop_test<-function(beta,evaluation,inverse) {
      final_metric<<-inverse
      if(isTRUE(evaluation$unresolved))return(FALSE)
      g<-sqrt(sum(evaluation$gradient^2))
      if(nzchar(Sys.getenv("DSVERT_STOP_TRACE")))message(sprintf("stop test: score %.3e error %.3e (threshold %.3e) accurate %s; coefficient bound %.3e goal %.3e",
        g,sqrt(sum(evaluation$error[-1]^2)),2*sqrt(sum(evaluation$error[-1]^2)),isTRUE(evaluation$accurate),2*max(rowSums(abs(inverse)))*g,coefficient_goal))
      2*max(rowSums(abs(inverse)))*g<=coefficient_goal||
        (isTRUE(evaluation$accurate)&&g<=2*sqrt(sum(evaluation$error[-1]^2)))
    }
    opt<-.vert_bfgs(evaluate,start,scale,epsilon,maxit,curvature=curvature,
      initial_inverse=initial_inverse,initial_evaluation=initial,slope_only=TRUE,stop_test=stop_test,
      # Strict contraction of the fixed scaled score is a certified merit
      # decrease at any magnitude. Avoid halving a useful complete-cohort step
      # solely because its starting score exceeds an absolute threshold.
      contraction_limit=Inf,terminal_step=length(conns)==3L,
      terminal_radius=1e-4/max(1,row_bound))
    initial<-NULL
    iterations_total<-iterations_total+opt$iterations;trials_total<-trials_total+opt$trials
    if(!opt$converged)stop("The protected logistic score did not converge",call.=FALSE)
    # Propose the same information allowance for all three-owner fits;
    # the actual certificate still decides the fit and any refinement.
    # A precise propensity needs a tighter coefficient radius, while its SE
    # requirement remains 1e-8. Budget information for that reported SE; the
    # full certificate independently checks both radii and requests refinement
    # if this provisional metric was optimistic.
    information_budget<-if(length(conns)==3L).vert_information_budget(final_metric,if(precise)8e-8 else 4e-8) else NULL
    if(!is.null(information_budget)&&information_budget>0) {
      information_scale<-if(is.null(gram_bound))length(design)*max(scale) else gram_bound
      sandwich<-.vert_gram_sandwich_bound(m,final_metric,predictors,intercept)
      if(is.finite(sandwich)&&sandwich>0) {
        # Spend the same proposed covariance budget in A G A coordinates.
        # The actual resolvent enclosure, including its higher-order terms,
        # must still pass every original acceptance threshold below.
        information_scale<-min(information_scale,sandwich/max(rowSums(abs(final_metric)))^2)
      }
      information_tolerance<-min(information_tolerance,information_budget/(4*information_scale))
    } else information_budget<-NULL
    message("Computing logistic information at the final coefficients.")
    refine_information<-.vert_refinement("The logistic information",8L)
    repeat {
      refine_information()
      information_passes<-information_passes+1L
      info<-run(opt$coefficients,"information")
      information_scale<-vapply(pairs,function(ij)sqrt(scale[ij[1]]*scale[ij[2]]),numeric(1))
      h<-matrix(0,length(design),length(design),dimnames=list(design,design))
      for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[k]}
      inverse<-.vert_inverse(h)
      certify<-function(function_error,weights=weight_error,point=opt$coefficients,
                        evaluation=opt$evaluation,information=info) {
        norm<-if(is.null(gram_bound))NULL else length(design)*max(information$error)+gram_bound*function_error
        # |y-mu|<=1 for a binary response, so by Cauchy-Schwarz
        # sum(w*|y-mu|*||x||) <= sqrt(sum(w)*sum(w*||x||^2)).
        z<-.vert_glm_certificate(m,h,inverse,evaluation$gradient,evaluation$error[-1],
          information$error+information_scale*function_error,response,predictors,intercept,row_bound,norm,
          weight_error=weights,residual_mass=if(weights>0)(1+1e-6)*sqrt(m$mass*sum(scale)) else 0,
          weight_score=if(weights>0).vert_ipw_score_shift(m,ipw,(1+1e-6)*sum(scale),weights),coefficients=point,
          score_link=evaluation$link,
          information_link=if(length(conns)==3L)list(error=unname(function_error),quantization=information$error))
        covariance_error<-if(is.null(z$reported))z$covariance else z$reported$covariance.error
        z$valid<-isTRUE(z$valid)&&isTRUE(covariance_error<=1e-8)
        z$hard<-z$valid;z$valid<-z$valid&&z$coef<=certificate_goal;z
      }
      certificate<-certify(info$function_error["information"])
      if(!certificate$valid&&polish_enabled&&isTRUE(opt$evaluation$accurate)) {
        correction<-.vert_binomial_polish(m,h,inverse,opt$coefficients,opt$evaluation$gradient,
          opt$evaluation$error[-1],opt$evaluation$link,
          list(error=unname(info$function_error["information"]),quantization=info$error),
          predictors,intercept,row_bound)
        if(!is.null(correction)) {
          # The existing admitted-model bands can bound this particular
          # displacement more sharply than the full design row norm.
          bands<-.vert_model_call(conns,data,base$model,"bands",list(coefficients=as.list(correction$step)))
          radii<-vapply(bands,`[[`,numeric(1),"radius")
          rounding<-vapply(bands,`[[`,numeric(1),"predictor_error")
          if(any(!is.finite(c(radii,rounding))|c(radii,rounding)<0))
            stop("Invalid local predictor displacement bounds",call.=FALSE)
          correction<-.vert_binomial_polish(m,h,inverse,opt$coefficients,opt$evaluation$gradient,
            opt$evaluation$error[-1],opt$evaluation$link,
            list(error=unname(info$function_error["information"]),quantization=info$error),
            predictors,intercept,row_bound,eta_bound=sum(radii+rounding)*(1+64*.Machine$double.eps))
        }
        if(!is.null(correction)) {
          evaluation<-opt$evaluation;information<-info
          evaluation$gradient<-correction$gradient;evaluation$error[-1]<-correction$error
          evaluation$link<-correction$score_link
          information$function_error["information"]<-correction$information_link$error
          information$function_rounding["information"]<-(information$function_rounding["information"]+
            correction$information_shift)*(1+8*.Machine$double.eps)
          candidate<-certify(information$function_error["information"],point=correction$coefficients,
            evaluation=evaluation,information=information)
          if(candidate$valid) {
            opt$coefficients<-correction$coefficients;opt$evaluation<-evaluation
            info<-information;certificate<-candidate
            iterations_total<-iterations_total+1L;trials_total<-trials_total+1L
            message("Certifying the Newton correction from the verified score and information.")
          }
        }
        if(!certificate$valid) {
          # A failed proposal restores the original stopping requirement and
          # original point; no transported estimate enters the ordinary search.
          polish_enabled<-FALSE;coefficient_goal<-strict_coefficient_goal
        }
      }
      # This counterfactual is only a refinement decision. Only the complete
      # certificate above can authorize returning a result.
      if(certificate$valid||!certify(info$function_rounding["information"])$valid)break
      information_tolerance<-information_tolerance/16
      message("Refining the logistic information approximation to meet the inference error budget.")
    }
    # When only the propagated propensity error blocks the certificate, more
    # outcome precision cannot help: ask for a tighter propensity fit.
    if(!certificate$valid&&weight_error>0) {
      plain<-certify(info$function_error["information"],0)
      if(plain$valid).vert_ipw_precision(.vert_ipw_factor(certificate,plain,certificate_goal))
    }
    if(!certificate$valid&&
       sqrt(sum(opt$evaluation$gradient^2))>4*sqrt(sum(opt$evaluation$error[-1]^2))) {
      coefficient_goal<-coefficient_goal/4;start<-opt$coefficients
      initial<-opt$evaluation
      message("Continuing the score to meet the coefficient certificate.")
      next
    }
    repeat {
      objective<-run(opt$coefficients,"objective")
      objective_error<-objective$error[1]+m$mass*objective$function_error["softplus"]
      deviance<-2*(objective$value[1]-sum(opt$coefficients*xy)-yoffset)
      deviance_error<-2*(objective_error+sum(abs(opt$coefficients)*certificate$xy)+
        yoffset_error+certificate$score*certificate$coef)+weight_error/(1-weight_error)*abs(deviance)
      if(!coarse_objective||isTRUE(deviance_error<=1e-8*max(1,abs(deviance))))break
      # A small deviance can need the original absolute accuracy. Refine at
      # the same coefficients before asking for another optimization round.
      coarse_objective<-FALSE
      message("Refining logistic deviance precision to meet its error budget.")
    }
    if(certificate$valid&&deviance_error<=1e-8*max(1,abs(deviance)))break
    # A tighter optional goal (as for a propensity score) is a target: when more
    # precision stops reducing the radius, the 1e-8 certificate still decides.
    if(certificate_goal<1e-8&&isTRUE(certificate$hard)&&deviance_error<=1e-8*max(1,abs(deviance))&&
       certificate$coef>=.5*best){message("Accepting the smallest certified logistic radius reachable here.");break}
    best<-min(best,certificate$coef);increases<-increases+1L
    if(increases>8L)stop("The logistic numerical certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    fraction<-fraction+4L;tolerance<-tolerance/16;epsilon<-epsilon/4;start<-opt$coefficients
    message("Increasing logistic approximation and accumulation precision to meet the inference error budget.")
    old<-base
    base<-prepare(fraction);weight_error<-.vert_ipw_error(base$moments,ipw)
    .vert_model_call(conns,data,old$model,"close")
    .vert_request(conns,call("vertCloseDS",session=old$plan$session))
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns))stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    m<-base$moments;traffic<-Map(`+`,traffic,attr(m,"traffic"));profiles[[length(profiles)+1L]]<-attr(m,"profiles")
    gram_bound<-.vert_design_gram_bound(m,base$columns,intercept)
    xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
    if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
    if(length(offsets))constants()
  }
  fit<-list(coefficients=opt$coefficients,covariance=inverse,se=sqrt(diag(inverse)),deviance=deviance,
    null.deviance=unname(null),dispersion=1,df.residual=m$n-length(design),rank=length(design),nobs=m$n,
    family=stats::binomial(),formula=stats::as.formula(formula),terms=terms,call=match.call(),converged=TRUE,
    iter=iterations_total,trials=trials_total,information.passes=information_passes,score.evaluations=evaluations,traffic=traffic,profiles=profiles,aic=deviance+2*length(design),df.null=m$n-as.integer(intercept),
    score.error=certificate$coef,se.error=certificate$se,deviance.error=deviance_error,
    covariance.error=certificate$covariance,covariance.same=certificate$same,row.bound=row_bound,
    error.scope="Analytic link approximation, protected quantization and optimizer residual; local moment arithmetic is not fully certified",
    stage=attr(m,"stage"))
  if(precise){fit$revisions<-lapply(base$prepared,`[[`,"revision");fit$fraction<-fraction;fit$tolerance<-tolerance}
  if(precise)fit$response.share<-.vert_response_share(m,response)
  if(!is.null(ipw)) {
    fit$revisions<-lapply(base$prepared,`[[`,"revision");fit$weight.error<-weight_error
    # Parts of the weight error: the propensity design's row bound and the
    # owners' local predictor error, for bounds that follow the coefficients.
    fit$ipw.design.radius<-attr(m,"ipw.design.radius");fit$ipw.local<-attr(m,"ipw.error")
    fit$aic<-NA_real_
    fit$aic.reason<-"R rounds non-integer binomial weights in its AIC; that rounding of protected weights is not computed"
  }
  fit$coordinate.coefficients<-opt$coefficients;fit$coordinate.error<-certificate$coef
  fit<-.vert_coordinate_fit(fit,m,certificate$reported)
  class(fit)<-c("dsvert_glm","glm","lm");fit
}
