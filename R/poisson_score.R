.vert_qualified_expression <- function(text,site) {
  visit<-function(e) {
    if(is.symbol(e))return(call("$",as.name(site),e))
    if(!is.call(e))return(e)
    as.call(c(list(e[[1]]),lapply(as.list(e)[-1L],visit)))
  }
  paste(deparse(visit(parse(text=text)[[1]]),width.cutoff=500L),collapse="")
}

.vert_design_expressions <- function(value) {
  expr<-value$recipe$expressions
  lapply(value$columns,function(col) {
    if(col$site=="joint")stop("This Poisson producer requires locally held design columns",call.=FALSE)
    factors<-lapply(col$factors,function(a) {
      e<-expr[[match(a$id,vapply(expr,`[[`,character(1),"id"))]]
      text<-.vert_qualified_expression(e$text,e$site)
      meta<-value$prepared[[e$site]]$expressions[[e$id]]
      if(isTRUE(meta$factor)) {
        levels<-unlist(meta$two)
        if(a$code==2L)co<-as.numeric(seq_along(levels)==a$column) else {
          m<-meta$contrasts
          if(!is.matrix(m))m<-matrix(unlist(m),nrow=length(levels),byrow=TRUE)
          co<-m[,a$column]
        }
        keep<-which(co!=0)
        paste(vapply(keep,function(i)paste0(sprintf("%.17g",co[i]),"*(",text,"==",encodeString(levels[i],quote='"'),")"),character(1)),collapse="+")
      } else if(length(meta$one)>1L)paste0("basis(",text,",",a$column,")") else text
    })
    list(site=col$site,text=paste0("(",unlist(factors),")",collapse="*"))
  })
}

# Safeguarded BFGS uses only the objective and score in its line search.
# Curvature/information is requested once at the returned coefficients.
.vert_bfgs <- function(evaluate,start,scale,tolerance=1e-10,maxit=100L,curvature=1) {
  if(length(curvature)!=1L||!is.finite(curvature)||curvature<=0)
    stop("The initial optimizer scale must be positive and finite",call.=FALSE)
  metric<-pmax(scale*curvature,.Machine$double.eps)
  b<-start;current<-evaluate(b);h<-diag(1/metric,length(b));trials<-0L
  for(iter in seq_len(maxit)) {
    if(max(abs(current$gradient)/sqrt(pmax(scale,1)))<=tolerance)break
    direction<- -drop(h%*%current$gradient)
    if(sum(direction*current$gradient)>=0||any(!is.finite(direction))) {
      h<-diag(1/metric,length(b));direction<- -drop(h%*%current$gradient)
    }
    slope<-sum(direction*current$gradient);step<-1
    repeat {
      trial<-evaluate(b+step*direction);trials<-trials+1L
      slack<-sum(c(current$error[1],trial$error[1]))+8*.Machine$double.eps*max(1,abs(current$value))
      accepted<-trial$value<=current$value+1e-4*step*slope
      if(!accepted&&trial$value<=current$value+slack&&sum(trial$gradient^2)<sum(current$gradient^2))accepted<-TRUE
      if(is.finite(trial$value)&&accepted)break
      step<-step/2
      if(step<2^-40)stop("The protected score line search did not converge",call.=FALSE)
    }
    s<-step*direction;change<-trial$gradient-current$gradient;curvature<-sum(s*change)
    if(curvature>sqrt(.Machine$double.eps)*sqrt(sum(s*s)*sum(change*change))) {
      rho<-1/curvature;v<-diag(1,length(b))-rho*tcrossprod(s,change)
      h<-v%*%h%*%t(v)+rho*tcrossprod(s)
    } else h<-diag(1/metric,length(b))
    b<-b+s;current<-trial
  }
  list(coefficients=b,evaluation=current,iterations=iter,trials=trials,
    converged=max(abs(current$gradient)/sqrt(pmax(scale,1)))<=tolerance)
}

.vert_poisson <- function(formula,data,weights,subset,offset,control,datasources) {
  terms<-stats::terms(stats::as.formula(formula))
  conns<-.dsvert_datasources(datasources);sites<-names(conns)
  base<-.vert_protected_moments(formula,data,conns,subset,fraction=40L,family="poisson",weights=weights,offset=offset,mode="score-base",retain=TRUE)
  on.exit(try(.vert_model_call(conns,data,base$model,"close"),silent=TRUE),add=TRUE)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=base$plan$session)),silent=TRUE),add=TRUE)
  columns<-vapply(base$columns,`[[`,character(1),"name");expressions<-.vert_design_expressions(base)
  response<-columns[1];predictors<-columns[-1];intercept<-attr(terms,"intercept")==1L
  design<-expressions[-1]
  names(design)<-predictors
  if(intercept)design<-c(list("(Intercept)"=list(site=sites[1],text="1")),design)
  anchor<-setNames(vapply(sites,function(s) {
    local<-Filter(function(x)x$site==s,base$recipe$expressions)
    if(length(local))paste0("one(",.vert_qualified_expression(local[[1]]$text,s),")") else {
      cols<-.vert_model_call(conns[s],data,"model-anchor","schema")[[s]]$columns
      paste0("one(",s,"$",cols[[1]],")")
    }
  },character(1)),sites)
  weight<-setNames(as.list(anchor),sites)
  if(!is.null(weights)) {
    w<-base$recipe$expressions[[base$recipe$weight]]
    weight[[w$site]]<-.vert_qualified_expression(w$text,w$site)
  }
  traffic<-attr(base$moments,"traffic");fraction<-40L
  profiles<-list(attr(base$moments,"profiles"))
  m<-base$moments
  offsets<-setNames(lapply(sites,function(s)paste0("0*",anchor[[s]])),sites)
  for(i in c(attr(terms,"offset"),base$recipe$offset)) {
    e<-base$recipe$expressions[[i]]
    offsets[[e$site]]<-paste0(offsets[[e$site]],"+(",.vert_qualified_expression(e$text,e$site),")")
  }
  totals<-function(parts) {
    terms<-vapply(parts,function(part)paste0("I(",part[[sites[1]]],"):I(",part[[sites[2]]],")"),character(1))
    distinct<-unique(terms)
    z<-.vert_protected_moments(stats::as.formula(paste("~",paste(distinct,collapse="+"))),data,conns,
      subset,fraction,mode="totals")
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    list(value=z$totals[match(terms,distinct)],error=z$error[match(terms,distinct)])
  }
  ytext<-expressions[[1]]$text;ysite<-expressions[[1]]$site
  ystats<-lapply(c(paste0("ifelse(",ytext,"==0,0,",ytext,"*log(",ytext,"))"),paste0("lgamma(",ytext,"+1)")),function(e) {
    parts<-weight;parts[[ysite]]<-paste0("(",parts[[ysite]],")*(",e,")");parts
  })
  has_offset<-length(c(attr(terms,"offset"),base$recipe$offset))>0L
  if(has_offset)for(s in sites) {
    part<-weight
    part[[ysite]]<-paste0("(",part[[ysite]],")*(",ytext,")")
    part[[s]]<-paste0("(",part[[s]],")*(",offsets[[s]],")")
    ystats[[length(ystats)+1L]]<-part
  }
  if(has_offset)ystats[[5]]<-setNames(lapply(sites,function(s)paste0("(",weight[[s]],")*exp(",offsets[[s]],")")),sites)
  constant_totals<-totals(ystats);constants<-constant_totals$value
  if(!has_offset)constants<-c(constants,0,0,m$mass)
  constants[1:2]<-constants[1:2]-sum(constants[3:4])
  xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
  if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
  xy<-xy[names(design)]
  evaluations<-0L
  evaluate<-function(beta) {
    evaluations<<-evaluations+1L;message("Poisson score evaluation ",evaluations,".")
    z<-.vert_score_pass(base,beta,"score",data,conns,fraction)
    traffic<<-Map(`+`,traffic,z$traffic);profiles[[length(profiles)+1L]]<<-z$profiles
    list(value=z$value[1]-sum(beta*xy),gradient=z$value[-1]-xy,mu=z$value[1],error=z$error)
  }
  start<-setNames(rep(0,length(design)),names(design))
  if(intercept)start[1]<-log(max(m$mass*m$center[response]/constants[5],.Machine$double.eps))
  scale<-vapply(seq_along(design),function(i)if(names(design)[i]=="(Intercept)")m$mass else
    m$scatter[names(design)[i],names(design)[i]]+m$mass*m$center[names(design)[i]]^2,numeric(1))
  epsilon<-if(is.null(control$epsilon))1e-10 else control$epsilon
  maxit<-if(is.null(control$maxit))100L else control$maxit
  pairs<-unlist(lapply(seq_along(design),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
  iterations_total<-trials_total<-information_passes<-0L
  repeat {
    opt<-.vert_bfgs(evaluate,start,scale,tolerance=epsilon,maxit=maxit,
      curvature=if(m$center[response]>0)m$center[response] else 1)
    iterations_total<-iterations_total+opt$iterations;trials_total<-trials_total+opt$trials
    information_passes<-information_passes+1L
    if(!opt$converged)stop("The protected Poisson score did not converge",call.=FALSE)
    message("Computing Poisson information at the final coefficients.")
    info<-.vert_score_pass(base,opt$coefficients,"information",data,conns,fraction)
    traffic<-Map(`+`,traffic,info$traffic);profiles[[length(profiles)+1L]]<-info$profiles
    h<-matrix(0,length(design),length(design),dimnames=list(names(design),names(design)))
    for(k in seq_along(pairs)){ij<-pairs[[k]];h[ij[1],ij[2]]<-h[ij[2],ij[1]]<-info$value[k]}
    inverse<-.vert_inverse(h)
    certificate<-.vert_glm_certificate(m,h,inverse,opt$evaluation$gradient,opt$evaluation$error[-1],
      info$error,response,predictors,intercept)
    deviance<-2*(constants[1]-sum(opt$coefficients*xy)-m$mass*m$center[response]+opt$evaluation$mu)
    raw_error<-attr(m,"raw.error")
    response_error<-if(is.null(raw_error))0 else raw_error$first[response]
    constant_error<-sum(constant_totals$error[c(1,if(has_offset)c(3,4))])
    deviance_error<-2*(constant_error+sum(abs(opt$coefficients)*certificate$xy)+response_error+
      opt$evaluation$error[1]+certificate$score*certificate$coef)
    if(certificate$valid&&deviance_error<=1e-8*max(1,abs(deviance)))break
    fraction<-fraction+4L;epsilon<-epsilon/4;start<-opt$coefficients
    message("Increasing Poisson accumulation precision to meet the inference error budget.")
    old<-base
    base<-.vert_protected_moments(formula,data,conns,subset,fraction= fraction,family="poisson",weights=weights,
      offset=offset,mode="score-base",retain=TRUE)
    .vert_model_call(conns,data,old$model,"close")
    .vert_request(conns,call("vertCloseDS",session=old$plan$session))
    if(!identical(lapply(base$prepared,`[[`,"revision"),lapply(old$prepared,`[[`,"revision"))||
       !identical(base$columns,old$columns))stop("Model data changed during the fit; restart the analysis",call.=FALSE)
    m<-base$moments;traffic<-Map(`+`,traffic,attr(m,"traffic"));profiles[[length(profiles)+1L]]<-attr(m,"profiles")
    xy<-m$scatter[predictors,response]+m$mass*m$center[predictors]*m$center[response]
    if(intercept)xy<-c("(Intercept)"=unname(m$mass*m$center[response]),xy)
    xy<-xy[names(design)]
    constant_totals<-totals(ystats);constants<-constant_totals$value
    if(!has_offset)constants<-c(constants,0,0,m$mass)
    constants[1:2]<-constants[1:2]-sum(constants[3:4])
  }
  null_multiplier<-if(intercept)m$mass*m$center[response]/constants[5] else 1
  null<-2*(constants[1]-m$mass*m$center[response]*log(null_multiplier)-m$mass*m$center[response]+constants[5]*null_multiplier)
  fit<-list(coefficients=opt$coefficients,covariance=inverse,se=sqrt(diag(inverse)),deviance=deviance,
    null.deviance=null,dispersion=1,df.residual=m$n-length(design),rank=length(design),nobs=m$n,
    family=stats::poisson(),formula=stats::as.formula(formula),terms=terms,call=match.call(),
    converged=TRUE,iter=iterations_total,trials=trials_total,information.passes=information_passes,score.evaluations=evaluations,traffic=traffic,profiles=profiles,
    aic=2*(opt$evaluation$value+constants[2])+2*length(design),df.null=m$n-as.integer(intercept),
    score.error=certificate$coef,se.error=certificate$se,deviance.error=deviance_error,
    error.scope="Protected quantization and optimizer residual; local floating point is not fully certified",stage="complete aligned cohort (draft 3, step 17)")
  class(fit)<-c("dsvert_glm","glm","lm");fit
}
