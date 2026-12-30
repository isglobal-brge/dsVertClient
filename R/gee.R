# Gaussian GEE (identity link) from protected cluster moments, as geepack::geeglm.
# Released aggregates: the design Gram, cluster sums of the design and response
# (clusters below nfilter.subset/nfilter.tab are refused by groups()), and the
# per-cluster scores X_c' r_c at the final coefficients. geepack's moment
# estimators then follow exactly: scale sum(r^2)/N, exchangeable correlation
# sum_c sum_{i!=j} r_i r_j / (phi * sum_c n_c (n_c - 1)), robust sandwich.

.vert_gee_terms <- function(formula) {
  formula<-stats::as.formula(formula,env=baseenv())
  terms<-stats::terms(formula)
  if(attr(terms,"response")!=1L)stop("Supply a response in the formula",call.=FALSE)
  list(formula=formula,labels=attr(terms,"term.labels"),intercept=attr(terms,"intercept")==1L,
    response=paste(deparse(formula[[2]]),collapse=""))
}

.vert_gee_solve <- function(G,Xy,yy,N,S,Sy,nc,corstr,tolerance=1e-15,maxit=1000L) {
  beta<-drop(.vert_inverse(G)%*%Xy);alpha<-0
  residual_ss<-function(b)yy-2*sum(b*Xy)+drop(crossprod(b,G%*%b))
  update_alpha<-function(b) {
    rss<-residual_ss(b);phi<-rss/N;Rc<-Sy-drop(S%*%b)
    (sum(Rc^2)-rss)/sum(nc*(nc-1))/phi
  }
  converged<-corstr=="independence"
  if(!converged)for(iteration in seq_len(maxit)) {
    alpha<-update_alpha(beta);w<-alpha/(1+(nc-1)*alpha)
    A<-G-crossprod(S*sqrt(w));new<-drop(.vert_inverse(A)%*%(Xy-drop(crossprod(S,w*Sy))))
    change<-max(abs(new-beta));beta<-new
    if(change<=tolerance*max(1,abs(beta))){converged<-TRUE;break}
  }
  if(!converged)stop("The GEE correlation iteration did not converge",call.=FALSE)
  if(corstr=="exchangeable")alpha<-update_alpha(beta)
  phi<-residual_ss(beta)/N
  list(beta=beta,alpha=alpha,phi=phi,iterations=if(corstr=="exchangeable")iteration else 0L)
}

.vert_gee <- function(formula,data,id,corstr,datasources) {
  conns<-.dsvert_datasources(datasources);t<-.vert_gee_terms(formula)
  if(length(conns)<2L)stop("Gaussian GEE needs at least two owners",call.=FALSE)
  if(!is.character(id)||length(id)!=1L)stop("Name the cluster variable with id=",call.=FALSE)
  fraction<-52L
  # Design Gram on the complete aligned cohort.
  moments<-.vert_protected_moments(t$formula,data,conns,fraction=fraction,joint=FALSE)
  m<-moments$moments;names<-vapply(moments$columns,`[[`,character(1),"name");response<-names[1];predictors<-names[-1]
  design<-c(if(t$intercept)"(Intercept)",predictors);p<-length(design)
  raw<-m$scatter+m$mass*outer(m$center,m$center);N<-m$n
  G<-raw[predictors,predictors,drop=FALSE];Xy<-raw[predictors,response];yy<-raw[response,response]
  if(t$intercept){first<-m$mass*m$center[predictors];G<-rbind(c(m$mass,first),cbind(first,G));Xy<-c(m$mass*m$center[response],Xy)}
  dimnames(G)<-list(design,design);names(Xy)<-design
  traffic<-attr(m,"traffic")
  # Cluster sums of the design and the response.
  group<-paste0("groups(",id,")")
  pieces<-c(group,paste0(group,":(",c(predictors,response),")"))
  sums<-.vert_protected_moments(stats::reformulate(pieces,intercept=FALSE),data,conns,fraction=fraction,mode="totals",joint=FALSE)
  traffic<-Map(`+`,traffic,sums$traffic)
  C<-length(sums$totals)%/%(length(predictors)+2L)
  if(C<2L||C*(length(predictors)+2L)!=length(sums$totals))stop("Unexpected cluster moment layout",call.=FALSE)
  totals<-matrix(sums$totals,C)
  nc<-round(totals[,1]);S<-cbind(if(t$intercept)nc,totals[,1L+seq_along(predictors),drop=FALSE]);Sy<-totals[,ncol(totals)]
  colnames(S)<-design
  fit<-.vert_gee_solve(G,Xy,yy,N,S,Sy,nc,corstr)
  # Per-cluster scores at the final coefficients: the response carries the
  # local partial predictors as offsets, so no row-level residual is formed.
  b<-fit$beta;text<-function(v)formatC(v,digits=17,format="g")
  owner<-vapply(moments$columns[-1],`[[`,character(1),"site")
  offsets<-character()
  sites<-names(conns);constant<-if(t$intercept)text(b[1]) else "0"
  for(s in sites) {
    own<-which(owner==s);parts<-if(length(own))paste0(text(b[predictors[own]]),"*",predictors[own]) else character()
    if(s==sites[1])parts<-c(constant,parts)
    if(length(parts))offsets<-c(offsets,paste0("offset(",paste(parts,collapse="+"),")"))
  }
  if(any(!predictors%in%t$labels))stop("GEE design terms must be plain numeric columns",call.=FALSE)
  score<-.vert_protected_moments(stats::reformulate(c(group,paste0(group,":(",predictors,")"),offsets),response=t$response,intercept=FALSE),
    data,conns,fraction=fraction,mode="score-base",joint=FALSE)
  traffic<-Map(`+`,traffic,attr(score$moments,"traffic"))
  # terms() orders main effects before interactions: the C group indicators
  # come first, then one block of C columns per predictor.
  sm<-score$moments
  cross<-sm$scatter[-1,1]+sm$mass*sm$center[-1]*sm$center[1]
  if(length(cross)!=C*(length(predictors)+1L))stop("Unexpected cluster score layout",call.=FALSE)
  XR<-matrix(cross,C);if(!t$intercept)XR<-XR[,-1,drop=FALSE]
  alpha<-fit$alpha;phi<-fit$phi;w<-alpha/(1+(nc-1)*alpha);scale<-1/(phi*(1-alpha))
  Rc<-Sy-drop(S%*%b)
  I0<-scale*(G-crossprod(S*sqrt(w)));U<-scale*(XR-S*(w*Rc));I1<-crossprod(U)
  inverse<-.vert_inverse(I0);V<-inverse%*%I1%*%inverse;dimnames(V)<-list(design,design)
  structure(list(coefficients=setNames(b,design),vcov=V,se=sqrt(diag(V)),
    geese=list(alpha=if(corstr=="exchangeable")c(alpha=alpha) else numeric(),gamma=c(`(Intercept)`=phi),
      clusz=nc,ncluster=C,iterations=fit$iterations),corstr=corstr,std.err="san.se",nobs=N,
    family=stats::gaussian(),formula=t$formula,id=id,traffic=traffic,
    error.scope="Protected quantization of the released cluster moments; the GEE iteration is not certified"),
    class=c("dsvert_geeglm","geeglm"))
}

#' Gaussian GEE from protected cluster moments
#'
#' Fits \code{geepack::geeglm(formula, family = gaussian, id = id, corstr = corstr)}
#' with robust (sandwich) standard errors from released cluster moments. Each
#' cluster must reach the disclosure threshold; the cohort is the complete
#' aligned cohort.
#' @param formula Model formula with numeric design columns.
#' @param family Only \code{gaussian()} (identity link) here.
#' @param data Aligned table name.
#' @param id Name of the cluster variable (held by one owner).
#' @param corstr "independence" or "exchangeable".
#' @param datasources DataSHIELD connections (two or more owners; three or more use the keyed chain).
#' @export
ds.vert.geeglm <- function(formula,family=stats::gaussian(),data=NULL,id,corstr=c("independence","exchangeable"),datasources=NULL) {
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  if(!identical(family$family,"gaussian")||!identical(family$link,"identity"))stop("This GEE producer fits the Gaussian identity family",call.=FALSE)
  out<-.vert_gee(formula,data,id,match.arg(corstr),datasources);out$call<-match.call();out
}

coef.dsvert_geeglm <- function(object,...)object$coefficients
vcov.dsvert_geeglm <- function(object,...)object$vcov
summary.dsvert_geeglm <- function(object,...) {
  wald<-(object$coefficients/object$se)^2
  table<-cbind(Estimate=object$coefficients,Std.err=object$se,Wald=wald,`Pr(>|W|)`=stats::pchisq(wald,1,lower.tail=FALSE))
  structure(list(coefficients=table,corstr=object$corstr,alpha=object$geese$alpha,scale=object$geese$gamma,
    clusters=object$geese$ncluster,call=object$call),class="summary.dsvert_geeglm")
}
print.summary.dsvert_geeglm <- function(x,...) {
  cat("Gaussian GEE (",x$corstr,") with robust standard errors, ",x$clusters," clusters\n\n",sep="")
  stats::printCoefmat(x$coefficients,P.values=TRUE,has.Pvalue=TRUE,...)
  if(length(x$alpha))cat("\nCorrelation alpha:",format(x$alpha),"\n")
  cat("Scale:",format(x$scale),"\n");invisible(x)
}
print.dsvert_geeglm <- function(x,...){print(summary(x),...);invisible(x)}
