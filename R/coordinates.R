# Columns z=(x-c)/s use exact local dyadic transforms. The released constants
# define a fixed change of coordinates, not estimates of unknown parameters.
.vert_coordinate_matrix <- function(m,labels,ordinal=FALSE) {
  q<-length(labels);T<-diag(1,q);dimnames(T)<-list(labels,labels)
  z<-attr(m,"coordinates");if(is.null(z))return(T)
  selected<-intersect(labels,names(z$scale));index<-match(selected,labels)
  diag(T)[index]<-1/z$scale[selected]
  if("(Intercept)"%in%labels)T["(Intercept)",index]<- -z$center[selected]/z$scale[selected]
  if(ordinal) {
    cuts<-setdiff(seq_len(q),index)
    for(i in cuts)T[i,index]<-z$center[selected]/z$scale[selected]
  }
  T
}

.vert_coordinate_report <- function(T,b,V,radius,covariance,same=NULL,exponent=NULL,weight_error=0) {
  p<-ncol(T);eps<-.Machine$double.eps
  beta<-drop(T%*%b);names(beta)<-rownames(T)
  vcov<-T%*%V%*%t(T)
  norm<-sqrt(rowSums(T*T))
  round_beta<-2*(p+1)*eps*drop(abs(T)%*%abs(b))
  round_matrix<-8*(p+1)*eps*(abs(T)%*%abs(V)%*%t(abs(T)))
  round_var<-diag(round_matrix)
  operator2<-min(sum(T*T),max(rowSums(abs(T)))*max(colSums(abs(T))))
  delta<-norm^2*covariance+round_var;variance<-diag(vcov)
  se<-max(ifelse(variance>delta,delta/(sqrt(variance)+sqrt(pmax(0,variance-delta))),sqrt(delta)))
  if(!is.null(same)&&!is.null(exponent)&&is.finite(same)&&same>=0&&is.finite(exponent)&&exponent>=0) {
    if(length(weight_error)!=1L||!is.finite(weight_error)||weight_error<0||weight_error>=1)
      stop("Invalid coordinate weight error bound",call.=FALSE)
    e<-norm^2*same+round_var
    # Congruence preserves Loewner order. Relative row-weight error w gives
    # covariance factors 1/(1+w) and 1/(1-w), also after applying T.
    up<-expm1(exponent)*variance+exp(exponent)*(e+weight_error/(1-weight_error)*(variance+e))
    down<- -expm1(-exponent)*variance+exp(-exponent)*(e+weight_error/(1+weight_error)*(variance-e))
    sharp<-max(up/(sqrt(variance+up)+sqrt(variance)),down/(sqrt(variance)+sqrt(pmax(0,variance-down))))*(1+64*eps)
    se<-min(se,sharp)
  }
  # Outward allowance for evaluating the positive norm/error expressions.
  guard<-1+64*(p+1)*eps
  list(coefficients=beta,covariance=vcov,coef=guard*(sqrt(operator2)*radius+sqrt(sum(round_beta^2))),se=guard*se,
    covariance.error=guard*(operator2*covariance+max(rowSums(round_matrix))),
    same=if(is.null(same))NULL else guard*(operator2*same+max(rowSums(round_matrix))))
}

.vert_coordinate_fit <- function(fit,m,reported=NULL) {
  if(is.null(attr(m,"coordinates")))return(fit)
  T<-.vert_coordinate_matrix(m,names(fit$coefficients))
  if(is.null(reported))reported<-.vert_coordinate_report(T,fit$coefficients,fit$covariance,
    fit$score.error,fit$covariance.error)
  fit$coefficients<-reported$coefficients;fit$covariance<-reported$covariance
  fit$se<-sqrt(diag(fit$covariance));fit$score.error<-reported$coef;fit$se.error<-reported$se
  fit$covariance.error<-reported$covariance.error;fit$covariance.same<-reported$same
  if(!is.null(fit$row.bound))fit$row.bound<-fit$row.bound*norm(solve(T),"2")*(1+32*.Machine$double.eps*nrow(T))
  fit$coordinates<-attr(m,"coordinates");fit
}

# Restore centered sufficient statistics directly; never form large raw sums
# and then subtract the squared original mean. Error matrices follow the same
# affine congruence, using absolute entries for interval radii.
.vert_restore_moments <- function(m) {
  z<-attr(m,"coordinates");if(is.null(z))return(m)
  old<-m$center;scale<-z$scale;center<-z$center;eps<-.Machine$double.eps
  m$center<-center+scale*old;m$scatter<-m$scatter*outer(scale,scale)
  e<-attr(m,"scatter.error")
  if(!is.null(e))attr(m,"scatter.error")<-e*outer(scale,scale)
  raw<-attr(m,"raw.error")
  if(!is.null(raw)) {
    T<-rbind(c(1,rep(0,length(old))),cbind(center,diag(scale,length(old))))
    E<-rbind(c(raw$mass,raw$first),cbind(raw$first,raw$second))
    E<-abs(T)%*%E%*%t(abs(T))
    attr(m,"raw.error")<-list(mass=E[1,1],first=setNames(E[-1,1],names(old)),second=E[-1,-1,drop=FALSE])
    dimnames(attr(m,"raw.error")$second)<-list(names(old),names(old))
  }
  ce<-attr(m,"center.error")
  if(!is.null(ce))attr(m,"center.error")<-scale*ce+2*eps*(abs(center)+abs(scale*old))
  attr(m,"coordinates")<-NULL;m
}
