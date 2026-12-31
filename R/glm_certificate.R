# Canonical Poisson and binomial information changes by at most exp(B*r)
# on a coefficient ball of radius r when every design row has norm <= B.
# weight_error bounds |w_exact/w_used - 1| for every row (propagated propensity
# error); residual_mass bounds sum(w_used*|y-mu|*||x||) at the returned point.
.vert_glm_certificate <- function(m,h,inverse,gradient,score_error,information_error,
                                  response,predictors,intercept,row_bound=NULL,information_norm=NULL,
                                  weight_error=0,residual_mass=0,weight_score=NULL,coefficients=NULL,score_link=NULL,
                                  information_link=NULL) {
  eps<-.Machine$double.eps;dimension<-nrow(h)
  residual<-max(rowSums(abs(diag(1,dimension)-h%*%inverse)))+
    (dimension*eps/(1-dimension*eps))*max(rowSums(abs(h)%*%abs(inverse)))
  norm_inverse<-max(rowSums(abs(inverse)))/(1-residual)
  if(is.null(information_norm))information_norm<-dimension*max(information_error)
  if(length(information_norm)!=1L||!is.finite(information_norm)||information_norm<0)
    stop("Invalid information error bound",call.=FALSE)
  information_error<-information_norm
  lower<-1/norm_inverse-information_error
  xyerror<-.vert_xy_error(m,response,predictors,intercept)
  g<-sqrt(sum((abs(gradient)+score_error+xyerror)^2))
  if(length(weight_error)!=1L||!is.finite(weight_error)||weight_error<0||weight_error>=1||
     length(residual_mass)!=1L||!is.finite(residual_mass)||residual_mass<0)stop("Invalid weight error bound",call.=FALSE)
  relative<-weight_error/(1-weight_error)
  # Exact weights move the score by at most relative*residual_mass (or a
  # supplied sharper weight_score) and scale the information by a factor in
  # [1-e, 1+e].
  shift<-if(is.null(weight_score))relative*residual_mass else weight_score
  if(length(shift)!=1L||!is.finite(shift)||shift<0)stop("Invalid weight score bound",call.=FALSE)
  g<-g+shift;lower<-lower*(1-weight_error)
  radius<-2*g/lower
  if(is.null(row_bound)) {
    rows<-vapply(predictors,function(name)
      (abs(m$center[name])+sqrt(m$scatter[name,name]/attr(m,"weight_min")))^2,numeric(1))
    row_bound<-sqrt(sum(rows)+as.integer(intercept))
  }
  if(length(row_bound)!=1L||!is.finite(row_bound)||row_bound<0)
    stop("Invalid design norm bound",call.=FALSE)
  same<-norm_inverse^2*information_error/(1-norm_inverse*information_error)+norm_inverse*residual
  if(!is.null(information_link)&&residual<1&&norm_inverse*information_error<1) {
    # In the resolvent expansion, retain A Delta A before taking a norm.
    # The link perturbation is X'W diag(delta) X, so its first term is
    # bounded by e ||A G A||. Quantization remains an entrywise enclosure.
    a<-max(rowSums(abs(inverse)));ea<-norm_inverse*residual
    sandwich<-.vert_gram_sandwich_bound(m,inverse,predictors,intercept)
    q<-matrix(0,dimension,dimension);at<-0L
    for(i in seq_len(dimension))for(j in seq_len(i)) {
      at<-at+1L;q[i,j]<-q[j,i]<-information_link$quantization[at]
    }
    e<-information_link$error
    if(length(e)==1L&&is.finite(e)&&e>=0&&all(is.finite(q)&q>=0)&&is.finite(sandwich)) {
      gamma<-dimension*eps/(1-dimension*eps)
      first<-e*sandwich+max(rowSums(abs(inverse)%*%q%*%abs(inverse)))*(1+8*gamma)+16*dimension*2^-1074
      sharper<-first+(2*a*ea+ea^2)*information_error+
        norm_inverse^3*information_error^2/(1-norm_inverse*information_error)+ea
      same<-min(same,sharper*(1+128*dimension*eps))
    }
  }
  if((weight_error==0||!is.null(score_link))&&lower>0&&residual<1&&is.finite(same)&&same>=0) {
    # Bound H(beta)^-1 g before taking a norm. For the map with this fixed
    # inverse, ||F'(b)|| <= kappa*expm1(B*r) throughout the radius-r ball.
    # A displacement <= r/2 and contraction <= 1/2 certify a root in that
    # ball. This avoids charging every score direction the smallest curvature.
    q<-score_error+xyerror
    absolute<-abs(inverse)%*%(abs(gradient)+q)
    displacement<-abs(drop(inverse%*%gradient))+drop(abs(inverse)%*%q)+
      (dimension*eps/(1-dimension*eps))*drop(absolute)+8*dimension*2^-1074
    top<-max(displacement)
    step_norm<-if(top==0)0 else top*sqrt(sum((displacement/top)^2))
    if(!is.null(score_link)) {
      # The same per-row link error appears in every score coordinate.
      # Keep its ellipsoid X'W delta instead of enclosing each coordinate
      # independently. Protected quantization and XY retain their boxes.
      shared<-.vert_glm_link_radius(m,inverse,predictors,intercept,score_link$error)
      other<-score_link$quantization+xyerror
      if(length(other)==dimension&&all(is.finite(other)&other>=0)&&is.finite(shared)) {
        separated<-abs(drop(inverse%*%gradient))+drop(abs(inverse)%*%other)+
          (dimension*eps/(1-dimension*eps))*drop(absolute)+8*dimension*2^-1074
        top<-max(separated)
        solved<-if(top==0)0 else top*sqrt(sum((separated/top)^2))
        step_norm<-min(step_norm,(solved+shared)*(1+64*dimension*eps))
      }
    }
    # Exact propensity weights lie between (1-e) and 1/(1-e) times the
    # used weights. Their inverse-information change is at most
    # e/(1-e) * ||H_used^-1||. Keep the known score direction and add only
    # the unknown weight-score shift as an operator-norm enclosure.
    a<-max(rowSums(abs(inverse)));same_score<-same
    if(weight_error>0)same_score<-(same+relative*(a+same))*(1+128*dimension*eps)
    displacement_bound<-(step_norm+a*shift+same_score*g)*(1+64*dimension*eps)
    candidate<-2*displacement_bound
    contraction<-expm1(row_bound*candidate)*(max(rowSums(abs(h)))+information_error)/
      ((1-weight_error)*lower)*(1+64*dimension*eps)
    if(is.finite(candidate)&&candidate>=0&&candidate<radius&&is.finite(contraction)&&contraction<=.5) {
      # The candidate ball proves existence first. On that same ball, the
      # fixed-point remainder gives distance <= displacement/(1-contraction).
      # Near a root this is appreciably sharper than the generic factor two.
      radius<-min(candidate,displacement_bound/(1-contraction)*(1+64*dimension*eps))
    }
  }
  change<-expm1(row_bound*radius)*(max(rowSums(abs(h)))+information_error)+information_error
  # In Loewner order |H(w_exact)-H(w)| <= relative*H(w), and on the ball
  # H(w) <= exp(row_bound*radius)*(h+error); the 2-norm is below the inf-norm.
  if(weight_error>0)change<-change+relative*exp(row_bound*radius)*(max(rowSums(abs(h)))+information_error)
  covariance_error<-norm_inverse^2*change/(1-norm_inverse*change)+norm_inverse*residual
  if(is.finite(same)&&same>=0) {
    transported<-same+(expm1(row_bound*radius)+weight_error)/(1-weight_error)*
      (max(rowSums(abs(inverse)))+same)
    covariance_error<-min(covariance_error,transported*(1+128*dimension*eps))
  }
  variances<-diag(inverse)
  se_error<-max(ifelse(variances>covariance_error,
    covariance_error/(sqrt(variances)+sqrt(pmax(0,variances-covariance_error))),sqrt(covariance_error)))
  # First bound inversion at this beta, then propagate the coefficient ball
  # in Loewner order. Multiplicative information changes multiply each exact
  # variance; charging ||H|| ||H^-1||^2 for this step loses that structure.
  se_error<-min(se_error,.vert_se_ball(variances,same,row_bound*radius,weight_error))
  valid<-is.finite(residual)&&residual<1&&lower>0&&is.finite(radius)&&radius*row_bound<=log(2)&&
    radius<=1e-8&&norm_inverse*change<1&&is.finite(se_error)&&se_error<=1e-8
  reported<-NULL
  if(!is.null(attr(m,"coordinates"))&&!is.null(coefficients)) {
    T<-.vert_coordinate_matrix(m,names(coefficients))
    reported<-.vert_coordinate_report(T,coefficients,inverse,radius,covariance_error,
      same=same,exponent=row_bound*radius,weight_error=weight_error)
    valid<-valid&&is.finite(reported$coef)&&reported$coef<=1e-8&&is.finite(reported$se)&&reported$se<=1e-8
  }
  list(reported=reported,valid=isTRUE(valid),coef=radius,se=se_error,score=g,xy=xyerror,weights=2*shift/lower,covariance=covariance_error,
    same=same)
}

# ||A X'W delta||_2 <= sqrt(sum(w))*error*sqrt(||A G A'||_2), G=X'WX.
# This uses only admitted raw moments and their enclosures; A is the fixed
# computed inverse in the score-ball map, so it need not be an exact inverse.
.vert_glm_link_radius <- function(m,inverse,predictors,intercept,error) {
  p<-nrow(inverse);eps<-.Machine$double.eps
  if(length(error)!=1L||!is.finite(error)||error<0||p*eps>=1)return(Inf)
  raw<-.vert_raw_gram(m,predictors,intercept)
  if(is.null(raw))return(Inf)
  upper<-.vert_gram_sandwich_bound(m,inverse,predictors,intercept)
  (sqrt(raw$mass)*error*sqrt(upper)+16*p*2^-1074)*(1+128*p*eps)
}

.vert_gram_sandwich_bound <- function(m,inverse,predictors,intercept) {
  p<-nrow(inverse);eps<-.Machine$double.eps
  if(p*eps>=1)return(Inf)
  raw<-.vert_raw_gram(m,predictors,intercept)
  if(is.null(raw)||!identical(dim(raw$value),dim(inverse)))return(Inf)
  gram<-raw$value;enclosure<-raw$error
  gamma<-p*eps/(1-p*eps);a<-abs(inverse)
  product<-inverse%*%gram%*%t(inverse)
  uncertainty<-a%*%enclosure%*%t(a)+(2*gamma+gamma^2)*(a%*%abs(gram)%*%t(a))+16*p*2^-1074
  upper<-max(rowSums(abs(product)+uncertainty))*(1+128*p*eps)
  upper
}

# Reconstruct a full admitted Gram matrix with the error of the original raw
# totals and of undoing centring. Score-base moments omit cross-owner entries
# and must never be treated as a full Gram matrix.
.vert_raw_gram <- function(m,predictors,intercept) {
  raw<-attr(m,"raw.error");eps<-.Machine$double.eps
  if(!inherits(m,"vert_moments")||is.null(raw)||length(raw$mass)!=1L||
     !is.finite(raw$mass)||raw$mass<0||!is.matrix(raw$second)||
     !all(predictors%in%rownames(raw$second))||!all(predictors%in%colnames(raw$second))||
     !all(predictors%in%names(raw$first)))return(NULL)
  center<-m$center[predictors];product<-m$mass*outer(center,center)
  gram<-m$scatter[predictors,predictors,drop=FALSE]+product
  enclosure<-raw$second[predictors,predictors,drop=FALSE]+
    64*eps*(abs(m$scatter[predictors,predictors,drop=FALSE])+abs(product))+8*2^-1074
  if(intercept) {
    first<-m$mass*center;first_error<-raw$first[predictors]+16*eps*abs(first)+8*2^-1074
    gram<-rbind(c(m$mass,first),cbind(first,gram))
    enclosure<-rbind(c(raw$mass,first_error),cbind(first_error,enclosure))
  }
  if(any(!is.finite(enclosure)|enclosure<0)||!is.finite(m$mass+raw$mass)||m$mass+raw$mass<0)return(NULL)
  list(value=gram,error=enclosure,mass=m$mass+raw$mass)
}

.vert_se_ball <- function(variances,same,t,weight_error=0) {
  relative<-weight_error/(1-weight_error)
  if(is.finite(same)&&same>=0&&all(variances>same)&&is.finite(t)&&t>=0) {
    up<-expm1(t)*variances+exp(t)*(same+relative*(variances+same))
    down<- -expm1(-t)*variances+exp(-t)*(same+weight_error/(1+weight_error)*(variances-same))
    sharp<-max(up/(sqrt(variances+up)+sqrt(variances)),
      down/(sqrt(variances)+sqrt(pmax(0,variances-down))))*(1+64*.Machine$double.eps)
    return(sharp)
  }
  Inf
}

.vert_xy_error <- function(m,response,predictors,intercept) {
  raw<-attr(m,"raw.error")
  if(!is.null(raw)) {
    error<-raw$second[predictors,response]
    if(intercept)error<-c(raw$first[response],error)
  } else {
    quantization<-attr(m,"quantization");if(is.null(quantization))quantization<-0
    error<-quantization*sqrt(m$scatter[response,response]/m$n)*
      sqrt(diag(m$scatter[predictors,predictors,drop=FALSE])/m$n)
    if(intercept)error<-c(0,error)
  }
  error
}

# Invert the same-point covariance/SE budget before buying information. The
# BFGS metric is a proposal, never a certificate: reserve most of the budget
# for its uncertainty, the coefficient ball, and local arithmetic. The actual
# information and unchanged 1e-8 acceptance tests still authorize the fit.
.vert_information_budget <- function(inverse,goal=1e-8) {
  norm<-2*max(rowSums(abs(inverse)))
  variance<-min(diag(inverse))/2
  if(!is.finite(norm)||norm<=0||!is.finite(variance)||variance<=0)return(0)
  delta<-min(variance/2,goal*sqrt(variance))
  delta/(norm^2+delta*norm)
}

# A uniform row-weight error perturbs information by X' diag(e) X. The
# concatenated design's squared operator norm is bounded by the sum of its
# local blocks' squared norms. Full admitted raw moments give a sharper bound;
# score-base moments, which omit cross-owner entries, retain the block bound.
.vert_design_gram_bound <- function(m,columns,intercept) {
  if(!is.null(attr(m,"raw.error"))) {
    predictors<-vapply(columns[-1L],`[[`,character(1),"name")
    raw<-.vert_raw_gram(m,predictors,intercept)
    if(is.null(raw))return(NULL)
    bound<-max(rowSums(abs(raw$value)+raw$error))*(1+128*nrow(raw$value)*.Machine$double.eps)
    return(if(is.finite(bound)&&bound>=0)bound else NULL)
  }
  columns<-columns[-1L]
  if(any(vapply(columns,function(x)x$site=="joint",logical(1))))return(NULL)
  sites<-names(attr(m,"prepared"))
  if(!length(sites))return(NULL)
  bound<-0
  for(site in sites) {
    selected<-vapply(Filter(function(x)x$site==site,columns),`[[`,character(1),"name")
    block<-abs(m$scatter[selected,selected,drop=FALSE])+
      m$mass*outer(abs(m$center[selected]),abs(m$center[selected]))
    if(intercept&&site==sites[1L]) {
      first<-m$mass*abs(m$center[selected])
      block<-rbind(c(m$mass,first),cbind(first,block))
    }
    if(nrow(block))bound<-bound+max(rowSums(block))
  }
  operations<-8*(m$n+length(columns)+length(sites)+1)
  if(operations*.Machine$double.eps>=1)return(NULL)
  bound<-bound/(1-operations*.Machine$double.eps)
  if(!is.finite(bound)||bound<0)return(NULL)
  bound
}
