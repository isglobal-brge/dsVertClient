# Recenter a verified logistic score and information enclosure at a proposed
# Newton point. No distribution assumption or new protected total is used.
# For the logistic mean, sup |mu''| = 1/(6 sqrt(3)) < 1/10. Thus a predictor
# displacement bounded by r changes information weights by at most r/10,
# and the score's Taylor remainder has a shared row bound r^2/20.
.vert_binomial_polish <- function(m,h,inverse,beta,gradient,score_error,score_link,
                                  information_link,predictors,intercept,row_bound,
                                  eta_bound=NULL) {
  p<-length(beta);eps<-.Machine$double.eps
  if(p<1L||p*eps>=1/64||is.null(score_link)||is.null(information_link)||
     length(gradient)!=p||length(score_error)!=p||
     !identical(dim(h),c(p,p))||!identical(dim(inverse),c(p,p))||
     length(score_link$quantization)!=p||length(information_link$quantization)!=p*(p+1)/2||
     length(score_link$error)!=1L||length(information_link$error)!=1L||
     length(row_bound)!=1L||!is.finite(row_bound)||row_bound<0)return(NULL)
  errors<-c(score_error,score_link$error,score_link$quantization,
    information_link$error,information_link$quantization)
  if(any(!is.finite(c(beta,gradient,h,inverse,errors)))||any(errors<0))return(NULL)
  raw<-.vert_raw_gram(m,predictors,intercept)
  if(is.null(raw)||raw$mass<=0||any(diag(raw$value)+diag(raw$error)<0))return(NULL)
  gamma<-p*eps/(1-p*eps);inflate<-1+64*gamma+16*eps;tiny<-16*p*2^-1074
  norm2<-function(z){a<-max(abs(z));if(a==0)0 else a*sqrt(sum((z/a)^2))*inflate}
  candidate<-beta-drop(inverse%*%gradient);step<-candidate-beta
  if(any(!is.finite(c(candidate,step))))return(NULL)
  # The returned double coefficients define the new point. Charge rounding
  # of their subtraction, rather than assuming an exactly computed step.
  subtraction<-eps*(abs(candidate)+abs(beta))*inflate+tiny
  radius<-row_bound*(norm2(step)+norm2(subtraction))*inflate+tiny
  if(!is.null(eta_bound)) {
    if(length(eta_bound)!=1L||!is.finite(eta_bound)||eta_bound<0)return(NULL)
    radius<-min(radius,(eta_bound+row_bound*norm2(subtraction))*inflate+tiny)
  }
  if(!is.finite(radius)||radius>1e-4)return(NULL)
  q<-matrix(0,p,p);at<-0L
  for(i in seq_len(p))for(j in seq_len(i)) {
    at<-at+1L;q[i,j]<-q[j,i]<-information_link$quantization[at]
  }
  moved<-drop(h%*%step);gnew<-gradient+moved
  rounding<-gamma*drop(abs(h)%*%abs(step))+eps*(abs(gradient)+abs(moved))+
    drop(abs(h)%*%subtraction)+tiny
  extra_quant<-(drop(q%*%(abs(step)+subtraction))+rounding)*inflate+tiny
  extra_mean<-(information_link$error*radius+radius^2/20)*inflate+tiny
  scale<-sqrt(raw$mass*pmax(0,diag(raw$value)+diag(raw$error)))*inflate+tiny
  shift<-radius/10*inflate+tiny
  result<-list(coefficients=candidate,gradient=gnew,
    error=(score_error+extra_quant+scale*extra_mean)*inflate+tiny,
    score_link=list(error=(score_link$error+extra_mean)*inflate+tiny,
      quantization=(score_link$quantization+extra_quant)*inflate+tiny),
    information_link=list(error=(information_link$error+shift)*inflate+tiny,
      quantization=information_link$quantization),
    information_shift=shift,radius=radius,step=step)
  if(any(!is.finite(unlist(result,use.names=FALSE))))return(NULL)
  result
}
