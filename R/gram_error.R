# Perturbation certificate for the protected fixed-point accumulation. This
# covers quantization; it is deliberately not labelled a whole-fit floating
# point certificate. Local R arithmetic and reference-solver error are separate.
.vert_gram_error <- function(moments,fit,response,predictors,intercept=TRUE) {
  n<-moments$n;sy<-sqrt(moments$scatter[response,response]/n)
  sx<-sqrt(diag(moments$scatter[predictors,predictors,drop=FALSE])/n)
  if(sy==0||!length(predictors))return(list(coef=0,se=0,deviance=0))
  if(!is.finite(sy)||any(sx==0))return(list(coef=Inf,se=Inf,deviance=Inf))
  g<-moments$scatter[predictors,predictors,drop=FALSE]/outer(sx,sx)
  if(!intercept)g<-g+n*outer(moments$center[predictors]/sx,moments$center[predictors]/sx)
  a<-.vert_inverse(g);norma<-if(length(a))max(rowSums(abs(a))) else 0
  theta<-fit$coefficients[predictors]*sx/sy
  e<-attr(moments,"quantization");p<-length(predictors);h<-norma*p*e
  if(!is.null(attr(moments,"scatter.error"))) {
    variables<-c(response,predictors);scales<-c(sy,sx)
    e<-max(attr(moments,"scatter.error")[variables,variables,drop=FALSE]/outer(scales,scales))
    h<-norma*p*e
  }
  if(h>=1)return(list(coef=Inf,se=Inf,deviance=Inf))
  dt<-norma*e*(1+sum(abs(theta)))/(1-h)
  db<-if(p)max(dt*sy/sx) else 0
  means<-moments$center[predictors]/sx
  if(intercept)db<-max(db,sy*sum(abs(means))*dt)
  dr<-e*(1+sum(abs(theta)))^2+
    if(p)max(rowSums(abs(g)))*p*dt^2 else 0
  da<-norma^2*p*e/(1-h)
  multiplier<-if(intercept)max(1,sum(abs(means)))^2 else 1
  normalized_variance<-fit$dispersion/sy^2
  dv<-multiplier*(da*normalized_variance+(norma+da+1/n)*dr/fit$df.residual)
  ratios<-if(intercept)c(1,1/sx) else 1/sx
  dcov<-dv*sy^2*ratios^2
  variances<-fit$se^2
  dse<-max(c(0,ifelse(variances>dcov,
    dcov/(sqrt(variances)+sqrt(pmax(0,variances-dcov))),sqrt(dcov))))
  list(coef=db,se=dse,deviance=dr*sy^2)
}
