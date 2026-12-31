# Perturbation certificate in scaled centered coordinates. Producer error,
# forming the equations, inverse residual, solve residual and the affine
# intercept are charged separately. The producer states its arithmetic scope.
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
  eps<-.Machine$double.eps
  z<-moments$scatter[predictors,response]/(sx*sy)
  if(!intercept)z<-z+n*moments$center[predictors]*moments$center[response]/(sx*sy)
  e<-e+8*eps*max(c(abs(g),abs(z),n))
  residual<-max(c(0,rowSums(abs(diag(p)-g%*%a))))+2*(p+1)*eps*max(c(0,rowSums(abs(g)%*%abs(a))))
  if(!is.finite(residual)||residual>=1)return(list(coef=Inf,se=Inf,deviance=Inf))
  norma<-norma/(1-residual);h<-norma*p*e
  if(h>=1)return(list(coef=Inf,se=Inf,deviance=Inf))
  solve_error<-max(c(0,abs(drop(g%*%theta)-z)+2*(p+1)*eps*(drop(abs(g)%*%abs(theta))+abs(z))))
  dt<-norma*(e*(1+sum(abs(theta)))+solve_error)/(1-h)
  db<-if(p)max(dt*sy/sx) else 0
  means<-moments$center[predictors]/sx
  ce<-attr(moments,"center.error")
  mean_error<-if(is.null(ce))0 else ce[[response]]+sum(abs(fit$coefficients[predictors])*ce[predictors])+sum(ce[predictors]*dt*sy/sx)
  if(intercept)db<-max(db,sy*sum(abs(means))*dt+mean_error)
  db<-db+8*(p+2)*eps*max(abs(fit$coefficients))
  dr<-e*(1+sum(abs(theta)))^2+
    if(p)max(rowSums(abs(g)))*p*dt^2 else 0
  dr<-dr+16*(p+2)*eps*n*(1+sum(abs(theta)))^2
  da<-norma^2*p*e/(1-h)+norma*residual
  multiplier<-if(intercept)max(1,sum(abs(means)))^2 else 1
  normalized_variance<-fit$dispersion/sy^2
  dv<-multiplier*(da*normalized_variance+(norma+da+1/n)*dr/fit$df.residual)
  ratios<-if(intercept)c(1,1/sx) else 1/sx
  dcov<-dv*sy^2*ratios^2+32*(p+2)*eps*diag(fit$covariance)
  variances<-fit$se^2
  dse<-max(c(0,ifelse(variances>dcov,
    dcov/(sqrt(variances)+sqrt(pmax(0,variances-dcov))),sqrt(dcov))))
  list(coef=db,se=dse,deviance=dr*sy^2)
}
