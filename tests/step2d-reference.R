# lme4's default objective stopping can leave covariance errors above 1e-8.
# Refine its own sparse likelihood with an independent five-point numerical
# derivative; this reference never uses protected moments or their optimizer.
reference_optimizer<-function(fn,par,lower,control,...) {
  gr<-function(p)vapply(seq_along(p),function(i) {
    h<-.003*max(1,abs(p[i]));a<-b<-c<-d<-p
    a[i]<-a[i]+2*h;b[i]<-b[i]+h;c[i]<-c[i]-h;d[i]<-d[i]-2*h
    (-fn(a)+8*fn(b)-8*fn(c)+fn(d))/(12*h)
  },numeric(1))
  z<-nlminb(par,fn,gradient=gr,lower=lower,
    control=list(rel.tol=1e-14,x.tol=1e-14,iter.max=1000,eval.max=10000))
  p<-z$par
  for(k in 1:15) {
    g<-gr(p);h<-.003*pmax(1,abs(p))
    H<-vapply(seq_along(p),function(i) {
      a<-b<-p;a[i]<-a[i]+h[i];b[i]<-b[i]-h[i];(gr(a)-gr(b))/(2*h[i])
    },numeric(length(p)))
    delta<-solve((H+t(H))/2,g);p<-pmax(lower,p-delta)
    if(max(abs(delta))<1e-11)break
  }
  list(par=p,fval=fn(p),conv=0L,message="Five-point numerical score refinement")
}

# At large n, finite differences of lme4's large likelihood lose enough
# precision to move an SE by more than 1e-8. For random intercepts, use an
# independent row-whitening QR score, then evaluate lme4 at its root. This
# reference takes only the synthetic plaintext data, never protected moments.
reference_intercept<-function(formula,data,REML=TRUE) {
 fixed<-reformulas::nobars(formula);frame<-model.frame(fixed,data)
 X<-model.matrix(fixed,frame);y<-model.response(frame)
 bars<-reformulas::findbars(formula);g<-as.integer(factor(eval(bars[[1]][[3]],data)))
 n<-length(y);p<-ncol(X);sizes<-tabulate(g);sx<-rowsum(X,g);sy<-drop(rowsum(y,g));df<-n-if(REML)p else 0
 score<-function(v) {
  h<-1+v*sizes;adjust<-(1-1/sqrt(h))/sizes
  tx<-X-sx[g,,drop=FALSE]*adjust[g];ty<-y-sy[g]*adjust[g]
  fit<-lm.fit(tx,ty);sigma2<-sum(fit$residuals^2)/df
  inverse<-chol2inv(qr.R(fit$qr));inverse[fit$qr$pivot,fit$qr$pivot]<-inverse
  r<-sy-drop(sx%*%fit$coefficients)
  correction<-r*r/sigma2
  if(REML)correction<-correction+rowSums((sx%*%inverse)*sx)
  sum(sizes/h-correction/h^2)
 }
 v<-0
 if(score(0)<0){hi<-1;while(score(hi)<0)hi<-hi*4;v<-uniroot(score,c(0,hi),tol=1e-11,check.conv=TRUE)$root}
 optimizer<-function(fn,par,lower,control,...)list(par=sqrt(v),fval=fn(sqrt(v)),conv=0L,message='Plain-row QR likelihood score')
 lme4::lmer(formula,data,REML=REML,control=lme4::lmerControl(optimizer=optimizer,calc.derivs=FALSE))
}
