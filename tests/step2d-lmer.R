source("tests/step1-fixture.R")
k<-as.integer(Sys.getenv("DSVERT_TEST_OWNERS","3"))
set.seed(9164);n<-300L
D<-data.frame(id=seq_len(n),g=factor(rep(1:6,each=50)),x=rnorm(n),z=rnorm(n),w=rnorm(n))
D$y<-1+.5*D$x-.4*D$z+.2*D$w+rnorm(6,sd=.7)[D$g]+rnorm(n,sd=.6)
slopes<-Sys.getenv("DSVERT_TEST_SLOPE")=="1"
if(slopes)D$y<-D$y+rnorm(6,sd=.5)[D$g]*D$x
formula<-if(slopes)y~x+z+w+(1+x|g) else y~x+z+w+(1|g)
parts<-list(A=D[c("id","y","g","x")],B=D[c("id","z","w")])
if(k==3L){parts$B$w<-NULL;parts$C<-D[c("id","w")]}
f<-step1_fixture(parts,Sys.getenv("DSVERT_TEST_ROOT"))
alignment<-ds.vert.align("D",id="id",datasources=f$conns)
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
for(reml in c(TRUE,FALSE)) {
 fit<-ds.vert.lmer(formula,"D",REML=reml,datasources=f$conns)
 ref<-lme4::lmer(formula,data=D,REML=reml,
   control=lme4::lmerControl(optimizer=reference_optimizer,calc.derivs=FALSE))
 errors<-c(coefficients=max(abs(coef(fit)-lme4::fixef(ref))),se=max(abs(fit$se-sqrt(diag(as.matrix(vcov(ref)))))),
   likelihood=abs(as.numeric(logLik(fit))-as.numeric(logLik(ref))))
 print(errors)
 stopifnot(errors[1]<1e-8,errors[2]<1e-8,errors[3]<1e-8*max(1,abs(as.numeric(logLik(ref)))))
}
f$cleanup();cat("PASS: protected lmer ML/REML on",k,"owners\n")
