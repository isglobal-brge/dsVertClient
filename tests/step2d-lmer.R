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
source("tests/step2d-reference.R")
for(reml in c(TRUE,FALSE)) {
 fit<-ds.vert.lmer(formula,"D",REML=reml,datasources=f$conns)
 ref<-if(!slopes)reference_intercept(formula,D,REML=reml) else lme4::lmer(formula,data=D,REML=reml,
   control=lme4::lmerControl(optimizer=reference_optimizer,calc.derivs=FALSE))
 errors<-c(coefficients=max(abs(coef(fit)-lme4::fixef(ref))),se=max(abs(fit$se-sqrt(diag(as.matrix(vcov(ref)))))),
   likelihood=abs(as.numeric(logLik(fit))-as.numeric(logLik(ref))))
 print(c(errors,bound_coefficients=fit$coef.error,bound_se=fit$se.error,bound_loglik=fit$logLik.error))
 stopifnot(errors[1]<1e-8,errors[2]<1e-8,errors[3]<1e-8*max(1,abs(as.numeric(logLik(ref)))))
}
f$cleanup();cat("PASS: protected lmer ML/REML on",k,"owners\n")
