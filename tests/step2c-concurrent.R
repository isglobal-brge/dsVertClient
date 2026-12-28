# Run two copies against the same service roots, with separate DSLite sessions.
source('tests/step1-fixture.R')
args<-commandArgs(TRUE);root<-args[1];analyst<-args[2]
set.seed(20261229);n<-80L
x<-rnorm(n);z<-rnorm(n);y<-.4+.3*x-.2*z+rnorm(n)
d<-data.frame(id=seq_len(n),x=x,z=z,y=y)
f<-step1_fixture(list(A=d[c('id','y','x')],B=d[c('id','z')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
fit<-ds.vert.glm(y~x+z,'D',datasources=f$conns)
ref<-glm(y~x+z,data=d)
errors<-c(coef=max(abs(coef(fit)-coef(ref))),se=max(abs(fit$se-sqrt(diag(vcov(ref))))),deviance=abs(fit$deviance-deviance(ref)))
stopifnot(errors['coef']<1e-8,errors['se']<1e-8,errors['deviance']<1e-8*deviance(ref))
print(errors);saveRDS(list(errors=errors,coefficients=coef(fit)),file.path(root,paste0('analyst-',analyst,'.rds')))
f$cleanup();cat('PASS: independent analyst',analyst,'on shared service roots\n')
