# Reuse after a Gaussian fit on uncentred columns: correlation, PCA, ridge and
# lasso use the fit's released moments, which are in original units, carry
# their error bounds and equal a fresh computation at the same precision.
# DSVERT_TEST_OWNERS=3 runs the same checks on three owners.
source('tests/step1-fixture.R')
owners<-as.integer(Sys.getenv('DSVERT_TEST_OWNERS','2'))
# Values on a 1/64 grid with n = 256 make R's pooled means and centred cross
# products exact, so the released bounds are checked against exact moments.
set.seed(431);n<-256L;grid<-function(x)round(x*64)/64
d<-data.frame(id=seq_len(n),age=grid(50+10*rnorm(n)),chol=grid(200+40*rnorm(n)),crp=grid(3+2*rnorm(n)),bmi=grid(27+4*rnorm(n)))
d$y<-grid(170+.2*(d$age-50)-.05*(d$chol-200)+d$crp+rnorm(n,sd=10))
parts<-if(owners==3L)list(A=d[c('id','y','age')],B=d[c('id','chol','bmi')],C=d[c('id','crp')]) else
 list(A=d[c('id','y','age','crp')],B=d[c('id','chol','bmi')])
f<-step1_fixture(parts,Sys.getenv('DSVERT_TEST_ROOT'))
invisible(ds.vert.align('D',id='id',datasources=f$conns))
v<-c('age','chol','crp');model<-y~age+chol+crp
fit<-ds.vert.glm(model,'D',datasources=f$conns);r<-glm(model,data=d)
stopifnot(max(abs(coef(fit)-coef(r)))<1e-8,max(abs(fit$se-sqrt(diag(vcov(r)))))<1e-8)

# The released moments are in original units and their bounds cover the
# exact pooled moments (|deviations| < 256 keeps every partial sum exact).
m<-fit$moments;X<-as.matrix(d[c('y',v)]);D<-sweep(X,2,colMeans(X))
stopifnot(max(abs(D))<256,max(abs(X))<512,is.null(attr(m,'coordinates')),identical(names(m$center),colnames(X)),
 all(abs(m$center-colMeans(X))<=attr(m,'center.error')),all(abs(m$scatter-crossprod(D))<=attr(m,'scatter.error')))

# Correlation, PCA, ridge and lasso need no protected work.
f$metrics$calls<-0
cr<-ds.vert.cor('D',v,datasources=f$conns)
complete<-ds.vert.cor('D',v,use='complete.obs',datasources=f$conns)
pc<-ds.vert.pca('D',v,datasources=f$conns);pr<-prcomp(d[v]);signs<-sign(colSums(pc$rotation*pr$rotation))
ridge<-ds.vert.ridge(fit,lambda=0);lasso<-ds.vert.lasso(fit,lambda=0)
print(c(calls=f$metrics$calls,cor=max(abs(cr-cor(d[v]))),pca=max(abs(pc$sdev-pr$sdev))))
stopifnot(isTRUE(attr(cr,'traffic')$cached),isTRUE(attr(complete,'traffic')$cached),isTRUE(pc$traffic$cached),
 isTRUE(ridge$traffic$cached),isTRUE(lasso$traffic$cached),identical(unclass(cr),unclass(complete)),
 max(abs(cr-cor(d[v])))<1e-8,max(abs(pc$sdev-pr$sdev))<1e-8,
 max(abs(sweep(pc$rotation,2,signs,`*`)-pr$rotation))<1e-8,
 max(abs(coef(ridge)[,1]-coef(r)))<1e-8,max(abs(coef(lasso)[,1]-coef(r)))<1e-8)

# A reuse is the fresh computation: the same coordinates and precision give
# identical values and error bounds.
moments<-dsVertClient:::.vert_protected_moments;cache<-get('.vert_gram_cache',asNamespace('dsVertClient'))
reused<-moments(~age+chol+crp,'D',f$conns,joint=FALSE,normalize='moments')$moments
kept<-as.list(cache);rm(list=ls(cache),envir=cache)
fresh<-moments(~age+chol+crp,'D',f$conns,joint=FALSE,normalize='moments',fraction=attr(m,'fraction'))$moments
for(k in names(kept))assign(k,kept[[k]],envir=cache)
same<-function(get)identical(unname(get(reused)),unname(get(fresh)))
stopifnot(isTRUE(attr(reused,'traffic')$cached),attr(fresh,'traffic')$inputs>0,attr(fresh,'fraction')==attr(m,'fraction'),
 same(function(z)z$n),same(function(z)z$center[v]),same(function(z)z$scatter[v,v]),
 same(function(z)attr(z,'center.error')[v]),same(function(z)attr(z,'scatter.error')[v,v]),
 same(function(z)attr(z,'raw.error')$second[v,v]),same(function(z)attr(z,'quantization')))

# Without an intercept the owners do not centre, so those moments are their
# own computation; the fit's moments stay cached for every later reuse.
zero<-ds.vert.glm(y~0+age+chol+crp,'D',datasources=f$conns);r0<-glm(y~0+age+chol+crp,data=d)
other<-ds.vert.cor('D',c('age','bmi'),datasources=f$conns)
again<-ds.vert.glm(model,'D',datasources=f$conns);pc_again<-ds.vert.pca('D',v,datasources=f$conns)
stopifnot(zero$traffic$inputs>0,max(abs(coef(zero)-coef(r0)))<1e-8,max(abs(zero$se-sqrt(diag(vcov(r0)))))<1e-8,
 attr(other,'traffic')$inputs>0,max(abs(other-cor(d[c('age','bmi')])))<1e-8,
 again$traffic$inputs==0,identical(coef(again),coef(fit)),isTRUE(pc_again$traffic$cached),identical(pc_again$sdev,pc$sdev))

# Moments in local coordinates, as GEE and lmer use them, are never served in
# place of original units, nor the reverse.
local<-moments(~age+chol+crp,'D',f$conns,joint=FALSE,normalize='all')$moments
local_again<-moments(~age+chol+crp,'D',f$conns,joint=FALSE,normalize='all')$moments
pc_after<-ds.vert.pca('D',v,datasources=f$conns)
stopifnot(attr(local,'traffic')$inputs>0,!is.null(attr(local,'coordinates')),isTRUE(attr(local_again,'traffic')$cached),
 identical(attr(local_again,'coordinates'),attr(local,'coordinates')),identical(local_again$scatter,local$scatter),
 isTRUE(pc_after$traffic$cached),identical(pc_after$sdev,pc$sdev))
f$cleanup()
cat('PASS: reuse after an uncentred Gaussian fit on',owners,'owners: original units, error bounds, identical to a fresh computation\n')
