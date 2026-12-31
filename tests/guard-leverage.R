# Influence guard, layer one, on installed packages with DSLite and native workers.
#   Rscript tests/guard-leverage.R OWNERS OUTPUT_DIRECTORY      (OWNERS: 2 or 3)
# An ordinary fit passes and matches R. A column that isolates one person (one
# large value with noise elsewhere, or a real column plus one person below lm()'s
# aliasing tolerance) is refused at the plan, before any cross sum of the fit,
# on the joint path (a subset) and on the complete one.
args<-commandArgs(TRUE);owners<-as.integer(args[1]);root<-args[2]
stopifnot(owners%in%2:3);dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261231+owners);n<-200L;start<-proc.time()[3]
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),x3=rnorm(n),x4=rnorm(n))
d$y<-1+.5*d$x1-.3*d$x2+.2*d$x3+.1*d$x4+rnorm(n)
d$spike<-rnorm(n);d$spike[17]<-1e4
d$near<-d$x3;d$near[17]<-d$x3[17]+1e-9
parts<-list(A=c('id','y','x1','x2'),B=c('id','x3','spike','near'))
if(owners==3L)parts$C<-c('id','x4')
f<-step1_fixture(lapply(parts,function(v)d[sample.int(n),v]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
actions<-character();original<-dsVertClient:::.vert_model_call
testthat::local_mocked_bindings(.vert_model_call=function(conns,data,model,action,...) {
  actions<<-c(actions,action);original(conns,data,model,action,...)
},.package='dsVertClient',.env=globalenv())
tight<-glm.control(epsilon=1e-15,maxit=200);errors<-c()
form<-if(owners==3L)y~x1+x2+x3+x4 else y~x1+x2+x3
fit<-ds.vert.glm(form,'D',datasources=f$conns);ref<-glm(form,gaussian,d,control=tight)
errors['coef']<-max(abs(coef(fit)-coef(ref)));errors['se']<-max(abs(fit$se-sqrt(diag(vcov(ref)))))
# Two owners take the complete path through the staged producer (as GEE and lmer do).
complete<-function(formula,subset)if(owners==2L)dsVertClient:::.vert_protected_moments(formula,'D',f$conns,joint=FALSE) else
  ds.vert.glm(formula,'D',datasources=f$conns)
# Every cross job leaves a line in the servers' verification audit logs.
audited<-function()sum(vapply(list.files(root,pattern='cross-incidents',recursive=TRUE,full.names=TRUE),
  function(path)length(readLines(path)),integer(1)))
refused<-function(formula,subset,pattern,fit=function(formula,subset)ds.vert.glm(formula,'D',subset=subset,datasources=f$conns)) {
  actions<<-character();before<-audited()
  message<-tryCatch({fit(formula,subset);''},error=conditionMessage)
  print(message)
  # The plan is the last model request before the refusal; only closing follows.
  last<-max(c(0L,which(actions=='plan')))
  after<-setdiff(unique(actions[seq_along(actions)>last]),'close')
  # Without a subset no admission runs either: no cross job at all.
  jobs<-is.null(subset)&&audited()>before
  as.numeric(!grepl(pattern,message,fixed=TRUE)||last==0L||length(after)>0L||jobs)
}
spiked<-update(form,.~.+spike);near<-update(form,.~.+near)
errors['joint_spike']<-refused(spiked,'x1> -3','Joint model refused: nfilter.subset leverage (fewer than nfilter.subset')
errors['joint_near']<-refused(near,'x1> -3','Joint model refused: nfilter.subset leverage (a column is almost')
errors['complete_spike']<-refused(spiked,NULL,'Joint model refused: nfilter.subset leverage (fewer than nfilter.subset',complete)
elapsed<-proc.time()[3]-start
result<-data.frame(case=paste(owners,'owners: leverage guard'),n=n,seconds=elapsed,calls=f$metrics$calls,t(errors))
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(all(errors<=1e-8));f$cleanup();cat('PASS: leverage guard,',owners,'owners\n')
