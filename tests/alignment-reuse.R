# Alignment reuse across fits. Rscript tests/alignment-reuse.R OWNERS N OUTPUT_DIRECTORY [consecutive]
# Two consecutive fits in one login, a third after a new login, then an identifier changed at one owner
# (and, with three owners, another roster): the first and the last two must match people, the others reuse.
# With "consecutive", only the two consecutive fits run (large-n timing).
args<-commandArgs(TRUE);owners<-as.integer(args[1]);n<-as.integer(args[2]);root<-args[3]
consecutive<-identical(args[4],'consecutive')
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
library(DSI);library(DSLite);library(dsVertClient)
set.seed(20261231+n+owners)
sites<-LETTERS[seq_len(owners)]
d<-data.frame(id=seq_len(n),x1=rnorm(n),x2=rnorm(n),x3=rnorm(n));d$y<-1+.5*d$x1-.3*d$x2+.2*d$x3+rnorm(n)
columns<-if(owners==2L)list(A=c('id','y','x1'),B=c('id','x2','x3')) else list(A=c('id','y','x1'),B=c('id','x2'),C=c('id','x3'))
parts<-lapply(columns,function(v)d[sample.int(n),v])
# Service roots outlive each login, as on real servers; connections are found by name after a new login.
roots<-setNames(file.path(root,sites),sites)
keys<-vapply(roots,function(path)withr::with_envvar(c(DSVERT_STATE_DIR=path),
  dsVert:::.callMpcTool("service-key",list(root=path))$key),character(1))
trusted<-setNames(lapply(sites,function(s)unname(keys[setdiff(sites,s)])),sites)
metrics<-new.env();metrics$bytes<-0;metrics$calls<-0
aggregate<-DSI::dsAggregate;assign_expr<-DSI::dsAssignExpr;fetch<-DSI::dsFetch
around<-function(conn,f)withr::with_envvar(c(DSVERT_STATE_DIR=roots[[conn@name]]),withr::with_options(
  list(dsvert.trusted=trusted[[conn@name]]),f))
testthat::local_mocked_bindings(
  dsFetch=function(res){out<-fetch(res);metrics$bytes<-metrics$bytes+length(serialize(out,NULL));out},
  dsAggregate=function(conn,expr,async=TRUE){metrics$calls<-metrics$calls+1;metrics$bytes<-metrics$bytes+length(serialize(expr,NULL))
    around(conn,aggregate(conn,expr,async=async))},
  dsAssignExpr=function(conn,symbol,expr,async=TRUE){metrics$calls<-metrics$calls+1;metrics$bytes<-metrics$bytes+length(serialize(expr,NULL))
    around(conn,assign_expr(conn,symbol,expr,async=async))},.package="DSI",.env=globalenv())
login<-function(tables) {
  config<-DSLite::defaultDSConfiguration(include="dsVert");config$options<-list()
  assign("reuse_server",DSLite::newDSLiteServer(tables=tables,config=config,strict=TRUE),envir=.GlobalEnv)
  builder<-DSI::newDSLoginBuilder()
  for(s in names(tables))builder$append(server=s,url="reuse_server",table=s,driver="DSLiteDriver")
  DSI::datashield.login(builder$build(),assign=TRUE,symbol="D")
}
rows<-list();errors<-c()
step<-function(label,conns,formula,pooled) {
  bytes<-metrics$bytes;calls<-metrics$calls;start<-proc.time()[3]
  a<-ds.vert.align('D',id='id',datasources=conns);aligned<-proc.time()[3]
  align<-c(seconds=unname(aligned-start),bytes=metrics$bytes-bytes,calls=metrics$calls-calls)
  fit<-ds.vert.glm(formula,'D',datasources=conns)
  ref<-glm(formula,gaussian,pooled)
  errors[paste0(label,'_coef')]<<-max(abs(coef(fit)-coef(ref)))
  errors[paste0(label,'_se')]<<-max(abs(fit$se-sqrt(diag(vcov(ref)))))
  rows[[label]]<<-data.frame(owners=owners,n=n,step=label,people=a$n,reused=a$reused,align_seconds=align[['seconds']],
    align_bytes=align[['bytes']],align_calls=align[['calls']],fit_seconds=unname(proc.time()[3]-aligned),
    total_seconds=unname(proc.time()[3]-start))
  a
}
conns<-login(parts)
first<-step('first',conns,y~x1+x2,d)
second<-step('second',conns,y~x1+x2+x3,d)
if(!consecutive) {
DSI::datashield.logout(conns);conns<-login(parts)
third<-step('new-login',conns,y~x1+x3,d)
# A new identifier at B: that person no longer matches, so B's sealed row order is refused.
changed<-parts;changed$B$id[changed$B$id==7L]<-n+7L
DSI::datashield.logout(conns);conns<-login(changed)
revised<-step('changed-id',conns,y~x1+x2,d[d$id!=7L,])
if(owners>2L)roster<-step('other-roster',conns[c('A','B')],y~x1+x2,d[d$id!=7L,])
}
DSI::datashield.logout(conns);withr::deferred_run(globalenv())
result<-do.call(rbind,rows);print(result);print(errors)
write.csv(result,file.path(root,'result.csv'),row.names=FALSE)
expected<-c(first=FALSE,second=TRUE,`new-login`=TRUE,`changed-id`=FALSE,`other-roster`=FALSE)[result$step]
stopifnot(identical(unname(result$reused),unname(expected)),all(errors<=1e-8),consecutive||result$people[result$step=='changed-id']==n-1L,
  all(result$align_seconds[result$reused]<result$align_seconds[result$step=='first']))
unlink(roots,recursive=TRUE);cat('PASS: alignment reuse with',owners,'owners\n')
