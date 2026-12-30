# People matching with three or more owners (PSImple, multi-owner specification draft 2, steps 13-17).
#   Rscript tests/multi-owner-matching.R OWNERS N OUTPUT_DIRECTORY [fit]
# Synthetic identifiers with partial and pairwise overlaps, unequal sizes and a missing identifier: every server
# must hold exactly the common people in the same order, the client only their number, and nothing the client
# relays may contain an identifier. With "fit", a Gaussian model over every owner's columns is compared with
# plain R, and a second alignment must reuse the sealed row orders. Writes result.csv with bytes, calls, seconds
# and the peak memory of every server's native worker and of the whole R process.
args<-commandArgs(TRUE);owners<-as.integer(args[1]);n<-as.integer(args[2]);root<-args[3];fit<-identical(args[4],'fit')
stopifnot(owners>=3L,n>=50L,n%%10L==0L)
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
library(DSI);library(DSLite);library(dsVertClient)
set.seed(20261230+n+owners)
sites<-LETTERS[seq_len(owners)]
universe<-sprintf('P%07d',sample.int(10*n,2*n))
common<-universe[seq_len(round(.6*n))]
pairs<-split(universe[round(.6*n)+seq_len(owners*round(.1*n))],rep(seq_len(owners),each=round(.1*n)))
own<-split(universe[round(.6*n)+owners*round(.1*n)+seq_len(owners*round(.2*n))],rep(seq_len(owners),each=round(.2*n)))
# Owner i holds n - i + 1 people: the largest declared number is n.
people<-lapply(seq_len(owners),function(i)c(common,pairs[[i]],pairs[[(i-2)%%owners+1]],own[[i]][seq_len(n-round(.8*n)-i+1)]))
x<-setNames(rnorm(length(universe)),universe);z<-setNames(rnorm(length(universe)),universe)
w<-setNames(rnorm(length(universe)),universe);v<-setNames(rnorm(length(universe)),universe)
y<-1+.5*x-.3*z+.2*w+.1*v+rnorm(length(universe))
names(y)<-universe
parts<-setNames(lapply(seq_len(owners),function(i) {
  id<-sample(people[[i]]);d<-data.frame(id=id,stringsAsFactors=FALSE)
  if(i==1L){d$y<-unname(y[id]);d$x1<-unname(x[id])}
  if(i==2L)d$x2<-unname(z[id]);if(i==3L)d$x3<-unname(w[id]);if(i==4L)d$x4<-unname(v[id])
  d
}),sites)
# One owner lacks the identifier of one common person: that person is not eligible there.
parts$B$id[parts$B$id==common[1]]<-NA
want<-setdiff(common,common[1])
roots<-setNames(file.path(root,sites),sites)
keys<-vapply(roots,function(path)withr::with_envvar(c(DSVERT_STATE_DIR=path),
  dsVert:::.callMpcTool("service-key",list(root=path))$key),character(1))
trusted<-setNames(lapply(sites,function(s)unname(keys[setdiff(sites,s)])),sites)
metrics<-new.env();metrics$bytes<-0;metrics$calls<-0;metrics$leak<-FALSE
probe<-c(sample(want,5),sample(unlist(pairs),5))
seen<-function(value) {
  text<-if(is.character(value))value else if(is.call(value))vapply(as.list(value)[-1],function(a)if(is.character(a))a[1] else "",character(1)) else
    as.character(unlist(value,use.names=FALSE))
  any(vapply(probe,function(p)any(grepl(p,text,fixed=TRUE)),logical(1)))
}
aggregate<-DSI::dsAggregate;assign_expr<-DSI::dsAssignExpr;fetch<-DSI::dsFetch
around<-function(conn,f)withr::with_envvar(c(DSVERT_STATE_DIR=roots[[conn@name]]),withr::with_options(
  list(dsvert.trusted=trusted[[conn@name]]),f))
testthat::local_mocked_bindings(
  dsFetch=function(res){out<-fetch(res);metrics$bytes<-metrics$bytes+length(serialize(out,NULL))
    if(seen(out))metrics$leak<-TRUE;out},
  dsAggregate=function(conn,expr,async=TRUE){metrics$calls<-metrics$calls+1;metrics$bytes<-metrics$bytes+length(serialize(expr,NULL))
    if(seen(expr))metrics$leak<-TRUE
    around(conn,aggregate(conn,expr,async=async))},
  dsAssignExpr=function(conn,symbol,expr,async=TRUE){metrics$calls<-metrics$calls+1;metrics$bytes<-metrics$bytes+length(serialize(expr,NULL))
    around(conn,assign_expr(conn,symbol,expr,async=async))},.package="DSI",.env=globalenv())
peak<-function(pid)tryCatch({s<-readLines(sprintf('/proc/%d/status',pid));as.numeric(sub('\\D+(\\d+).*','\\1',grep('^VmHWM',s,value=TRUE)))*1024},
  error=function(e)NA_real_)
cpu<-function(pid)tryCatch({st<-strsplit(sub('.*\\) ','',readLines(sprintf('/proc/%d/stat',pid),warn=FALSE)),' ')[[1]]
  sum(as.numeric(st[12:13]))/100},error=function(e)NA_real_)
workers<-function(){
  pids<-as.integer(basename(Sys.glob('/proc/[0-9]*')))
  pids[vapply(pids,function(p)tryCatch({st<-readLines(sprintf('/proc/%d/stat',p),warn=FALSE)
    parts<-strsplit(sub('.*\\) ','',st),' ')[[1]];as.integer(parts[2])==Sys.getpid()&&grepl('dsvert-mpc',readLines(sprintf('/proc/%d/cmdline',p),warn=FALSE)[1])},
    error=function(e)FALSE),logical(1))]
}
config<-DSLite::defaultDSConfiguration(include="dsVert");config$options<-list()
assign("psi_server",DSLite::newDSLiteServer(tables=parts,config=config,strict=TRUE),envir=.GlobalEnv)
builder<-DSI::newDSLoginBuilder()
for(s in sites)builder$append(server=s,url="psi_server",table=s,driver="DSLiteDriver")
conns<-DSI::datashield.login(builder$build(),assign=TRUE,symbol="D")
start<-proc.time()[3]
a<-ds.vert.align('D',id='id',datasources=conns)
seconds<-unname(proc.time()[3]-start);bytes<-metrics$bytes;calls<-metrics$calls
memory<-vapply(workers(),peak,numeric(1));engine<-vapply(workers(),cpu,numeric(1))
# Every server holds exactly the common people, in the same order.
server<-get("psi_server",envir=.GlobalEnv)
frames<-lapply(server$getSessionIds(),function(s)get("D_aligned",envir=server$getSession(s)))
orders<-lapply(frames,function(d)d$id)
stopifnot(a$n==length(want),!a$reused,!metrics$leak,
  all(vapply(orders,function(o)identical(o,orders[[1]]),logical(1))),setequal(orders[[1]],want),length(orders[[1]])==length(want))
# What the client keeps: the count and sealed parts that it cannot open.
stopifnot(identical(sort(names(a)),sort(c('version','data','id','keys','parts','n','newobj','reused'))),!seen(a$parts))
row<-data.frame(owners=owners,n=n,people=a$n,align_seconds=seconds,align_bytes=bytes,align_calls=calls,
  worker_peak_max=max(memory),worker_peak_sum=sum(memory),r_peak=peak(Sys.getpid()),engine_seconds=sum(engine),
  fit_error=NA,reuse_seconds=NA)
if(fit) {
  formula<-as.formula(paste('y~',paste0('x',seq_len(owners),collapse='+')))
  pooled<-data.frame(id=want,y=unname(y[want]),x1=unname(x[want]),x2=unname(z[want]),x3=unname(w[want]),x4=unname(v[want]))
  f<-ds.vert.glm(formula,'D',datasources=conns);ref<-glm(formula,gaussian,pooled)
  row$fit_error<-max(abs(coef(f)-coef(ref)),abs(f$se-sqrt(diag(vcov(ref)))))
  start<-proc.time()[3];again<-ds.vert.align('D',id='id',datasources=conns);row$reuse_seconds<-unname(proc.time()[3]-start)
  stopifnot(again$reused,again$n==a$n,row$fit_error<=1e-8)
}
DSI::datashield.logout(conns);withr::deferred_run(globalenv())
print(row);write.csv(row,file.path(root,'result.csv'),row.names=FALSE)
unlink(roots,recursive=TRUE);cat('PASS: multi-owner matching with',owners,'owners and',n,'people\n')
