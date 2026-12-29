# Independent service roots around real DSLite connections and native workers.
step1_fixture <- function(parts, root) {
  library(DSI);library(DSLite);library(dsVertClient)
  roots<-setNames(file.path(root,names(parts)),names(parts))
  keys<-vapply(roots,function(path)withr::with_envvar(c(DSVERT_STATE_DIR=path),
    dsVert:::.callMpcTool("service-key",list(root=path))$key),character(1))
  policy<-new.env();policy$trusted<-setNames(lapply(names(parts),function(s)
    unname(keys[setdiff(names(parts),s)])),names(parts))
  config<-DSLite::defaultDSConfiguration(include="dsVert");config$options<-list()
  server<-DSLite::newDSLiteServer(tables=parts,config=config,strict=TRUE)
  assign("step1_server",server,envir=.GlobalEnv)
  builder<-DSI::newDSLoginBuilder()
  for(s in names(parts))builder$append(server=s,url="step1_server",table=s,driver="DSLiteDriver")
  conns<-DSI::datashield.login(builder$build(),assign=TRUE,symbol="D")
  aggregate<-DSI::dsAggregate;assign_expr<-DSI::dsAssignExpr;fetch<-DSI::dsFetch
  metrics<-new.env();metrics$bytes<-0;metrics$calls<-0
  metrics$request_bytes<-0;metrics$reply_bytes<-0
  scope<-globalenv()
  site<-function(conn)names(conns)[vapply(conns,identical,logical(1),y=conn)]
  invoke<-function(conn,expr,f,...) {
    s<-site(conn);metrics$calls<-metrics$calls+1
    metrics$bytes<-metrics$bytes+length(serialize(expr,NULL))
    metrics$request_bytes<-metrics$request_bytes+length(serialize(expr,NULL))
    started<-proc.time()[3]
    out<-withr::with_envvar(c(DSVERT_STATE_DIR=roots[[s]]),withr::with_options(
      list(dsvert.trusted=policy$trusted[[s]]),f(conn,expr,...)))
    if(is.function(metrics$observe))metrics$observe("request",length(serialize(expr,NULL)),proc.time()[3]-started,expr)
    out
  }
  testthat::local_mocked_bindings(
    dsFetch=function(res) {
      started<-proc.time()[3]
      out<-fetch(res);size<-length(serialize(out,NULL));metrics$bytes<-metrics$bytes+size
      metrics$reply_bytes<-metrics$reply_bytes+size
      if(is.function(metrics$observe))metrics$observe("reply",size,proc.time()[3]-started,NULL)
      out
    },
    dsAggregate=function(conn,expr,async=TRUE)invoke(conn,expr,aggregate,async=async),
    dsAssignExpr=function(conn,symbol,expr,async=TRUE) {
      s<-site(conn)
      metrics$calls<-metrics$calls+1;metrics$bytes<-metrics$bytes+length(serialize(expr,NULL))
      metrics$request_bytes<-metrics$request_bytes+length(serialize(expr,NULL))
      withr::with_envvar(c(DSVERT_STATE_DIR=roots[[s]]),withr::with_options(
        list(dsvert.trusted=policy$trusted[[s]]),assign_expr(conn,symbol,expr,async=async)))
    },.package="DSI",.env=scope)
  list(conns=conns,server=server,roots=roots,keys=keys,metrics=metrics,policy=policy,
    cleanup=function() { DSI::datashield.logout(conns);withr::deferred_run(scope) })
}
