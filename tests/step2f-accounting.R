# Test-only metadata accounting. Never retain arguments, rows, keys or shares.
# Trace elapsed intervals, not inclusive Rprof samples. DSLite translation and
# worker calls do not overlap; the remainder is reported explicitly.
step2f_accounting <- function(fixture,root) {
  a<-new.env(parent=emptyenv());a$phase<-"base";a$pass<-0L;a$direction<-0L
  a$events<-list();a$runs<-list();a$vectors<-list();a$requests<-0L
  a$started<-proc.time()[3];a$checkpoint<-a$started
  record<-function(type,operation,seconds=0,bytes=0) {
    a$events[[length(a$events)+1L]]<-data.frame(phase=a$phase,pass=a$pass,direction=a$direction,
      type=type,operation=operation,seconds=unname(seconds),bytes=bytes)
  }
  a$record<-record
  # Trace code refers only to this test environment, never a package option.
  assign(".step2f_account",a,envir=.GlobalEnv)
  fixture$metrics$observe<-function(type,bytes,seconds,expr) {
    operation<-"fetch"
    if(is.call(expr))operation<-if(!is.null(as.list(expr)$action))as.character(as.list(expr)$action) else as.character(expr[[1]])
    if(is.character(expr)) {
      # DSI can turn a call into text before the fixture receives it. Extract
      # only a short action label; never retain an expression or payload.
      head<-substr(expr[1],1L,512L)
      action<-regmatches(head,regexec('action="([a-z-]+)"',head))[[1]]
      operation<-if(length(action)==2L)action[2] else sub('[^A-Za-z0-9_.].*$','',head)
    }
    record(type,operation,seconds,bytes)
    if(type=="request")a$requests<-a$requests+1L
    # Preserve metadata for a run stopped by the resource watchdog.
    now<-proc.time()[3]
    if(type=="reply"&&now-a$checkpoint>=30) {
      events<-do.call(rbind,a$events)
      write.csv(events,file.path(root,"events-partial.csv"),row.names=FALSE)
      write.csv(data.frame(seconds=unname(now-a$started),phase=a$phase,pass=a$pass,
        calls=a$requests,bytes=sum(events$bytes)),file.path(root,"progress.csv"),row.names=FALSE)
      a$checkpoint<-now
    }
  }
  ns<-asNamespace("dsVertClient")
  trace(".vert_score_pass",where=ns,print=FALSE,tracer=quote({
    .step2f_old_phase<-.GlobalEnv$.step2f_account$phase
    .GlobalEnv$.step2f_account$phase<-kind
    .GlobalEnv$.step2f_account$pass<-.GlobalEnv$.step2f_account$pass+1L
  }),exit=quote({.GlobalEnv$.step2f_account$phase<-.step2f_old_phase}))
  trace(".vert_joint_admission",where=ns,print=FALSE,tracer=quote({
    .step2f_old_phase<-.GlobalEnv$.step2f_account$phase
    .GlobalEnv$.step2f_account$phase<-"admission"
  }),exit=quote({.GlobalEnv$.step2f_account$phase<-.step2f_old_phase}))
  # A wrapper survives the function's own on.exit() replacement. A trace
  # exit hook would be cleared by its completion/incident cleanup handler.
  scope<-new.env(parent=emptyenv());cross_run<-get(".vert_cross_run",ns)
  testthat::local_mocked_bindings(.vert_cross_run=function(conns,data,model,plan,direction,fraction,admission=FALSE) {
    previous<-a$direction;a$direction<-direction;started<-proc.time()[3]
    on.exit({a$direction<-previous},add=TRUE)
    z<-cross_run(conns,data,model,plan,direction,fraction,admission)
    a$runs[[length(a$runs)+1L]]<-list(phase=a$phase,pass=a$pass,direction=direction,
      seconds=unname(proc.time()[3]-started),profile=z$profile,metrics=z$metrics,
      inputs=length(z$spec$Inputs),outputs=length(z$spec$Totals))
    z
  },.package="dsVertClient",.env=scope)
  bfgs<-get(".vert_bfgs",ns)
  diagnostics<-file.path(root,"score-diagnostics.csv")
  testthat::local_mocked_bindings(.vert_bfgs=function(evaluate,...) {
    tracked<-function(beta) {
      z<-evaluate(beta)
      write.table(data.frame(gradient_norm=sqrt(sum(z$gradient^2)),error_norm=sqrt(sum(z$error[-1]^2)),
        accurate=isTRUE(z$accurate)),diagnostics,sep=",",row.names=FALSE,
        col.names=!file.exists(diagnostics),append=file.exists(diagnostics))
      z
    }
    bfgs(tracked,...)
  },.package="dsVertClient",.env=scope)
  trace(".callMpcTool",where=asNamespace("dsVert"),print=FALSE,tracer=quote({
    .step2f_started<-proc.time()[3]
  }),exit=quote({
    .GlobalEnv$.step2f_account$record("worker",if(command%in%c("cross","chain"))input_data$Action else command,
      proc.time()[3]-.step2f_started)
  }))
  trace(".model_product_spec",where=asNamespace("dsVert"),print=FALSE,exit=quote({
    .step2f_a<-.GlobalEnv$.step2f_account
    if(state$site==names(state$plan$keys)[direction]) {
      .step2f_kinds<-vapply(inputs,function(id) {
        p<-state$products[[id]]
        if(is.null(p))"column/product" else paste(p$fun,length(p$indices),sep=":columns=")
      },character(1))
      .step2f_a$vectors[[length(.step2f_a$vectors)+1L]]<-list(phase=.step2f_a$phase,pass=.step2f_a$pass,
        direction=direction,kinds=table(.step2f_kinds),rows=state$n)
    }
  }))
  private<-fixture$server$.__enclos_env__$private
  translate<-private$.as.language
  unlockBinding(".as.language",private)
  private$.as.language<-function(...) {
    started<-proc.time()[3];on.exit(record("translation","strict",proc.time()[3]-started))
    translate(...)
  }
  lockBinding(".as.language",private)
  a$finish<-function(seconds) {
    events<-do.call(rbind,a$events)
    write.csv(events,file.path(root,"events.csv"),row.names=FALSE)
    saveRDS(a$runs,file.path(root,"runs.rds"));saveRDS(a$vectors,file.path(root,"vectors.rds"))
    write.csv(data.frame(fit_seconds=seconds,worker_seconds=sum(events$seconds[events$type=="worker"]),
      translation_seconds=sum(events$seconds[events$type=="translation"]),
      other_seconds=seconds-sum(events$seconds[events$type%in%c("worker","translation")]),
      request_bytes=sum(events$bytes[events$type=="request"]),reply_bytes=sum(events$bytes[events$type=="reply"]),
      calls=a$requests),file.path(root,"accounting.csv"),row.names=FALSE)
    for(name in c(".vert_score_pass",".vert_joint_admission"))untrace(name,where=ns)
    for(name in c(".callMpcTool",".model_product_spec"))untrace(name,where=asNamespace("dsVert"))
    unlockBinding(".as.language",private);private$.as.language<-translate;lockBinding(".as.language",private)
    withr::deferred_run(scope)
    fixture$metrics$observe<-NULL
    rm(".step2f_account",envir=.GlobalEnv)
  }
  a
}
