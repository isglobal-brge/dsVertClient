# Rscript tests/nonlinear-profile.R FAMILY N OUT P OWNERS [uncentred|private]
# Timings are inclusive: do not add nested relay, native and proposal totals.
# DSVERT_PROFILE_SCRIPT can select another benchmark with the same OUT argument,
# including tests/catalogue-row3-continue.R for the bounded large logistic fit.
a<-commandArgs(TRUE);root<-a[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE)
library(dsVert);library(dsVertClient)
log<-file(file.path(root,'timing.csv'),'wt')
writeLines('category,action,seconds',log)
record<-function(category,action,seconds) {
  writeLines(paste(category,action,format(seconds,digits=12),sep=','),log);flush(log)
}
restore<-list()
wrap<-function(package,name,category,key=function(a)'all') {
  ns<-asNamespace(package);original<-get(name,ns)
  replacement<-function(...) {
    a<-list(...);started<-proc.time()[3]
    on.exit(record(category,key(a),proc.time()[3]-started))
    original(...)
  }
  unlockBinding(name,ns);assign(name,replacement,ns);lockBinding(name,ns)
  restore[[length(restore)+1L]]<<-list(ns=ns,name=name,value=original)
}
wrap('dsVert','.callMpcTool','native',function(a)paste(a[[1]],a[[2]]$Action,sep='/'))
wrap('dsVertClient','.vert_model_call','relay',function(a)as.character(a[[4]]))
wrap('dsVert','.model_series3_propose','proposal',function(a)as.character(a[[2]]))
wrap('dsVert','.model_series3_verify','verify',function(a)as.character(a[[3]]))
wrap('dsVert','.model_series3_factors','factors')
wrap('dsVertClient','.vert_score_pass','pass',function(a)as.character(a[[3]]))
Rprof(file.path(root,'Rprof.out'),interval=.02)
tryCatch(source(Sys.getenv('DSVERT_PROFILE_SCRIPT','tests/nonlinear-speed.R'),local=globalenv()),finally={
  Rprof(NULL);close(log)
  for(z in rev(restore)) {
    unlockBinding(z$name,z$ns);assign(z$name,z$value,z$ns);lockBinding(z$name,z$ns)
  }
  profile<-summaryRprof(file.path(root,'Rprof.out'))
  saveRDS(profile,file.path(root,'profile.rds'))
  write.csv(profile$by.self,file.path(root,'profile-self.csv'))
  write.csv(profile$by.total,file.path(root,'profile-total.csv'))
})
