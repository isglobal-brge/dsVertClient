# Complete byte/time reconciliation for a two-owner protected-row fit.
args<-commandArgs(TRUE);stopifnot(length(args)==1L)
root<-normalizePath(args[1],mustWork=TRUE)
e<-read.csv(file.path(root,"events.csv"));result<-read.csv(file.path(root,"results.csv"))
f<-readRDS(file.path(root,"result.rds"));runs<-readRDS(file.path(root,"runs.rds"))
stopifnot(result$model=="binomial",result$owners==2L)
bytes<-c("public_key_bytes","galois_key_bytes","main_upload_bytes","check_upload_bytes","total_reply_bytes","probe_reply_bytes")
phases<-c("admission","base","score","gradient","objective","information","setup/series/close")
out<-data.frame(phase=phases)
for(name in c(bytes,"framing_metadata_scalar_bytes","dsi_bytes","worker_seconds","translation_seconds","endpoint_other_seconds"))out[[name]]<-0
add<-function(phase,values){i<-match(phase,phases);for(name in names(values))out[i,name]<<-out[i,name]+values[[name]]}
for(run in runs) {
 p<-run$profile
 lane<-if(is.null(p$polynomial_bytes))length(p$t)*206848 else sum(unlist(p$polynomial_bytes))
 groups<-if(isTRUE(p$direct))ceiling(p$outputs/max(1,p$packing))+1 else 1
 add(run$phase,list(public_key_bytes=2*lane,galois_key_bytes=if(isTRUE(p$direct))0 else 336*lane,
  main_upload_bytes=2*p$uploads*lane,check_upload_bytes=2*p$uploads*lane,
  total_reply_bytes=4*groups*lane-if(isTRUE(p$direct))4*lane else 0,
  probe_reply_bytes=if(isTRUE(p$direct))4*lane else 0))
}
pass_phases<-unique(e[e$type=="request"&e$operation=="row-begin",c("pass","phase")])
row_profiles<-Filter(function(x)length(x)>0L&&identical(x[[1L]]$producer,"protected-row"),f$profiles)
stopifnot(nrow(pass_phases)==length(row_profiles))
for(i in seq_len(nrow(pass_phases))) {
 p<-row_profiles[[i]][[1L]]
 stopifnot(identical(p$producer,"protected-row"),length(p$row_wire)>0)
 add(pass_phases$phase[i],p$row_wire)
}
e$phase[e$phase=="base"&e$direction==0]<-"setup/series/close"
for(phase in phases) {
 v<-e[e$phase==phase,]
 add(phase,list(dsi_bytes=sum(v$bytes),worker_seconds=sum(v$seconds[v$type=="worker"]),
  translation_seconds=sum(v$seconds[v$type=="translation"]),
  endpoint_other_seconds=sum(v$seconds[v$type%in%c("request","reply")])-sum(v$seconds[v$type%in%c("worker","translation")])))
}
out$framing_metadata_scalar_bytes<-out$dsi_bytes-rowSums(out[bytes])
client<-result$seconds-sum(e$seconds[e$type%in%c("request","reply")])
stopifnot(sum(out$dsi_bytes)==result$bytes,all(out$framing_metadata_scalar_bytes>=0),
 abs(client+sum(out$worker_seconds+out$translation_seconds+out$endpoint_other_seconds)-result$seconds)<1e-6)
write.csv(out,file.path(root,"breakdown-phase.csv"),row.names=FALSE)
write.csv(data.frame(client_other_seconds=client,reconciled_seconds=result$seconds),file.path(root,"time-reconciliation.csv"),row.names=FALSE)
print(out);cat("Client remainder",client,"seconds\n")
