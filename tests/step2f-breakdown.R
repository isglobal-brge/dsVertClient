# Reconcile a completed step2f-accounting.R two-owner binomial fixture.
# Usage: Rscript tests/step2f-breakdown.R CASE_DIRECTORY
# Vector bytes allocate occupied polynomial capacity by kind and keep padding
# separate. They are not observed per-vector packets when vectors share one.
args<-commandArgs(TRUE)
if(length(args)!=1L)stop("Supply one completed two-owner binomial case directory")
root<-normalizePath(args[1],mustWork=TRUE)
e<-read.csv(file.path(root,'events.csv'));f<-readRDS(file.path(root,'result.rds'))
r<-read.csv(file.path(root,'results.csv'))
if(nrow(r)!=1L||r$model!="binomial"||r$owners!=2L)
  stop("Vector accounting requires the balanced two-owner binomial fixture")
keys<-unique(e[e$type=='request'&e$operation=='begin',c('phase','pass','direction')])
e$job<-0L
for(i in seq_len(nrow(keys))) {
 k<-keys[i,];starts<-which(e$type=='request'&e$operation=='begin'&e$phase==k$phase&e$pass==k$pass&e$direction==k$direction)
 first<-min(starts);before<-which(e$type=='reply'&seq_len(nrow(e))<first)
 start<-if(length(before))max(before)+1L else 1L
 next_begin<-which(e$type=='request'&e$operation=='begin'&seq_len(nrow(e))>max(starts))
 limit<-if(length(next_begin))min(next_begin)-1L else nrow(e)
 ack<-which(e$type=='request'&e$operation==if(k$phase=='admission')'ack-counts-last' else 'ack-last')
 ack<-ack[ack>=first&ack<=limit];stopifnot(length(ack)>0)
 end<-min(which(e$type=='reply'&seq_len(nrow(e))>max(ack)))
 stopifnot(all(e$job[start:end]==0L));e$job[start:end]<-i
}
profiles<-unlist(f$profiles,recursive=FALSE)
stopifnot(length(profiles)==nrow(keys))
rows<-lapply(seq_along(profiles),function(i){
 p<-profiles[[i]];k<-keys[i,];v<-e[e$job==i,]
 lane_bytes<-if(is.null(p$polynomial_bytes))length(p$t)*206848 else sum(unlist(p$polynomial_bytes))
 stride<-max(1,p$packing);reply_groups<-if(isTRUE(p$direct))ceiling(p$outputs/stride)+1 else 1
 public<-lane_bytes;galois<-if(isTRUE(p$direct))0 else 168*lane_bytes
 main<-p$uploads*lane_bytes;check<-main
 reply_main<-reply_groups*lane_bytes;reply_check<-reply_main
 probe<-if(isTRUE(p$direct))2*lane_bytes else 0
 raw<-public+galois+main+check+reply_main+reply_check
 # Raw polynomial bytes count both legs. Every remaining byte is retained in
 # the measured residual (encoding/envelope, metadata and released scalars).
 data.frame(k,lanes=length(p$t),fraction=p$fraction,inputs=p$inputs,outputs=p$outputs,
  stride=p$packing,uploads=p$uploads,public_key_bytes=2*public,galois_key_bytes=2*galois,
  main_upload_bytes=2*main,check_upload_bytes=2*check,
  total_reply_bytes=2*(reply_main+reply_check)-2*probe,probe_reply_bytes=2*probe,
  framing_metadata_scalar_bytes=sum(v$bytes)-2*raw,dsi_bytes=sum(v$bytes),
  worker_seconds=sum(v$seconds[v$type=='worker']),translation_seconds=sum(v$seconds[v$type=='translation']),
  endpoint_other_seconds=sum(v$seconds[v$type%in%c('request','reply')])-sum(v$seconds[v$type%in%c('worker','translation')]))
})
out<-do.call(rbind,rows)
# Top-level requests (schema, agreement, local summaries, series etc.) occur
# outside a cross-sum direction and remain separately accounted.
v<-e[e$job==0,]
other<-out[1,,drop=FALSE];other[]<-0;other$phase<-'setup/series/close';other$pass<-0;other$direction<-0
other$framing_metadata_scalar_bytes<-other$dsi_bytes<-sum(v$bytes)
other$worker_seconds<-sum(v$seconds[v$type=='worker']);other$translation_seconds<-sum(v$seconds[v$type=='translation'])
other$endpoint_other_seconds<-sum(v$seconds[v$type%in%c('request','reply')])-sum(v$seconds[v$type%in%c('worker','translation')])
out<-rbind(out,other)
byte_columns<-c('public_key_bytes','galois_key_bytes','main_upload_bytes','check_upload_bytes','total_reply_bytes','probe_reply_bytes','framing_metadata_scalar_bytes')
stopifnot(sum(out$dsi_bytes)==r$bytes,all(abs(rowSums(out[byte_columns])-out$dsi_bytes)<.01))
write.csv(out,file.path(root,'breakdown.csv'),row.names=FALSE)
byphase<-aggregate(out[c(byte_columns,'dsi_bytes','worker_seconds','translation_seconds','endpoint_other_seconds')],list(phase=out$phase),sum)
write.csv(byphase,file.path(root,'breakdown-phase.csv'),row.names=FALSE)
client<-r$seconds-sum(e$seconds[e$type%in%c('request','reply')])
write.csv(data.frame(client_other_seconds=client,reconciled_seconds=client+sum(out$worker_seconds+out$translation_seconds+out$endpoint_other_seconds)),file.path(root,'time-reconciliation.csv'),row.names=FALSE)
print(byphase);cat('Client remainder',client,'seconds\n')
# Vector accounting for the frozen balanced numeric iterative fixture. Charge
# occupied coefficient capacity to its vector kind and unused capacity to
# padding; a ciphertext spanning two kinds is never counted twice.
vector_rows<-list()
for(i in seq_along(profiles)) {
 p<-profiles[[i]];k<-keys[i,];stride<-max(1,p$packing)
 lane_bytes<-if(is.null(p$polynomial_bytes))length(p$t)*206848 else sum(unlist(p$polynomial_bytes))
 kinds<-switch(k$phase,score={
  partner<-which(keys$phase=='score'&keys$pass==k$pass&keys$direction==1)
  rank<-profiles[[partner]]$inputs
  if(k$direction==1)c(mean=rank) else c(mean=rank,softplus=p$inputs-rank)
 },information={
  partner<-which(keys$phase=='information'&keys$pass==k$pass&keys$direction==1)
  rank<-profiles[[partner]]$inputs
  if(k$direction==1)c(information_basis=rank) else c(information_basis=rank,basis_times_local_column=p$inputs-rank)
 },base=setNames(p$inputs,if(k$direction==1)'response' else 'predictor'),
 admission=c(eligibility_counts_and_beta=p$inputs),c(other=p$inputs))
 used<-0
 for(kind in names(kinds)) {
  bytes<-2*lane_bytes*(r$n*kinds[kind]*stride/8192);used<-used+bytes
  vector_rows[[length(vector_rows)+1L]]<-data.frame(k,kind=kind,vectors=unname(kinds[kind]),
   main_bytes=unname(bytes),check_bytes=unname(bytes))
 }
 if(isTRUE(p$admission)) {
  bytes<-4*lane_bytes;used<-used+bytes
  vector_rows[[length(vector_rows)+1L]]<-data.frame(k,kind='native_admission_units',vectors=2,
   main_bytes=bytes,check_bytes=bytes)
 }
 padding<-2*lane_bytes*p$uploads-used
 stopifnot(padding>=-1e-5)
 vector_rows[[length(vector_rows)+1L]]<-data.frame(k,kind='unused_coefficient_capacity',vectors=0,
  main_bytes=padding,check_bytes=padding)
}
vectors<-do.call(rbind,vector_rows)
stopifnot(abs(sum(vectors$main_bytes)-sum(out$main_upload_bytes))<.01,
 abs(sum(vectors$check_bytes)-sum(out$check_upload_bytes))<.01)
write.csv(vectors,file.path(root,'vector-accounting.csv'),row.names=FALSE)
