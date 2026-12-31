# Benchmark-only bounded continuation. The caller supplies cache_root, d,
# owners, f, root and start. Save only completed, verified public results.
source('tests/row3-request.R',local=TRUE)
ns<-asNamespace('dsVertClient');dataset<-digest::digest(list(d,owners),algo='sha256')
files<-c(system.file('R/dsVert.rdb',package='dsVert'),system.file('R/dsVertClient.rdb',package='dsVertClient'),dsVert:::.findMpcBinary())
implementation<-digest::digest(vapply(files,function(path)digest::digest(file=path,algo='sha256'),character(1)))
binding<-list(dataset=dataset,implementation=implementation)
limit<-as.numeric(Sys.getenv('DSVERT_SEGMENT_SECONDS','400'));stopifnot(is.finite(limit),limit>0,limit<=600)
new_passes<-0L;pass_number<-0L;moment_number<-0L;records<-list();piece_records<-list();models<-list()
save_atomic<-function(value,path){saveRDS(value,paste0(path,'.tmp'));stopifnot(file.rename(paste0(path,'.tmp'),path))}
original_call<-ns$.vert_model_call
original_moments<-ns$.vert_protected_moments
original_pass<-ns$.vert_score_pass
original_piece<-ns$.vert_row3_information_piece
original_signature<-ns$.vert_score_signature
original_certificate<-ns$.vert_glm_certificate;certificate_number<-0L
segment_check<-function()if(proc.time()[3]-start>limit)
  stop(structure(list(message='Completed bounded benchmark segment',call=NULL),class=c('benchmark_checkpoint','error','condition')))
replay<-function(signature,path,compute) {
  signature<-row3_request(c(binding,signature))
  if(file.exists(path)) {
    old<-readRDS(path);if(!identical(signature,row3_request(old$signature)))stop('Checkpoint request or build changed')
    return(old$value)
  }
  value<-compute();save_atomic(list(signature=signature,value=value),path);value
}
testthat::local_mocked_bindings(.vert_glm_certificate=function(...) {
  args<-list(...);value<-do.call(original_certificate,args);certificate_number<<-certificate_number+1L
  saveRDS(list(arguments=args,certificate=value),file.path(root,sprintf('certificate-%03d.rds',certificate_number)))
  value
},.vert_score_signature=function(plan,coordinates,definitions,cohort,fraction) {
  # Synthetic continuation only: the exact dataset/build binding above
  # replaces random per-login revision labels. Production keeps those labels.
  plan$revisions<-NULL;plan$benchmark<-binding
  original_signature(plan,coordinates,definitions,cohort,fraction)
},.vert_model_call=function(conns,data,model,action,request=list(),number=0L,value=NULL) {
  if(!action%in%c('bands','series')||!is.null(value))return(original_call(conns,data,model,action,request,number,value))
  stopifnot(!is.null(models[[model]]))
  sig<-list(admission=models[[model]],action=action,request=request,sites=names(conns),data=data,number=number)
  replay(sig,file.path(cache_root,paste0('public-',digest::digest(c(binding,sig)),'.rds')),
    function()original_call(conns,data,model,action,request,number,value))
},.vert_protected_moments=function(...) {
  # A second model or a precision refinement can start after a long final
  # pass. Stop before its fresh admission, not only before its first score.
  segment_check()
  a<-list(...);nm<-names(a);if(is.null(nm))nm<-rep('',length(a))
  positional<-which(!nzchar(nm));nm[positional]<-setdiff(names(formals(original_moments)),nm[nzchar(nm)])[seq_along(positional)];names(a)<-nm
  a$datasources<-names(a$datasources)
  # Formula environments are invocation state, not part of a public request.
  # This includes the auxiliary outcome formula admitted by an IPW fit.
  for(j in seq_along(a))if(inherits(a[[j]],'formula'))a[[j]]<-paste(deparse(a[[j]]),collapse=' ')
  path<-file.path(cache_root,sprintf('moments-%03d.rds',moment_number+1L))
  if(file.exists(path)) {
    saved<-readRDS(path);old<-saved$signature
    request<-row3_request(c(binding,list(request=a)))
    expected<-row3_request(old[c('dataset','implementation','request')])
    if(!identical(request,expected)) {
      saveRDS(list(expected=expected,request=request),file.path(root,'admission-mismatch.rds'))
      stop('Checkpoint admission request changed before native calculation')
    }
    # Seed only the production cache of released moments after the full
    # dataset/build/request comparison. Fresh owner preparation and admission
    # still run, and its own exact plan signature decides whether reuse fits.
    if(exists('.vert_save_score_moments',ns,inherits=FALSE))ns$.vert_save_score_moments(saved$value)
  }
  value<-original_moments(...);moment_number<<-moment_number+1L
  sig<-list(number=moment_number,columns=value$columns,recipe=value$recipe$formula,request=a)
  # Explicitly compare data/build and the public design. Session names and
  # freshly random quantization shares are not reusable state.
  sig$recipe<-paste(deparse(sig$recipe),collapse=' ')
  models[[value$model]]<<-moment_number
  path<-file.path(cache_root,sprintf('moments-%03d.rds',moment_number))
  old<-replay(sig,path,function()value$moments)
  stopifnot(identical(old$n,value$moments$n));value$moments<-old;value
},.vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
  pass_number<<-pass_number+1L;t0<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls
  sig<-list(pass=pass_number,coefficients=coefficients,kind=kind,fraction=fraction,approximation=approximation,
    family=base$plan$family,moments=base$moments[c('n','mass','center','scatter')],columns=base$columns)
  path<-file.path(cache_root,sprintf('pass-%03d.rds',pass_number));cached<-file.exists(path)
  value<-replay(sig,path,function() {
    segment_check();message('Executing protected pass ',pass_number,' (',kind,').')
    value<-original_pass(base,coefficients,kind,data,conns,fraction,approximation);new_passes<<-new_passes+1L
    list(pass=value,seconds=proc.time()[3]-t0,bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls)
  })
  records[[length(records)+1L]]<<-data.frame(number=pass_number,kind=kind,cached=cached,seconds=value$seconds,bytes=value$bytes,calls=value$calls)
  write.csv(do.call(rbind,records),file.path(root,'completed-passes.csv'),row.names=FALSE);value$pass
},.vert_row3_information_piece=function(base,coefficients,data,conns,fraction,approximation,outputs,kind="information") {
  t0<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls
  sig<-list(pass=pass_number,coefficients=coefficients,fraction=fraction,approximation=approximation,outputs=outputs,kind=kind,
    moments=base$moments[c('n','mass','center','scatter')],columns=base$columns)
  path<-file.path(cache_root,paste0('piece-',digest::digest(c(binding,sig)),'.rds'))
  cached<-file.exists(path)
  z<-replay(sig,path,function(){segment_check();original_piece(base,coefficients,data,conns,fraction,approximation,outputs,kind)})
  piece_records[[length(piece_records)+1L]]<<-data.frame(pass=pass_number,kind=kind,outputs=length(outputs),cached=cached,
    seconds=proc.time()[3]-t0,bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls)
  write.csv(do.call(rbind,piece_records),file.path(root,'information-pieces.csv'),row.names=FALSE);z
},.package='dsVertClient',.env=globalenv())

stopifnot(identical(environment(ns$.vert_score_pass),globalenv()),grepl("Checkpoint request or build changed",paste(deparse(body(replay)),collapse=" "),fixed=TRUE))
