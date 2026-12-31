# Run from the client repository, repeatedly, with the same cache and a new output directory:
# DSVERT_BENCH_CACHE=CACHE Rscript tests/catalogue-row3-continue.R binomial N OUT P
# Use an external process deadline and resource monitor for each invocation.
# Benchmark-only continuation: replay only exactly matching, already released
# pass totals. Each invocation repeats admission and starts the optimizer from
# its ordinary initial point. No pooled-R coefficient enters the optimizer.
# Stop starting new scores after 240 seconds: an accurate large score can
# exceed six minutes under contention, so it needs room inside an 840-second
# external deadline. A completed pass is still checked and saved in full.
# Already verified information batches keep their exact request binding. New
# batches use complete requests of at most 12 outputs in one middle-owner
# family, checkpointing only after each native request closes. Persist the
# subdivision and preserve any completed prefix from an earlier subdivision.
# Information requests may start through 420 seconds, leaving seven minutes
# before the external deadline. Objectives may start through 600 seconds.
source('tests/row3-piece-merge.R')
invocation_started<-proc.time()[3]
cache_root<-Sys.getenv('DSVERT_BENCH_CACHE');stopifnot(nzchar(cache_root),!nzchar(Sys.getenv('DSVERT_START_NEAR')))
if(file.exists(file.path(cache_root,'PAUSE')))stop('Benchmark paused before starting a new native segment')
dir.create(cache_root,recursive=TRUE,showWarnings=FALSE)
stopifnot(identical(commandArgs(TRUE)[1L],'binomial'))
code<-readLines('tests/catalogue-three.R')
fixture_source<-digest::digest(code,algo='sha256')
code<-sub('if(now-checkpoint>=10)','if(now-checkpoint>=0)',code,fixed=TRUE)
code<-sub("f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),root)","f<-step1_fixture(lapply(owners,function(v)d[sample.int(n),v]),file.path(cache_root,'services'))",code,fixed=TRUE)
code<-sub("invisible(ds.vert.align('D',id='id',datasources=f$conns))",
  "alignment_path<-file.path(cache_root,'alignment.rds');aligned<-if(file.exists(alignment_path))ds.vert.align(readRDS(alignment_path),datasources=f$conns) else ds.vert.align('D',id='id',datasources=f$conns);saveRDS(aligned,alignment_path);if(identical(Sys.getenv('DSVERT_BENCH_ALIGN_ONLY'),'1'))stop(structure(list(message='Completed alignment-only benchmark segment',call=NULL),class=c('benchmark_checkpoint','error','condition')))",code,fixed=TRUE)
first<-grep("  original_pass<-",code,fixed=TRUE)
stopifnot(length(first)==1L)
last<-which(seq_along(code)>first & code=='}')[1]
stopifnot(is.finite(last))
wrapper<-c(
"  original_pass<-getFromNamespace('.vert_score_pass','dsVertClient');passes<-list();pass_number<-0L;new_passes<-0L;new_pieces<-0L;piece_number<-0L;piece_records<-list()",
"  dataset<-digest::digest(list(d=d,owners=owners),algo='sha256')",
"  files<-c(system.file('R/dsVert.rdb',package='dsVert'),system.file('R/dsVertClient.rdb',package='dsVertClient'),dsVert:::.findMpcBinary())",
"  implementation<-digest::digest(list(vapply(files,function(path)digest::digest(file=path,algo='sha256'),character(1)),body(dsVert:::.model_row3_pass),fixture_source))",
"  same_request<-function(a,b)identical(a,b)",
"  original_model_call<-getFromNamespace('.vert_model_call','dsVertClient')",
"  testthat::local_mocked_bindings(.vert_model_call=function(conns,data,model,action,request=list(),number=0L,value=NULL) {",
"    if(!action%in%c('bands','series')||!is.null(value))return(original_model_call(conns,data,model,action,request,number,value))",
"    signature<-list(dataset=dataset,implementation=implementation,action=action,data=data,sites=names(conns),request=request,number=number)",
"    path<-file.path(cache_root,paste0('public-',digest::digest(signature,algo='sha256'),'.rds'))",
"    if(file.exists(path)) {old<-readRDS(path);stopifnot(identical(old$signature,signature));return(old$value)}",
"    z<-original_model_call(conns,data,model,action,request,number,value)",
"    saveRDS(list(signature=signature,value=z),path);z",
"  },.package='dsVertClient',.env=globalenv())",
"  original_signature<-getFromNamespace('.vert_score_signature','dsVertClient');replay_moments<-NULL",
"  testthat::local_mocked_bindings(.vert_score_signature=function(plan,coordinates,definitions,cohort,fraction) {",
"    plan$revisions<-NULL;plan$benchmark<-list(dataset=dataset,implementation=implementation)",
"    key<-original_signature(plan,coordinates,definitions,cohort,fraction)",
"    if(!is.null(replay_moments))getFromNamespace('.vert_save_score_moments','dsVertClient')(row3_rebind_moments(replay_moments,plan,coordinates,definitions,cohort,fraction,key))",
"    key",
"  },.package='dsVertClient',.env=globalenv())",
"  original_moments<-getFromNamespace('.vert_protected_moments','dsVertClient');moment_number<-0L",
"  testthat::local_mocked_bindings(.vert_protected_moments=function(...) {",
"    args<-list(...);request<-args;request$datasources<-NULL;request$formula<-paste(deparse(request$formula),collapse=' ')",
"    signature<-list(dataset=dataset,implementation=implementation,request=request)",
"    moment_number<<-moment_number+1L;path<-file.path(cache_root,sprintf('moments-%03d.rds',moment_number))",
"    if(file.exists(path)) {old<-readRDS(path);if(!same_request(signature,old$signature))stop('Checkpoint admission request changed');replay_moments<<-old$moments}",
"    on.exit(replay_moments<<-NULL,add=TRUE)",
"    z<-original_moments(...)",
"    if(file.exists(path)) {",
"      old<-readRDS(path);if(!same_request(signature,old$signature))stop('Checkpoint admission request changed')",
"      stopifnot(identical(z$moments$n,old$moments$n),identical(z$columns,old$columns))",
"      delta<-max(abs(unlist(z$moments[c('mass','center','scatter')])-unlist(old$moments[c('mass','center','scatter')])))",
"      message('Reusing verified public moments after fresh admission; max difference ',format(delta,digits=6),'.')",
"      z$moments<-old$moments",
"    } else saveRDS(list(signature=signature,moments=z$moments,columns=z$columns),path)",
"    z",
"  },.package='dsVertClient',.env=globalenv())",
"  original_piece<-getFromNamespace('.vert_row3_information_piece','dsVertClient');subpiece_records<-list()",
"  testthat::local_mocked_bindings(.vert_row3_information_piece=function(base,coefficients,data,conns,fraction,approximation,outputs) {",
"    piece_number<<-piece_number+1L;t0<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls",
"    signature<-list(dataset=dataset,implementation=implementation,coefficients=coefficients,fraction=fraction,approximation=approximation,outputs=outputs,",
"      moments=base$moments[c('n','mass','center','scatter')],columns=lapply(base$columns,function(z)z[c('name','site')]))",
"    path<-file.path(cache_root,sprintf('information-%03d-%03d.rds',pass_number,piece_number));cached<-file.exists(path)",
"    if(cached) {old<-readRDS(path);if(!same_request(signature,old$signature))stop('Checkpoint information request changed');z<-old$pass;message('Reusing information batch ',piece_number,'.')}",
"    else {",
"      plan_path<-sub('[.]rds$','-plan.rds',path)",
"      if(file.exists(plan_path)) {plan<-readRDS(plan_path);if(!same_request(plan$signature,signature))stop('Checkpoint information plan changed');chunks<-plan$chunks}",
"      else {",
"        completed<-list();part<-1L",
"        repeat {",
"          child_path<-sub('[.]rds$',sprintf('-part-%03d.rds',part),path);if(!file.exists(child_path))break",
"          record<-readRDS(child_path);expected<-signature;expected$parent_outputs<-outputs;expected$outputs<-record$signature$outputs",
"          if(!same_request(record$signature,expected))stop('Checkpoint information prefix changed')",
"          completed[[part]]<-record$signature$outputs;part<-part+1L",
"        }",
"        sites<-if(is.null(approximation$site_order))names(conns) else as.character(unlist(approximation$site_order))",
"        chunks<-row3_information_chunks(outputs,row3_information_families(base,sites)[outputs],completed,width=12L)",
"        saveRDS(list(signature=signature,chunks=chunks),paste0(plan_path,'.tmp'));stopifnot(file.rename(paste0(plan_path,'.tmp'),plan_path))",
"      };records<-vector('list',length(chunks))",
"      for(part in seq_along(chunks)) {",
"        child_signature<-signature;child_signature$parent_outputs<-outputs;child_signature$outputs<-outputs[chunks[[part]]]",
"        child_path<-sub('[.]rds$',sprintf('-part-%03d.rds',part),path);child_cached<-file.exists(child_path)",
"        if(child_cached) {record<-readRDS(child_path);if(!same_request(record$signature,child_signature))stop('Checkpoint information subdivision changed');message('Reusing verified information subrequest ',part,'.')}",
"        else {",
"          if(proc.time()[3]-start>420)stop(structure(list(message='Completed bounded information segment',call=NULL),class=c('benchmark_checkpoint','error','condition')))",
"          child_start<-proc.time()[3];child_bytes<-f$metrics$bytes;child_calls<-f$metrics$calls",
"          message('Executing complete information subrequest ',part,' of ',length(chunks),'.')",
"          child<-original_piece(base,coefficients,data,conns,fraction,approximation,child_signature$outputs);new_pieces<<-new_pieces+1L",
"          record<-list(signature=child_signature,pass=child,seconds=proc.time()[3]-child_start,bytes=f$metrics$bytes-child_bytes,calls=f$metrics$calls-child_calls)",
"          saveRDS(record,paste0(child_path,'.tmp'));stopifnot(file.rename(paste0(child_path,'.tmp'),child_path))",
"        }",
"        records[[part]]<-record",
"        subpiece_records[[length(subpiece_records)+1L]]<<-data.frame(pass=pass_number,piece=piece_number,part=part,outputs=length(chunks[[part]]),cached=child_cached,seconds=record$seconds,bytes=record$bytes,calls=record$calls)",
"        write.csv(do.call(rbind,subpiece_records),file.path(root,'information-subpieces.csv'),row.names=FALSE)",
"      }",
"      z<-row3_merge_pieces(lapply(records,`[[`,'pass'),lengths(chunks))",
"      old<-list(signature=signature,pass=z,seconds=sum(vapply(records,`[[`,numeric(1),'seconds')),bytes=sum(vapply(records,`[[`,numeric(1),'bytes')),calls=sum(vapply(records,`[[`,numeric(1),'calls')))",
"      saveRDS(old,paste0(path,'.tmp'));stopifnot(file.rename(paste0(path,'.tmp'),path))",
"    }",
"    piece_records[[length(piece_records)+1L]]<<-data.frame(pass=pass_number,piece=piece_number,cached=cached,seconds=old$seconds,bytes=old$bytes,calls=old$calls)",
"    write.csv(do.call(rbind,piece_records),file.path(root,'information-pieces.csv'),row.names=FALSE);z",
"  },.package='dsVertClient',.env=globalenv())",
"  testthat::local_mocked_bindings(.vert_score_pass=function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {",
"    pass_number<<-pass_number+1L;piece_number<<-0L;t0<-proc.time()[3];bytes<-f$metrics$bytes;calls<-f$metrics$calls",
"    signature<-list(dataset=dataset,implementation=implementation,coefficients=coefficients,kind=kind,fraction=fraction,approximation=approximation,",
"      moments=base$moments[c('n','mass','center','scatter')],columns=lapply(base$columns,function(z)z[c('name','site')]))",
"    saveRDS(signature,file.path(root,'active-request.rds'))",
"    path<-file.path(cache_root,sprintf('pass-%03d.rds',pass_number));cached<-file.exists(path)",
"    if(cached) {",
"      old<-readRDS(path);if(!same_request(signature,old$signature))stop('Checkpoint request changed; do not reuse this transcript')",
"      z<-old$pass;message('Reusing completed public pass ',pass_number,' (',kind,').')",
"    } else {",
"      if(proc.time()[3]-start>if(kind=='objective')600 else 240)stop(structure(list(message='Completed bounded benchmark segment',call=NULL),class=c('benchmark_checkpoint','error','condition')))",
"      message('Executing protected pass ',pass_number,' (',kind,').')",
"      z<-original_pass(base,coefficients,kind,data,conns,fraction,approximation);new_passes<<-new_passes+1L",
"      saved<-list(signature=signature,pass=z,seconds=proc.time()[3]-t0,bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls)",
"      saveRDS(saved,paste0(path,'.tmp'));stopifnot(file.rename(paste0(path,'.tmp'),path))",
"    }",
"    passes[[length(passes)+1L]]<<-data.frame(number=pass_number,kind=kind,cached=cached,seconds=proc.time()[3]-t0,",
"      preparation_seconds=z$preparation_seconds,bytes=f$metrics$bytes-bytes,calls=f$metrics$calls-calls)",
"    write.csv(do.call(rbind,passes),file.path(root,'passes.csv'),row.names=FALSE);z",
"  },.package='dsVertClient',.env=globalenv())"
)
code<-c(code[seq_len(first-1L)],wrapper,code[last:length(code)])
tryCatch(eval(parse(text=code),envir=globalenv()),benchmark_checkpoint=function(e)message(conditionMessage(e)),
  finally={
    if(exists('f',envir=globalenv())) {
      if(exists('start',inherits=FALSE)&&exists('new_passes',inherits=FALSE)) {
        summary<-list(seconds=unname(proc.time()[3]-start),bytes=f$metrics$bytes,calls=f$metrics$calls,
          new_passes=new_passes,new_information_pieces=new_pieces,cached_passes=sum(vapply(passes,function(z)z$cached,logical(1))),completed=file.exists(file.path(root,'fit.rds')))
        writeLines(jsonlite::toJSON(summary,auto_unbox=TRUE,pretty=TRUE),file.path(root,'segment.json'))
      } else {
        summary<-list(seconds=unname(proc.time()[3]-invocation_started),bytes=f$metrics$bytes,
          calls=f$metrics$calls,alignment_only=TRUE,completed=FALSE)
        writeLines(jsonlite::toJSON(summary,auto_unbox=TRUE,pretty=TRUE),file.path(root,'segment.json'))
      }
      try(f$cleanup(),silent=TRUE)
    }
  })
