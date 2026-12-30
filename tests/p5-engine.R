# Synthetic, independent test workers behind strict DSLite. The optional dealer
# is a separate setup process; no DSI method starts it or receives its material.
args <- commandArgs(TRUE)
owners <- as.integer(args[1]); batch <- as.integer(args[2]); backend <- args[3]
binary <- normalizePath(args[4]); root <- normalizePath(args[5], mustWork=FALSE)
primitive <- if(length(args)>=6L)args[6] else "product"
change <- if(length(args)>=7L)as.integer(args[7]) else 0L
relay_profile <- if(length(args)>=8L)args[8] else "payload-last"
memory_mib <- if(length(args)>=9L)as.integer(args[9]) else 256L
stopifnot(memory_mib %in% c(256L,512L))
stopifnot(relay_profile %in% c("original","payload-last","single-literal"))
stopifnot(change %in% c(-4L,-1L,0L,1L,4L),change==0L||primitive=="warm")
stopifnot(owners %in% 2:3, batch >= 1L, backend %in% c("dealer", "MASCOT"))
stopifnot(primitive %in% c("product","truncpr","compare","cold","warm"))
library(DSI); library(DSLite)
harness_sources <- list()
for(name in c("model_relay","align")) {
  path <- paste0("R/",name,".R")
  code <- readBin(path,"raw",n=file.info(path)$size)
  harness_sources[[paste0(name,"_sha256")]] <- digest::digest(code,algo="sha256",serialize=FALSE)
  stream <- textConnection(rawToChar(code))
  tryCatch(source(stream),finally=close(stream))
}
rm(name,path,code,stream)
dir.create(root, recursive=TRUE, mode="0700")
sites <- LETTERS[seq_len(owners)]
# Keep the local setup socket independent of the descriptive artifact path:
# Unix socket names include that full path in the platform's short limit.
# R gives each harness process a separate temporary directory.
socket <- file.path(tempdir(),"dealer.sock")
workers <- setNames(vector("list",owners),sites)
dealer <- NULL
cleanup <- function() {
  for (p in workers) if (!is.null(p)) try(p$kill(),silent=TRUE)
  if (!is.null(dealer)) try(dealer$kill(),silent=TRUE)
  unlink(socket)
}
local({
  on.exit(cleanup())
  env <- c(DSVERT_P5_FIXTURE="owner-process", DSVERT_P5_OWNERS=as.character(owners),
    DSVERT_P5_BATCH=as.character(batch), DSVERT_P5_BACKEND=backend,
    DSVERT_P5_PRIMITIVE=primitive,
    DSVERT_P5_CHANGE=as.character(change),
    DSVERT_P5_MEMORY_MIB=as.character(memory_mib),
    DSVERT_P5_FIELD=Sys.getenv("DSVERT_P5_FIELD","literal"),
    DSVERT_P5_BITS=Sys.getenv("DSVERT_P5_BITS","arithmetic"),
    DSVERT_P5_DEALER_SOCKET=socket, GOMAXPROCS="1")
  if (backend == "dealer") {
    dealer_env <- env; dealer_env["DSVERT_P5_FIXTURE"] <- "dealer-process"
    dealer <<- processx::process$new(binary,"-test.run=^TestP5DealerProcess$",env=dealer_env,
      stdin="|",stdout="|",stderr="|",cleanup=TRUE)
    dealer$poll_io(10000L)
    stopifnot(identical(dealer$read_output_lines(n=1),"P5_DEALER_READY"))
  }
  read <- function(p) {
    deadline <- proc.time()[3]+30
    repeat {
      p$poll_io(1000L)
      line <- p$read_output_lines(n=1)
      if(length(line)) return(jsonlite::fromJSON(line,simplifyVector=FALSE))
      if(!p$is_alive()) stop("Synthetic worker exited: ",paste(p$read_all_error_lines(),collapse=" "))
      if(proc.time()[3]>deadline) stop("Synthetic worker response timed out")
    }
  }
  call_worker <- function(site,request) {
    p <- workers[[site]]
    pending <- p$write_input(paste0(jsonlite::toJSON(request,auto_unbox=TRUE,null="null"),"\n"))
    deadline <- proc.time()[3]+30
    while(length(pending)) {
      if(!p$is_alive()||proc.time()[3]>deadline)stop("Synthetic worker input stalled")
      Sys.sleep(.001)
      pending <- p$write_input(pending)
    }
    read(p)
  }
  hellos <- lapply(sites,function(site) {
    service_env <- c(env,DSVERT_P5_SERVICE_ROOT=file.path(root,site))
    workers[[site]] <<- processx::process$new(binary,"-test.run=^TestP5OwnerProcess$",env=service_env,
      stdin="|",stdout="|",stderr="|",cleanup=TRUE)
    read(workers[[site]])$Hello
  })
  keys <- vapply(hellos,function(h)h$body$key,character(1))
  confirms <- lapply(sites,function(site)call_worker(site,list(Action="bind",Hellos=hellos))$Messages)
  for(i in seq_along(sites)) {
    incoming <- setNames(lapply(setdiff(seq_along(sites),i),function(j)confirms[[j]][[keys[i]]]),keys[-i])
    call_worker(sites[i],list(Action="start",Messages=incoming))
  }
  # Setup functions are never registered. The sole test method can move
  # envelopes, poll an already-running synthetic batch, or terminate it.
  buffers <- setNames(lapply(sites,function(s)new.env(parent=emptyenv())),sites)
  test_method <- function(action="poll",value="",number=0L) {
    # Mirror the merged model relay's eight-digit header length and one
    # opaque literal. This test adapter still only moves an existing fixture.
    if(grepl("^[0-9]{8}",action)) {
      packet <- action; size <- as.integer(substr(packet,1L,8L))
      stopifnot(size>=1L,size<=8192L,nchar(packet,type="bytes")>=8L+size)
      header <- .vert_untoken(substr(packet,9L,8L+size))
      stopifnot(identical(names(header),c("data","model","action","number")),
        identical(header$data,"D"),identical(header$model,"p5-benchmark"),
        header$action %in% c("put","feed"))
      action <- header$action; number <- header$number
      value <- substr(packet,9L+size,nchar(packet,type="bytes"))
    }
    site <- Sys.getenv("DSVERT_P5_SITE"); buffer <- buffers[[site]]
    if(!action %in% c("poll","put","feed","abort")) stop("Only an existing synthetic online batch is available")
    if(action=="put") {
      if(number!=length(buffer$parts)+1L) stop("Invalid fragment number")
      buffer$parts <- c(buffer$parts,value)
      return(list(Phase="buffered"))
    }
    if(action=="feed") {
      text <- paste0(c(buffer$parts,value),collapse="");buffer$parts <- NULL
      incoming <- .vert_untoken(text)
      return(call_worker(site,list(Action="feed",Messages=incoming)))
    }
    call_worker(site,list(Action=action))
  }
  assign("p5_online_method",test_method,envir=.GlobalEnv)
  on.exit(rm("p5_online_method",envir=.GlobalEnv),add=TRUE)
  config <- DSLite::defaultDSConfiguration(include=character())
  server <- DSLite::newDSLiteServer(tables=setNames(rep(list(data.frame(id=1:10)),owners),sites),
    config=config,strict=TRUE,home=file.path(root,"dslite"))
  server$aggregateMethod("p5OnlineDS","p5_online_method")
  assign("p5_engine_server",server,envir=.GlobalEnv)
  on.exit(rm("p5_engine_server",envir=.GlobalEnv),add=TRUE)
  builder <- DSI::newDSLoginBuilder()
  for(site in sites)builder$append(server=site,url="p5_engine_server",table=site,driver="DSLiteDriver")
  conns <- DSI::datashield.login(builder$build(),assign=TRUE,symbol="D")
  on.exit(DSI::datashield.logout(conns),add=TRUE)
  records <- list(); phase <- setNames(rep("startup",owners),sites)
  stage <- setNames(rep("setup-release",owners),sites)
  invoke <- function(site,action="poll",value="",number=0L) {
    payload <- if(nzchar(value))list(value=value) else list()
    control <- if(number>0L)list(number=as.integer(number)) else list()
    if(relay_profile=="single-literal"&&nchar(value,type="bytes")>1024L) {
      header <- .vert_token(list(data="D",model="p5-benchmark",action=action,number=as.integer(number)))
      expr <- .vert_call_text(call("p5OnlineDS",paste0(sprintf("%08d",nchar(header,type="bytes")),header,value)))
    } else expr <- .vert_call_text(as.call(c(list(as.name("p5OnlineDS"),action=action),
      if(relay_profile!="original")c(control,payload) else c(payload,control))))
    before <- proc.time()
    result <- withr::with_envvar(c(DSVERT_P5_SITE=site),{
      res <- DSI::dsAggregate(conns[[site]],expr,async=FALSE)
      DSI::dsFetch(res)
    })
    if(!is.null(result$Error)&&nzchar(result$Error)) {
      diagnostic <- workers[[site]]$read_error_lines()
      stop(result$Error,if(length(diagnostic))paste0(": ",paste(diagnostic,collapse=" ")))
    }
    if(identical(result$Phase,"failed"))stop("Synthetic engine batch failed")
    if(identical(result$Phase,"round")) {
      phase[[site]] <<- if(grepl("/prep/triples/",result$Step,fixed=TRUE))"triples" else
        if(grepl("/prep/input/",result$Step,fixed=TRUE))"input-masks" else
        if(grepl("/prep/bits/",result$Step,fixed=TRUE))"arithmetic-bits" else "online"
      if(primitive%in%c("cold","warm"))stage[[site]] <<-
        if(primitive=="warm"&&grepl("cold",result$Step,fixed=TRUE))"cold" else
        if(grepl("result",result$Step,fixed=TRUE))primitive else "setup-release"
    }
    elapsed <- proc.time()-before
    records[[length(records)+1L]] <<- list(site=site,action=action,phase=phase[[site]],stage=stage[[site]],
      request_bytes=length(serialize(expr,NULL)),reply_bytes=length(serialize(result,NULL)),
      wall_seconds=unname(elapsed[3]),client_core_seconds=unname(sum(elapsed[1:2])))
    result
  }
  # A method cannot select, start or access dealer setup.
  forbidden <- try(withr::with_envvar(c(DSVERT_P5_SITE=sites[1]),{
    r <- DSI::dsAggregate(conns[[1]],'p5OnlineDS(action="bind")',async=FALSE);DSI::dsFetch(r)
  }),silent=TRUE)
  stopifnot(inherits(forbidden,"try-error"))
  start <- proc.time(); rounds <- 0L; messages <- 0L
  checkpoint <- function() {
    # Only public counters survive a watchdog stop; no envelope or share is
    # written here. A checkpoint is a partial observation, never a unit price.
    fields <- c("request_bytes","reply_bytes","client_core_seconds")
    totals <- setNames(lapply(fields,function(f)sum(vapply(records,`[[`,numeric(1),f))),fields)
    value <- c(list(status="partial",rounds=rounds,messages=messages,
      wall_seconds=unname((proc.time()-start)[3])),totals)
    temporary <- file.path(root,"progress.tmp")
    jsonlite::write_json(value,temporary,auto_unbox=TRUE,pretty=TRUE)
    if(!file.rename(temporary,file.path(root,"progress.json")))stop("Cannot save public benchmark progress")
  }
  on.exit(checkpoint(),add=TRUE)
  next_progress <- start[3]+60
  replies <- setNames(rep(list(NULL),owners),sites)
  repeat {
    for(site in sites) if(is.null(replies[[site]])||identical(replies[[site]]$Phase,"waiting"))
      replies[[site]] <- invoke(site)
    states <- vapply(replies,function(x)x$Phase,character(1))
    if(all(states=="complete"))break
    if(all(states=="round")) {
      steps <- vapply(replies,`[[`,character(1),"Step")
      stopifnot(length(unique(steps))==1L)
      rounds <- rounds+1L
      for(i in seq_along(sites)) {
        site <- sites[i]
        incoming <- setNames(lapply(setdiff(seq_along(sites),i),function(j)replies[[sites[j]]]$Messages[[keys[i]]]),keys[-i])
        messages <- messages+length(incoming)
        text <- .vert_token(incoming)
        .vert_relay_frame(list(message=as.character(text)),identity,
          put=function(number,value)invoke(site,"put",value,number),
          consume=function(tail)invoke(site,"feed",tail),width=786432L)
      }
      replies <- setNames(rep(list(NULL),owners),sites)
    }
    if(proc.time()[3]-start[3]>850)stop("P5_CENSORED_TIME: synthetic benchmark exceeded its time budget")
    if(proc.time()[3]>=next_progress) {
      checkpoint()
      bytes <- sum(vapply(records,function(x)x$request_bytes+x$reply_bytes,numeric(1)))
      cat(sprintf("P5_PROGRESS elapsed=%.1f rounds=%d DSI_MB=%.3f\n",proc.time()[3]-start[3],rounds,bytes/1e6))
      next_progress <- proc.time()[3]+60
    }
    if(any(states=="waiting"))Sys.sleep(.001)
  }
  field_bits <- if(is.null(replies[[1]]$FieldBits))if(change==0L)256L else 521L else replies[[1]]$FieldBits
  stopifnot(all(vapply(replies,function(x)identical(x$Prime,replies[[1]]$Prime),logical(1))))
  fraction <- if(change==0L)40L else 64L
  # Earlier immutable fixture binaries used 256 MiB. A requested larger
  # profile must be confirmed by every owner, never inferred from the request.
  owner_memory <- vapply(replies,function(x)if(is.null(x$MemoryBytes))256*2^20 else x$MemoryBytes,numeric(1))
  stopifnot(all(owner_memory==memory_mib*2^20))
  prime <- openssl::bignum(if(is.null(replies[[1]]$Prime))"115792089237316195423570985008687907853269984665640564039457584007913129639747" else replies[[1]]$Prime)
  scale <- openssl::bignum("1")
  for(i in seq_len(fraction))scale <- scale*openssl::bignum("2")
  for(h in seq_len(batch)) {
    value <- openssl::bignum("0")
    for(site in sites)value <- (value+openssl::bignum(jsonlite::base64_dec(replies[[site]]$Shares[[h]])))%%prime
    if(primitive=="product")stopifnot(value==prime-openssl::bignum("91")) else if(primitive=="compare") {
      stopifnot(value==openssl::bignum("1"))
    } else if(primitive=="truncpr") {
      # This particular dyadic fixture is exactly representable after the cut.
      stopifnot(value==prime-(scale*openssl::bignum("13"))%/%openssl::bignum("8"))
    } else {
      numerator <- openssl::bignum("8");denominator <- openssl::bignum("13")
      if(change>0L)denominator <- denominator*openssl::bignum(as.character(2^change))
      if(change<0L)numerator <- numerator*openssl::bignum(as.character(2^-change))
      left <- value*denominator;right <- scale*numerator
      difference <- if(left>right)left-right else right-left
      stopifnot(difference*openssl::bignum("100000000")<=scale*denominator)
    }
  }
  sums <- function(part,key="phase") {
    r <- Filter(function(x)x[[key]]==part,records)
    fields <- c("request_bytes","reply_bytes","wall_seconds","client_core_seconds")
    c(list(calls=length(r)),setNames(lapply(fields,function(f)sum(vapply(r,`[[`,numeric(1),f))),fields))
  }
  result <- list(primitive=primitive,backend=backend,owners=owners,batch=batch,
    relay_profile=relay_profile,
    field_profile=Sys.getenv("DSVERT_P5_FIELD","literal"), working_memory_bytes=unname(owner_memory[1]),
    bit_backend=Sys.getenv("DSVERT_P5_BITS","arithmetic"),
    verification="exact integer identities and rational reciprocal tolerance",
    scope="strict-DSLite-test-workers",mode="inclusive",status="completed",field_bits=field_bits,fraction=if(primitive=="product")0 else fraction,
    mask_bits=64,check_bits=40,ot_bits=128,rounds=rounds,messages=messages,
    wall_seconds=unname((proc.time()-start)[3]),
    raw_payload_bytes=sum(vapply(replies,function(x)x$RawBytes,numeric(1))),
    envelope_text_bytes=sum(vapply(replies,function(x)x$EnvelopeBytes,numeric(1))),
    phases=setNames(lapply(c("triples","input-masks","arithmetic-bits","online","startup"),sums),c("triples","input-masks","arithmetic-bits","online","startup")),
    stages=if(primitive%in%c("cold","warm"))setNames(lapply(c("cold","warm","setup-release"),sums,key="stage"),c("cold","warm","setup-release")) else NULL,
    owner_backend_costs=lapply(replies,function(x)x$BackendCosts),
    versions=list(R=as.character(getRversion()),DSI=as.character(utils::packageVersion("DSI")),
      DSLite=as.character(utils::packageVersion("DSLite")),processx=as.character(utils::packageVersion("processx")),
      model_relay_sha256=harness_sources$model_relay_sha256,
      align_sha256=harness_sources$align_sha256),
    numerical_schedule=if(primitive%in%c("cold","warm"))list(cold_steps=4L,
      warm_steps=if(primitive=="warm")if(is.null(replies[[1]]$WarmSteps))1L else replies[[1]]$WarmSteps else 0L,
      denominator_change=change,public_predictor_change_band=abs(change)) else NULL,
    excluded=c("service-key and federation setup","dealer setup outside relay"),
    expected_result=switch(primitive,product=-91,truncpr=-13/8,compare=1,cold=8/13,warm=8/13*2^-change),
    units=batch,worker_pids=vapply(workers,function(p)p$get_pid(),integer(1)))
  jsonlite::write_json(result,file.path(root,"measurement.json"),auto_unbox=TRUE,pretty=TRUE)
  cat("P5_ENGINE ",jsonlite::toJSON(result,auto_unbox=TRUE),"\n",sep="")
})
