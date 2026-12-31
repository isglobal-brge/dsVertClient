.vert_token <- function(value) {
  gsub("[\r\n=]", "", chartr("+/", "-_", jsonlite::base64_enc(charToRaw(
    as.character(jsonlite::toJSON(value, auto_unbox=TRUE, null="null", digits=17))))))
}

# Only fixed-schema dsVert endpoints use this relay; their errors contain no rows.
.vert_call_text <- function(expr) {
  if(is.list(expr))return(lapply(expr,.vert_call_text))
  if(!is.call(expr))return(expr)
  parts<-as.list(expr);args<-parts[-1L]
  plain<-function(x)is.atomic(x)&&typeof(x)%in%c("logical","integer","double","character")&&
    all(names(attributes(x))=="names")
  if(!all(vapply(args,plain,logical(1))))return(expr)
  literal<-function(x) {
    if(length(x)==1L&&is.null(names(x))) {
      if(!is.character(x)||is.na(x))return(paste(deparse(x,width.cutoff=500L),collapse=""))
      # Authenticated relay frames use only ASCII that Opal's parser lexes in
      # a quoted string; one check avoids per-character escaping on large
      # frames. Absolute anchors also exclude a trailing newline.
      if(.dsvert_opal_safe_string(x))return(paste0('"',x,'"'))
    }
    # Opal's parser refuses an empty string, most punctuation, non-ASCII and
    # the calls a zero-length or longer vector deparses to: these travel as
    # one encoded public literal, decoded on the server.
    paste0('dsvertLiteralDS(payload="',.dsvert_literal_payload(x),'")')
  }
  values<-vapply(args,literal,character(1));labels<-names(args)
  if(!is.null(labels))for(i in which(nzchar(labels)))
    values[i]<-paste0(paste(deparse(as.name(labels[i])),collapse=""),"=",values[i])
  paste0(paste(deparse(parts[[1L]]),collapse=""),"(",paste(values,collapse=","),")")
}

.vert_request <- function(conns, expr) {
  # DSI accepts expression text. Encoding scalar string literals once avoids
  # repeatedly deparsing large authenticated transfer frames for progress text.
  expr<-.vert_call_text(expr)
  failures <- list()
  result <- tryCatch(.dsvert_dsi_direct_aggregate(conns, expr, async=FALSE, errors.print=FALSE,
    error=function(site, message) { failures[[site]] <<- message }),
    error=function(e) { if (!length(failures)) stop(e); NULL })
  if (length(failures)) stop(paste(vapply(names(failures), function(site)
    paste0(site, ": ", failures[[site]]), character(1)), collapse="\n"), call.=FALSE)
  if (length(result)!=length(conns) || any(vapply(result,is.null,logical(1))))
    stop("A server did not return a result; start a fresh login", call.=FALSE)
  result
}

.vert_start <- function(data, id, conns) {
  sites <- names(conns)
  if (length(conns)<2L || is.null(sites) || anyNA(sites) || anyDuplicated(sites))
    stop("Use at least two distinctly named DataSHIELD connections",call.=FALSE)
  expand <- function(value) {
    if (is.character(value) && length(value)==1L && is.null(names(value))) return(setNames(rep(value,length(sites)),sites))
    value<-unlist(value)
    if (!is.character(value) || !setequal(names(value),sites) || anyNA(value)) stop("Supply one name or a complete named map of connections",call.=FALSE)
    value[sites]
  }
  data<-expand(data);id<-expand(id)
  session<-paste0("align-",paste(format(openssl::rand_bytes(16)),collapse=""))
  success<-FALSE
  on.exit(if(!success) try(.vert_request(conns,call("vertCloseDS",session=session)),silent=TRUE))
  expr<-setNames(lapply(sites,function(s)call("vertHelloDS",data=data[[s]],id=id[[s]],session=session)),sites)
  h<-.vert_request(conns,expr)
  keys<-vapply(h,function(x)x$key,character(1))
  plan<-list(purpose="alignment",open="common-count",members=lapply(sites,function(s)
    list(key=keys[[s]],connection=s,data=data[[s]],id=id[[s]])))
  bound<-tryCatch(.vert_request(conns,call("vertBindDS",session=session,
    hellos=.vert_token(unname(lapply(h,function(x)x$hello))),plan=.vert_token(plan))),
    error=function(e) {
      message<-conditionMessage(e)
      for(site in sites)message<-gsub(paste0("Public key ",keys[[site]]),
        paste0("Connection ",encodeString(site,quote="'")," (public key ",keys[[site]],")"),
        message,fixed=TRUE)
      stop(message,call.=FALSE)
    })
  expr<-setNames(lapply(sites,function(to) {
    from<-setdiff(sites,to)
    messages<-setNames(lapply(from,function(s)bound[[s]]$messages[[keys[[to]]]]),keys[from])
    call("vertConfirmDS",session=session,messages=.vert_token(messages))
  }),sites)
  .vert_request(conns,expr)
  success<-TRUE
  list(session=session,keys=keys,data=data,id=id,plan=plan)
}

.vert_untoken <- function(value) {
  value<-chartr("-_","+/",value)
  value<-paste0(value,strrep("=",(4-nchar(value)%%4)%%4))
  jsonlite::fromJSON(rawToChar(jsonlite::base64_dec(value)),simplifyVector=FALSE)
}

.vert_exchange <- function(conns, session, requests) {
  out<-setNames(vector("list",length(conns)),names(conns))
  for (site in names(conns)) {
    value<-.vert_token(requests[[site]])
    run<-call("vertAlignDS",session=session,value=value)
    if(nchar(value,type="bytes")>131072L) {
      starts<-seq.int(1,nchar(value),by=131072L)
      for(i in seq_along(starts)) .vert_request(conns[site],call("vertAlignDS",session=session,
        mode="put",number=as.integer(i),value=substr(value,starts[i],starts[i]+131071L)))
      # The run reads the blocks put above. Opal's parser refuses the empty
      # string literal value="", and with session alone vertAlignDS reads a
      # packed block, so the run is named instead.
      run<-call("vertAlignDS",session=session,mode="run")
    }
    result<-.vert_request(conns[site],run)[[site]]
    if(!is.null(result$blocks)) {
      blocks<-lapply(seq_len(result$blocks),function(i).vert_request(conns[site],
        call("vertAlignDS",session=session,mode="get",number=as.integer(i)))[[site]]$value)
      result$value<-paste0(blocks,collapse="")
    }
    out[[site]]<-.vert_untoken(result$value)
  }
  out
}

# One relay call for the multi-owner matching: this site's packets go in as one
# base64url stream in put blocks, its next packets come back the same way.
.vert_relay_call <- function(conn, session, action, tokens, budget) {
  site<-names(conn);stream<-paste0(tokens,collapse="")
  # DSLite passes calls in-process (its lexer takes expressions below 1e6
  # characters); remote connectors keep the conservative 128 KiB framing.
  width<-if(inherits(conn[[1]],"DSLiteConnection"))786432L else 131072L
  if(nzchar(stream)) {
    starts<-seq.int(1,nchar(stream),by=width)
    for(i in seq_along(starts)) {
      header<-.vert_token(list(session=session,number=as.integer(i)))
      .vert_request(conn,call("vertAlignDS",paste0(sprintf("%08d",nchar(header)),header,
        substr(stream,starts[i],starts[i]+width-1L))))
    }
  }
  request<-list(Action=action,Lengths=as.list(nchar(tokens)),Budget=budget)
  result<-.vert_request(conn,call("vertAlignDS",session=session,value=.vert_token(request)))[[site]]
  header<-.vert_untoken(result$value)
  stream<-if(result$blocks>0) paste0(vapply(seq_len(result$blocks),function(i).vert_request(conn,
    call("vertAlignDS",session=session,mode="get",number=as.integer(i)))[[site]]$value,character(1)),collapse="") else ""
  lengths<-as.integer(unlist(header$lengths));ends<-cumsum(lengths)
  packets<-if(length(lengths)) substring(stream,ends-lengths+1L,ends) else character()
  list(to=as.character(unlist(header$to)),packets=packets,status=header$status)
}

# Three or more owners: PSImple, every owner leading one run. The client only
# moves sealed packets, in order, to the server each one names, until every
# server holds the common people; it sees packet sizes and, at the end, the
# number in common.
.vert_match_multi <- function(f, conns, budget=4194304L) {
  sites<-names(conns);bykey<-setNames(sites,unname(f$keys[sites]))
  queue<-setNames(rep(list(character()),length(sites)),sites)
  status<-setNames(rep("running",length(sites)),sites)
  route<-function(out)for(i in seq_along(out$packets)) {
    to<-bykey[[out$to[[i]]]];queue[[to]]<<-c(queue[[to]],out$packets[[i]])
  }
  for(s in sites) {out<-.vert_relay_call(conns[s],f$session,"multi",character(),budget);route(out);status[[s]]<-out$status}
  moved_bytes<-0;shown<-proc.time()[[3]]
  repeat {
    if(proc.time()[[3]]-shown>60) {
      message(sprintf("Matching people: %.0f MB relayed so far.",moved_bytes/1e6));shown<-proc.time()[[3]]
    }
    moved<-FALSE
    for(s in sites) {
      if(identical(status[[s]],"done")&&!length(queue[[s]]))next
      take<-max(1L,sum(cumsum(nchar(queue[[s]]))<=budget));take<-min(take,length(queue[[s]]))
      tokens<-queue[[s]][seq_len(take)];queue[[s]]<-queue[[s]][-seq_len(take)]
      out<-.vert_relay_call(conns[s],f$session,"relay",tokens,budget)
      moved_bytes<-moved_bytes+sum(nchar(tokens))+sum(nchar(out$packets))
      route(out);status[[s]]<-out$status
      moved<-moved||take>0L||length(out$packets)>0L
    }
    if(all(status=="done")&&all(lengths(queue)==0L))break
    if(!moved)stop("People matching stalled; start a fresh alignment",call.=FALSE)
  }
  invisible(TRUE)
}

.vert_confirm_alignment <- function(f,conns,receipts,step) {
  sites<-names(conns)
  requests<-setNames(lapply(sites,function(to) {
    from<-setdiff(sites,to)
    list(Action="ack",Step=step,Messages=setNames(lapply(from,function(s)
      receipts[[s]]$messages[[f$keys[[to]]]]),f$keys[from]))
  }),sites)
  out<-.vert_exchange(conns,f$session,requests)
  all(vapply(out,function(x)isTRUE(x$valid),logical(1)))
}

# Alignments of this R session by roster, tables and identifier columns. Each
# holds only what ds.vert.align() returns: every server's sealed row order (no
# session key, mask or preprocessing). A server reuses its part only when its
# identifier column (the alignment's source revision) is unchanged; a fresh
# federation, with fresh keys, still runs at every alignment.
.vert_alignment_cache <- new.env(parent=emptyenv())

.vert_alignment_key <- function(f) {
  sites<-names(f$keys)[order(unname(f$keys),method="radix")]
  digest::digest(lapply(sites,function(s)unname(c(f$keys[[s]],f$data[[s]],f$id[[s]]))),algo="sha256")
}

#' Match people across recognised DataSHIELD servers
#'
#' A later call on the same servers, tables and identifier columns reuses the
#' sealed row orders of the last alignment in this R session; a server whose
#' identifier column changed, or another set of servers, matches people again.
#' @param data Table name, per-server map, or a saved alignment object.
#' @param id Identifier column name or per-server map.
#' @param newobj Destination name for the aligned data on each server.
#' @param datasources DataSHIELD connections.
#' @return An alignment object suitable for saveRDS(), containing sealed row orders.
#' @export
ds.vert.align <- function(data, id=NULL, newobj=NULL, datasources=NULL) {
  if(is.null(datasources))datasources<-DSI::datashield.connections_find()
  sites<-names(datasources);saved<-if(inherits(data,"dsvert_alignment"))data else NULL
  if(!is.null(saved)) {
    current<-ds.vert.key(datasources)
    previous<-names(saved$keys)[match(current,saved$keys)]
    previous[is.na(previous)]<-sites[is.na(previous)]
    data<-setNames(unname(saved$data[previous]),sites)
    id<-setNames(unname(saved$id[previous]),sites)
  }
  if(is.null(id))stop("Supply the identifier column with id=",call.=FALSE)
  message("Checking that every server recognises all the others.")
  f<-.vert_start(data,id,datasources)
  on.exit(try(.vert_request(datasources,call("vertCloseDS",session=f$session)),silent=TRUE),add=TRUE)
  if(is.null(newobj))newobj<-if(is.null(saved))paste0(unname(f$data[[1]]),"_aligned") else saved$newobj
  if(!is.character(newobj)||length(newobj)!=1L||is.na(newobj)||!grepl("^[A-Za-z][A-Za-z0-9._]*$",newobj))stop("newobj must be a table name",call.=FALSE)
  cache<-.vert_alignment_key(f);automatic<-is.null(saved)&&!is.null(.vert_alignment_cache[[cache]])
  if(automatic)saved<-.vert_alignment_cache[[cache]]
  exchange<-function(requests,conns=datasources).vert_exchange(conns,f$session,requests)
  all_requests<-function(action)setNames(lapply(sites,function(s)list(Action=action)),sites)
  requests<-setNames(lapply(sites,function(s)list(Action="prepare",Ticket=
    if(is.null(saved)||is.null(saved$parts[[f$keys[[s]]]]))"" else saved$parts[[f$keys[[s]]]])),sites)
  prepared<-exchange(requests)
  reused<-all(vapply(prepared,function(x)isTRUE(x$reused),logical(1)))
  if(reused)reused<-.vert_confirm_alignment(f,datasources,prepared,"saved")
  if(!reused) {
    if(automatic)message("An identifier column changed since the last alignment; matching people again.") else
      if(!is.null(saved))message("The saved alignment no longer matches these servers or identifier columns; matching people again.")
    message("Matching people; the number in common is visible.")
    order_sites<-names(f$keys)[order(f$keys,method="radix")];k<-length(order_sites)
    if(k>2L) .vert_match_multi(f,datasources) else {
    packets<-exchange(all_requests("mask"))
    for(hop in seq_len(k-1L)) {
      requests<-setNames(vector("list",k),order_sites)
      for(i in seq_len(k)) {
        owner<-order_sites[i];to<-order_sites[(i-1L+hop)%%k+1L]
        requests[[to]]<-list(Action="forward",Owner=f$keys[[owner]],Hop=hop,Message=packets[[owner]]$message)
      }
      forwarded<-exchange(requests)
      packets<-setNames(lapply(seq_len(k),function(i)forwarded[[order_sites[(i-1L+hop)%%k+1L]]]),order_sites)
    }
    requests<-setNames(lapply(sites,function(s)list(Action="finish",Message=packets[[s]]$message)),sites)
    finished<-exchange(requests)
    collector<-order_sites[1];others<-order_sites[-1]
    collected<-exchange(setNames(list(list(Action="collect",Messages=setNames(lapply(others,function(s)finished[[s]]$message),f$keys[others]))),collector),datasources[collector])[[collector]]
    requests<-setNames(lapply(others,function(s)list(Action="select",Message=collected$messages[[f$keys[[s]]]])),others)
    exchange(requests,datasources[others])
    }
    receipts<-exchange(all_requests("receipt"))
    .vert_confirm_alignment(f,datasources,receipts,"aligned")
  } else message("Reusing the saved row order with fresh session keys.")
  tickets<-exchange(all_requests("ticket"))
  counts<-vapply(tickets,function(x)as.integer(x$n),integer(1))
  if(length(unique(counts))!=1L)stop("Servers returned different common counts",call.=FALSE)
  DSI::datashield.assign.expr(datasources,symbol=newobj,expr=call("vertAlignedDS",session=f$session),async=FALSE)
  parts<-setNames(lapply(tickets,function(x)x$ticket),f$keys)
  message("Aligned ",counts[[1]]," people.")
  out<-structure(list(version=2L,data=f$data,id=f$id,keys=f$keys,parts=parts,n=counts[[1]],
    newobj=newobj,reused=reused),class="dsvert_alignment")
  assign(cache,out,envir=.vert_alignment_cache)
  out
}
