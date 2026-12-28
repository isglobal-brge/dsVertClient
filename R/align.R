.vert_token <- function(value) {
  gsub("[\r\n=]", "", chartr("+/", "-_", jsonlite::base64_enc(charToRaw(
    as.character(jsonlite::toJSON(value, auto_unbox=TRUE, null="null"))))))
}

# Only fixed-schema dsVert endpoints use this relay; their errors contain no rows.
.vert_request <- function(conns, expr) {
  failures <- list()
  result <- tryCatch(DSI::datashield.aggregate(conns, expr, async=FALSE, errors.print=FALSE,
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
  bound<-.vert_request(conns,call("vertBindDS",session=session,
    hellos=.vert_token(unname(lapply(h,function(x)x$hello))),plan=.vert_token(plan)))
  expr<-setNames(lapply(sites,function(to) {
    from<-setdiff(sites,to)
    messages<-setNames(lapply(from,function(s)bound[[s]]$messages[[keys[[to]]]]),keys[from])
    call("vertConfirmDS",session=session,messages=.vert_token(messages))
  }),sites)
  .vert_request(conns,expr)
  success<-TRUE
  list(session=session,keys=keys,data=data,id=id,plan=plan)
}
