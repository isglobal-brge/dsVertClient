.vert_open_chain <- function(profile,left,shares,alphas) {
  keys<-unlist(profile$names,use.names=FALSE)
  if(!setequal(names(shares),keys)||!setequal(names(alphas),keys))stop("Incomplete chain release",call.=FALSE)
  bn<-openssl::bignum;right<-list(main=list(),check=list());alpha<-list()
  for(l in seq_along(profile$t)) {
    q<-bn(profile$q[[l]]);t<-bn(profile$t[[l]]);a<-bn("1")
    for(key in keys) {
      if(length(alphas[[key]])!=length(profile$t))stop("Incomplete chain check",call.=FALSE)
      v<-bn(as.character(alphas[[key]][[l]]));if(v==bn("0")||v>=t)stop("Invalid chain multiplier",call.=FALSE)
      a<-(a*v)%%t
    }
    alpha[[l]]<-as.character(a)
    for(lane in c("main","check")) {
      parts<-lapply(shares,function(s)s[[lane]][[l]])
      if(any(lengths(parts)!=profile$outputs+1L))stop("Incomplete chain contribution",call.=FALSE)
      right[[lane]][[l]]<-lapply(seq_len(profile$outputs+1L),function(i) {
        sum<-bn("0")
        for(part in parts){v<-bn(part[[i]]);if(v>=q)stop("Invalid chain residue",call.=FALSE);sum<-(sum+v)%%q}
        as.character(sum)
      })
    }
  }
  .vert_open_cross(profile,left,right,alpha)
}

.vert_chain_score_pass <- function(base,coefficients,kind,data,conns,fraction) {
  model<-paste0("pass-",paste(format(openssl::rand_bytes(16)),collapse=""))
  on.exit(try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  prepared<-.vert_model_call(conns,data,base$model,"pass",list(model=model,kind=kind,coefficients=as.list(coefficients)))
  if(kind=="constants"&&all(vapply(prepared,function(x)length(x$local_constants)==2L&&!isTRUE(x$has_offsets),logical(1)))) {
    values<-Reduce(`+`,lapply(prepared,function(x)unlist(x$local_constants)))
    return(list(value=c(values,rep(0,length(conns)),base$plan$n),error=c(8*.Machine$double.eps*base$plan$n*abs(values),rep(0,length(conns)+1L)),
      profiles=list(),traffic=list(keys=0,inputs=0,replies=0,relay_legs=0)))
  }
  groups<-prepared[[1]]$groups
  if(!all(vapply(prepared,function(x)identical(x$groups,groups),logical(1))))stop("Owners received different chain layouts",call.=FALSE)
  run<-.vert_chain_groups(model,groups,lapply(prepared,`[[`,"scales"),conns,data,base$plan,fraction)
  values<-run$values;errors<-run$errors;profiles<-run$profiles;metrics<-run$traffic
  order<-as.character(seq_along(values))
  list(value=unname(values[order]),error=unname(errors[order]),profiles=profiles,traffic=metrics)
}

# Runs planned single-vector chains (one local factor per owner and row) and
# returns their totals by output id, with the bound from fixed-point factors.
.vert_chain_groups <- function(model,groups,scales,conns,data,plan,fraction) {
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list();values<-errors<-numeric()
  keysites<-setNames(names(conns),unlist(plan$keys))
  group_scales<-vapply(seq_along(groups),function(g)prod(vapply(scales,function(x)x[[g]],numeric(1))),numeric(1))
  if(any(!is.finite(group_scales)|group_scales<=0))stop("Chain reconstruction exceeds numerical range",call.=FALSE)
  precision<-pmax(fraction,ceiling(log2(vapply(groups,function(g)length(g$route),integer(1)))+log2(group_scales))+42L)
  # Nearby normalizations share one key profile for the whole pass. Raise
  # precision only; retain per-group choices for widely separated scales.
  if(length(precision)&&diff(range(precision))<=8L)precision[]<-max(precision)
  for(group in seq_along(groups)) {
    g<-groups[[group]];route<-unlist(g$route);outputs<-unlist(g$outputs)
    scale<-group_scales[group]
    if(!is.finite(scale)||scale<=0)stop("Chain reconstruction exceeds numerical range",call.=FALSE)
    # Preflight the public normalization instead of repeating an entire fit
    # because a product of dyadic scales magnified the initial rounding unit.
    # The final model certificate still decides whether this is sufficient.
    invoke<-function(site,action,request=list(),number=0L)
      .vert_model_call(conns[site],data,model,paste0("chain-",action),c(list(group=group),request),number)[[site]]
    relay<-function(reply,from,to,action,category) {
      key<-plan$keys[[to]];frame<-reply$messages[[key]]
      if(is.null(frame))stop("Missing planned chain message",call.=FALSE)
      number<-0L;tail<-""
      send<-function(value,last) {
        metrics[[category]]<<-metrics[[category]]+nchar(value,type="bytes")
        metrics$relay_legs<<-metrics$relay_legs+2*nchar(value,type="bytes")
        width<-if(inherits(conns[[to]],"DSLiteConnection"))786432L else 131072L
        size<-nchar(value);at<-1L
        while(size-at+1L>if(last)width else 0L) {
          take<-min(width,size-at+1L-if(last)width else 0L)
          number<<-number+1L
          .vert_model_call(conns[to],data,model,"chain-put-raw",number=number,value=substr(value,at,at+take-1L))
          at<-at+take
        }
        if(last)tail<<-substr(value,at,size)
      }
      if(!is.null(frame$blocks))for(b in seq_len(frame$blocks))
        send(invoke(from,"get",list(peer=key),b)$value,b==frame$blocks)
      else send(frame$message,TRUE)
      .vert_model_call(conns[to],data,model,paste0("chain-",action,"-last"),
        number=match(from,names(conns)),value=tail)[[to]]
    }
    distribute<-function(replies,action,category) {
      for(from in names(replies))for(key in names(replies[[from]]$messages))
        relay(replies[[from]],from,keysites[[key]],action,category)
    }
    begun<-setNames(lapply(names(conns),function(s)invoke(s,"begin",list(fraction=precision[group]))),names(conns))
    distribute(begun,"confirm","replies")
    keys<-setNames(lapply(names(conns),function(s)invoke(s,"keys")),names(conns))
    distribute(keys,"accept-keys","keys")
    check<-function(evaluator) {
      left<-invoke(evaluator,"release");right<-alphas<-list();verified<-FALSE
      on.exit(if(!verified)for(s in names(conns))try(invoke(s,"checked",list(valid=FALSE)),silent=TRUE),add=TRUE)
      for(key in unlist(left$profile$names)) {
        owner<-keysites[[key]]
        r<-if(owner==evaluator)invoke(owner,"share") else relay(left,evaluator,owner,"share","replies")
        right[[key]]<-r$parts;alphas[[key]]<-r$alpha
      }
      totals<-.vert_open_chain(left$profile,left$parts,right,alphas)
      replies<-setNames(lapply(names(conns),function(s)invoke(s,"checked",list(valid=TRUE))),names(conns))
      distribute(replies,"ack","replies");verified<-TRUE
      profiles[[length(profiles)+1L]]<<-left$profile
      totals
    }
    for(block in seq_len(begun[[1]]$blocks)) {
      for(stage in seq.int(2L,length(route))) {
        from<-route[stage-1L];to<-route[stage]
        relay(invoke(from,"upload"),from,to,"receive","inputs")
        if(stage<length(route))check(to)
      }
      invoke(tail(route,1),"accumulate")
      for(s in names(conns))invoke(s,"next-block")
    }
    value<-check(tail(route,1))
    m<-length(route);unit<-2^(-precision[group]-1L)
    # Telescoping the product of m independently rounded factors, each <=1.
    error<-plan$n*m*unit*(1+unit)^(m-1L)*scale
    values[as.character(outputs)]<-value*scale
    errors[as.character(outputs)]<-error+8*m*.Machine$double.eps*abs(value*scale)
  }
  list(values=values,errors=errors,profiles=profiles,traffic=metrics)
}
