.vert_open_chain <- function(profile,left,shares,alphas,masked=FALSE) {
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
  .vert_open_cross(profile,left,right,alpha,masked=masked)
}

.vert_chain_score_pass <- function(base,coefficients,kind,data,conns,fraction,extra=list()) {
  model<-paste0("pass-",paste(format(openssl::rand_bytes(16)),collapse=""))
  on.exit(try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  prepared<-.vert_model_call(conns,data,base$model,"pass",c(list(model=model,kind=kind,coefficients=as.list(coefficients),precision=max(128L,fraction+64L)),extra))
  if(kind=="constants"&&all(vapply(prepared,function(x)length(x$local_constants)==2L&&!isTRUE(x$has_offsets),logical(1)))) {
    values<-Reduce(`+`,lapply(prepared,function(x)unlist(x$local_constants)))
    errors<-Reduce(`+`,lapply(prepared,function(x)unlist(x$local_constant_errors)))
    if(length(errors)!=2L)stop("Update dsVert on every owner to obtain the local likelihood certificate",call.=FALSE)
    return(list(value=c(values,rep(0,length(conns)),base$plan$n),error=c(errors,rep(0,length(conns)+1L)),
      profiles=list(),traffic=list(keys=0,inputs=0,replies=0,relay_legs=0)))
  }
  groups<-prepared[[1]]$groups
  if(!all(vapply(prepared,function(x)identical(x$groups,groups),logical(1))))stop("Owners received different chain layouts",call.=FALSE)
  plan<-base$plan
  if(!is.null(prepared[[1]]$rows)) {
    rows<-vapply(prepared,`[[`,numeric(1),"rows")
    if(length(unique(rows))!=1L||!is.finite(rows[1])||rows[1]<plan$n)
      stop("Owners received different chain row layouts",call.=FALSE)
    plan$n<-rows[1]
  }
  run<-.vert_chain_groups(model,groups,lapply(prepared,`[[`,"scales"),conns,data,plan,fraction)
  values<-run$values;errors<-run$errors;profiles<-run$profiles;metrics<-run$traffic
  for(owner in prepared)for(id in names(owner$local_totals)) {
    if(id%in%names(values))stop("Duplicate local model total",call.=FALSE)
    total<-unlist(owner$local_totals[[id]])
    values[id]<-total[1];errors[id]<-total[2]
  }
  order<-as.character(seq_along(values))
  list(value=unname(values[order]),error=unname(errors[order]),profiles=profiles,traffic=metrics)
}

# Relays one planned chain between its owners: framed messages, the probe and
# release checks (all lanes verified before any total is used) and traffic.
.vert_chain_link <- function(conns,data,model,plan,prefix,id) {
  link<-new.env(parent=emptyenv())
  link$metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);link$profiles<-list()
  keysites<-setNames(names(conns),unlist(plan$keys))
  raw_final<-identical(prefix,"chain-")
  link$invoke<-function(site,action,request=list(),number=0L)
    .vert_model_call(conns[site],data,model,paste0(prefix,action),c(id,request),number)[[site]]
  link$relay<-function(reply,from,to,action,category) {
    key<-plan$keys[[to]];frame<-reply$messages[[key]]
    if(is.null(frame))stop("Missing planned chain message",call.=FALSE)
    width<-if(inherits(conns[[to]],"DSLiteConnection"))786432L else 131072L
    run<-.vert_relay_frame(frame,
      get=function(b)link$invoke(from,"get",list(peer=key),b)$value,
      put=function(number,value).vert_model_call(conns[to],data,model,paste0(prefix,"put-raw"),number=number,value=value),
      consume=function(tail)if(raw_final).vert_model_call(conns[to],data,model,paste0(prefix,action,"-last"),
        number=match(from,names(conns)),value=tail)[[to]] else
        link$invoke(to,action,list(peer=plan$keys[[from]],message=tail)),
      width=width,tail_size=if(raw_final)width else 131072L)
    link$metrics[[category]]<-link$metrics[[category]]+run$envelope_text_bytes
    link$metrics$relay_legs<-link$metrics$relay_legs+run$relay_leg_bytes
    run$reply
  }
  link$distribute<-function(replies,action,category) {
    out<-list()
    for(from in names(replies))for(key in names(replies[[from]]$messages))
      out[[length(out)+1L]]<-link$relay(replies[[from]],from,keysites[[key]],action,category)
    out
  }
  link$start<-function(request=list()) {
    begun<-setNames(lapply(names(conns),function(s)link$invoke(s,"begin",request)),names(conns))
    link$distribute(begun,"confirm","replies")
    link$distribute(setNames(lapply(names(conns),function(s)link$invoke(s,"keys")),names(conns)),"accept-keys","keys")
    begun
  }
  link$check<-function(evaluator,masked=FALSE) {
    left<-link$invoke(evaluator,"release");right<-alphas<-list();verified<-FALSE
    on.exit(if(!verified)for(s in names(conns))try(link$invoke(s,"checked",list(valid=FALSE)),silent=TRUE),add=TRUE)
    for(key in unlist(left$profile$names)) {
      owner<-keysites[[key]]
      r<-if(owner==evaluator)link$invoke(owner,"share") else link$relay(left,evaluator,owner,"share","replies")
      right[[key]]<-r$parts;alphas[[key]]<-r$alpha
    }
    totals<-.vert_open_chain(left$profile,left$parts,right,alphas,masked=masked)
    replies<-setNames(lapply(names(conns),function(s)link$invoke(s,"checked",list(valid=TRUE))),names(conns))
    link$distribute(replies,"ack","replies");verified<-TRUE
    link$profiles[[length(link$profiles)+1L]]<-left$profile
    totals
  }
  link$rows<-function(route,blocks)for(block in seq_len(blocks)) {
    for(stage in seq.int(2L,length(route))) {
      from<-route[stage-1L];to<-route[stage]
      link$relay(link$invoke(from,"upload"),from,to,"receive","inputs")
      if(stage<length(route))link$check(to)
    }
    link$invoke(tail(route,1),"accumulate")
    for(s in names(conns))link$invoke(s,"next-block")
  }
  link
}

# Runs planned single-vector chains (one local factor per owner and row) and
# returns their totals by output id, with the bound from fixed-point factors.
.vert_chain_groups <- function(model,groups,scales,conns,data,plan,fraction) {
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list();values<-errors<-numeric()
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
    link<-.vert_chain_link(conns,data,model,plan,"chain-",list(group=group))
    begun<-link$start(list(fraction=precision[group]))
    link$rows(route,begun[[1]]$blocks)
    value<-link$check(tail(route,1))
    metrics<-Map(`+`,metrics,link$metrics);profiles<-c(profiles,link$profiles)
    m<-length(route);unit<-2^(-precision[group]-1L)
    # Telescoping the product of m independently rounded factors, each <=1.
    error<-plan$n*m*unit*(1+unit)^(m-1L)*scale
    values[as.character(outputs)]<-value*scale
    errors[as.character(outputs)]<-error+8*m*.Machine$double.eps*abs(value*scale)
  }
  list(values=values,errors=errors,profiles=profiles,traffic=metrics)
}

# Joint admission with three or more owners (multi-owner specification, part 1,
# steps 1-8). Each chain ends at its counting owner; the client opens only
# masked values, relays each key holder's lane to it, and relays the owners'
# authenticated masks, counts and decisions. It never learns a count before
# the owners admit the model.
.vert_chain_admission <- function(conns,data,model,plan,prepared) {
  plan$counts<-lapply(prepared,`[[`,"counts")
  ready<-.vert_model_call(conns,data,model,"admission-plan",plan)
  chains<-ready[[1]]$chains
  if(!length(chains)||!all(vapply(ready,function(z)identical(z$chains,chains),logical(1))))
    stop("Owners derived different admission chains",call.=FALSE)
  keysites<-setNames(names(conns),unlist(plan$keys))
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list()
  for(chain in seq_along(chains)) {
    g<-chains[[chain]];route<-unlist(g$route);lanes<-length(route);counts<-unlist(g$counts)
    if(!setequal(route,names(conns))||anyDuplicated(route))stop("An admission chain must visit every owner once",call.=FALSE)
    link<-.vert_chain_link(conns,data,model,plan,"achain-",list(chain=chain))
    begun<-link$start()
    link$rows(route,begun[[1]]$blocks)
    masked<-link$check(route[lanes],masked=TRUE)
    if(length(masked)!=lanes*length(counts))stop("Incomplete admission release",call.=FALSE)
    last<-route[lanes]
    for(p in seq_len(lanes-1L)) {
      holder<-route[p]
      values<-unlist(lapply(seq_along(counts),function(i)list(masked[[(i-1L)*lanes+1L]],masked[[(i-1L)*lanes+1L+p]])),recursive=FALSE)
      ack<-link$invoke(holder,"values",list(residues=values))
      masks<-link$relay(ack,holder,last,"masks","replies")
      verified<-link$relay(masks,last,holder,"verify","replies")
      link$distribute(setNames(list(verified),holder),"counts","replies")
    }
    metrics<-Map(`+`,metrics,link$metrics);profiles<-c(profiles,link$profiles)
  }
  link<-.vert_chain_link(conns,data,model,plan,"achain-",list(chain=1L))
  decisions<-setNames(lapply(names(conns),function(s)link$invoke(s,"decide")),names(conns))
  replies<-link$distribute(decisions,"admit","replies")
  metrics<-Map(`+`,metrics,link$metrics)
  final<-Filter(function(z)isTRUE(z$done),replies)
  if(length(final)!=length(conns))stop("Owners did not complete the admission decision",call.=FALSE)
  rule<-unique(unlist(lapply(final,`[[`,"rule")));rule<-rule[nzchar(rule)]
  if(length(rule)||!all(vapply(final,function(z)isTRUE(z$admitted),logical(1))))
    stop("Joint model refused: ",paste(rule,collapse=", "),call.=FALSE)
  list(traffic=metrics,profiles=profiles)
}
