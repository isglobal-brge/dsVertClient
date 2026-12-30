.vert_row3_product_error <- function(a,b,c,u) {
  # Stable expansion of (a+u)(b+u)(c+u)(1+u)-abc. A zero band
  # denotes an exactly zero factor, whose quantization error is also zero.
  ua<-ifelse(a==0,0,u);ub<-ifelse(b==0,0,u);uc<-ifelse(c==0,0,u)
  ua*(b+ub)*(c+uc)*(1+u)+a*ub*(c+uc)*(1+u)+a*b*uc*(1+u)+a*b*c*u
}

# Three-owner protected-row relay (row spec 2, route C, B, A). No model rows or
# local columns enter this process; only planned totals are opened here.
.vert_row3_score_pass <- function(base,coefficients,kind,data,conns,fraction,approximation) {
  model<-paste0("pass-",paste(format(openssl::rand_bytes(16)),collapse=""))
  on.exit(try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  request<-c(list(model=model,kind=kind,coefficients=as.list(coefficients),producer="row"),approximation)
  started<-proc.time()[3]
  if(nzchar(Sys.getenv("DSVERT_ROW_TRACE")))message(sprintf("row3 %.2f pass request %d",started,nchar(.vert_token(request))))
  prepared<-.vert_model_call(conns,data,base$model,"pass",request)
  preparation<-proc.time()[3]-started
  sites<-names(conns);A<-sites[1];B<-sites[2];C<-sites[3]
  groups<-prepared[[A]]$groups;branches<-prepared[[A]]$branches;combos<-prepared[[A]]$combos
  for(s in sites)if(!identical(prepared[[s]]$groups,groups)||!identical(prepared[[s]]$branches,branches)||
      !identical(prepared[[s]]$combos,combos)||prepared[[s]]$inputs!=prepared[[A]]$inputs)
    stop("Owners received different protected-row graphs",call.=FALSE)
  quantization<-function(g,bits) {
    indices<-unlist(g$outputs);co<-combos[[g$combo]];members<-unlist(co$branches)
    bscale<-prepared[[B]]$branch_scales[[members[1]]]
    scale<-prepared[[C]]$input_scale*bscale*prepared[[A]]$combo_scales[[g$combo]]*unlist(prepared[[g$owner]]$output_scales)[indices]
    if(any(!is.finite(scale)|scale<=0))stop("Protected-row reconstruction exceeds numerical range",call.=FALSE)
    term<-0;count<-0L;u<-2^(-bits-1L)
    nodes<-!is.null(prepared[[A]]$combo_node_bands)&&!is.null(prepared[[B]]$branch_node_bands)
    for(j in seq_along(members)) {
      br<-branches[[members[j]]];aC<-unlist(prepared[[C]]$input_bands[unlist(br$inputs)])
      aA<-if(nodes)unlist(prepared[[A]]$combo_node_bands[[g$combo]][[j]]) else unlist(prepared[[A]]$combo_bands[[g$combo]])[j]
      aB<-if(nodes)unlist(prepared[[B]]$branch_node_bands[[members[j]]]) else unlist(prepared[[B]]$branch_bands[[members[j]]])
      if((nodes&&length(aA)!=prepared[[A]]$positions)||length(aB)!=length(aC)*length(aA)||any(!is.finite(c(aA,aB,aC))|c(aA,aB,aC)<0|c(aA,aB,aC)>1))
        stop("Invalid protected-factor magnitude bands",call.=FALSE)
      term<-term+sum(.vert_row3_product_error(rep(aA,each=length(aC)),aB,rep(aC,length(aA)),u))
      count<-count+length(aB)
    }
    slots<-base$plan$n*if(nodes)1 else prepared[[A]]$positions
    list(scale=scale,error=slots*term*(1+64*.Machine$double.eps*max(1,count))*scale)
  }
  target<-approximation$quantization_target
  if(!is.null(target)) {
    if(length(target)!=1L||!is.finite(target)||target<=0)stop("Invalid information quantization target",call.=FALSE)
    while(max(unlist(lapply(groups,function(g)quantization(g,fraction)$error)))>target) {
      fraction<-fraction+1L
      if(fraction>1024L)stop("Information precision exceeds numerical range",call.=FALSE)
    }
  }
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list()
  keys<-base$plan$keys;keysites<-setNames(sites,unlist(keys))
  invoke<-function(site,action,request=list(),number=0L) {
    if(nzchar(Sys.getenv("DSVERT_ROW_TRACE")))message(sprintf("row3 %.2f %s %s",proc.time()[3],site,action))
    .vert_model_call(conns[site],data,model,paste0("row-",action),request,number)[[site]]
  }
  relay<-function(reply,from,to,action,category) {
    frame<-reply$messages[[keys[[to]]]]
    if(is.null(frame))stop("Missing planned protected-row message",call.=FALSE)
    number<-0L;tail<-""
    send<-function(value,last) {
      metrics[[category]]<<-metrics[[category]]+nchar(value,type="bytes")
      metrics$relay_legs<<-metrics$relay_legs+2*nchar(value,type="bytes")
      width<-if(inherits(conns[[to]],"DSLiteConnection"))786432L else 131072L
      size<-nchar(value);at<-1L
      while(size-at+1L>if(last)width else 0L) {
        take<-min(width,size-at+1L-if(last)width else 0L);number<<-number+1L
        .vert_model_call(conns[to],data,model,"row-put-raw",number=number,value=substr(value,at,at+take-1L));at<-at+take
      }
      if(last)tail<<-substr(value,at,size)
    }
    if(!is.null(frame$blocks))for(k in seq_len(frame$blocks))send(invoke(from,"get",list(peer=keys[[to]]),k)$value,k==frame$blocks)
    else send(frame$message,TRUE)
    .vert_model_call(conns[to],data,model,paste0("row-",action,"-last"),
        number=match(from,sites),value=tail)[[to]]
  }
  distribute<-function(replies,action,category)for(from in names(replies))for(key in names(replies[[from]]$messages))
    relay(replies[[from]],from,keysites[[key]],action,category)
  begun<-setNames(lapply(sites,function(s)invoke(s,"begin",list(fraction=fraction))),sites)
  distribute(begun,"confirm","replies")
  for(lane in seq_len(begun[[1]]$key_lanes)) {
    k<-setNames(lapply(sites,function(s)invoke(s,"keys")),sites);distribute(k,"accept-keys","keys")
  }
  check<-function(evaluator) {
    left<-invoke(evaluator,"release");right<-alphas<-list();verified<-FALSE
    on.exit(if(!verified)for(s in sites)try(invoke(s,"checked",list(valid=FALSE)),silent=TRUE),add=TRUE)
    for(key in unlist(left$profile$names)) {
      owner<-keysites[[key]]
      r<-if(owner==evaluator)invoke(owner,"share") else relay(left,evaluator,owner,"share","replies")
      right[[key]]<-r$parts;alphas[[key]]<-r$alpha
    }
    totals<-.vert_open_chain(left$profile,left$parts,right,alphas)
    replies<-setNames(lapply(sites,function(s)invoke(s,"checked",list(valid=TRUE))),sites)
    distribute(replies,"ack","replies");verified<-TRUE
    profiles[[length(profiles)+1L]]<<-left$profile
    totals
  }
  for(block in seq_len(begun[[1]]$blocks)) {
    for(i in seq_len(prepared[[C]]$inputs))relay(invoke(C,"upload"),C,B,"input","inputs")
    check(B)
    for(b in seq_along(branches)) {
      invoke(B,"combine");relay(invoke(B,"forward"),B,A,"branch","inputs")
      for(s in sites)invoke(s,"next")
    }
    check(A)
    for(c in seq_along(combos)) {
      invoke(A,"combine2")
      for(k in seq_along(groups))if(groups[[k]]$combo==c&&groups[[k]]$owner==A)invoke(A,"evaluate",number=k-1L)
      for(dest in unlist(combos[[c]]$send)) {
        relay(invoke(A,"forward2",list(peer=keys[[dest]])),A,dest,"receive2","inputs")
        for(k in seq_along(groups))if(groups[[k]]$combo==c&&groups[[k]]$owner==dest)invoke(dest,"evaluate",number=k-1L)
      }
      for(s in sites)invoke(s,"next")
    }
  }
  values<-errors<-numeric()
  for(s in sites) {
    local<-prepared[[s]]$local_values
    if(length(intersect(names(values),names(local))))stop("Duplicate local model totals",call.=FALSE)
    for(k in names(local)) {
      values[k]<-local[[k]];errors[k]<-prepared[[s]]$local_errors[[k]]
    }
  }
  for(g in groups) {
    value<-check(g$owner);indices<-unlist(g$outputs);q<-quantization(g,fraction)
    values[as.character(indices)]<-value*q$scale
    errors[as.character(indices)]<-q$error+32*.Machine$double.eps*abs(value*q$scale)
  }
  # Per-row error of the evaluated separable functions: certified approximation
  # plus local Clenshaw rounding of the three role factors.
  function_error<-function_rounding<-numeric()
  for(fun in names(approximation$series)) {
    rank<-unlist(prepared[[A]]$ranks[[fun]]);r<-rank[1];L<-rank[2]
    eA<-unlist(prepared[[A]]$function_error[[fun]]);aA<-unlist(prepared[[A]]$function_amplitude[[fun]])
    eB<-matrix(unlist(prepared[[B]]$function_error[[fun]]),L,r);aB<-matrix(unlist(prepared[[B]]$function_amplitude[[fun]]),L,r)
    eC<-unlist(prepared[[C]]$function_error[[fun]]);aC<-unlist(prepared[[C]]$function_amplitude[[fun]])
    if(length(eA)!=r||length(eC)!=L)stop("Incomplete protected-factor error bands",call.=FALSE)
    rounding<-0
    for(m in seq_len(r))rounding<-rounding+sum((aA[m]+eA[m])*(aB[,m]+eB[,m])*(aC+eC)-aA[m]*aB[,m]*aC+
      12*.Machine$double.eps*(aA[m]+eA[m])*(aB[,m]+eB[,m])*(aC+eC))
    function_rounding[fun]<-rounding
    function_error[fun]<-max(vapply(sites,function(s)prepared[[s]]$approximation[[fun]],numeric(1)))+rounding
  }
  profiles[[1]]$producer<-"protected-row-three"
  order<-as.character(seq_along(values))
  list(value=unname(values[order]),error=unname(errors[order]),function_error=function_error,function_rounding=function_rounding,
    profiles=profiles,traffic=metrics,preparation_seconds=unname(preparation))
}
