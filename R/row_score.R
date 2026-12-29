# Two-owner graph relay. No model rows or local columns enter this process.
.vert_row_score_pass <- function(base,coefficients,kind,data,conns,fraction,approximation) {
  model<-paste0("pass-",paste(format(openssl::rand_bytes(16)),collapse=""))
  on.exit(try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  request<-c(list(model=model,kind=kind,coefficients=as.list(coefficients),producer="row"),approximation)
  prepared<-.vert_model_call(conns,data,base$model,"pass",request)
  a<-names(conns)[1];b<-names(conns)[2];groups<-prepared[[a]]$groups;branches<-prepared[[a]]$branches
  if(!identical(groups,prepared[[b]]$groups)||!identical(branches,prepared[[b]]$branches)||prepared[[a]]$inputs!=prepared[[b]]$inputs)
    stop("Owners received different protected-row graphs",call.=FALSE)
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list();wire<-list()
  invoke<-function(site,action,request=list(),number=0L) {
    out<-.vert_model_call(conns[site],data,model,paste0("row-",action),request,number)[[site]]
    for(name in names(out$wire))wire[[name]]<<-(if(is.null(wire[[name]]))0 else wire[[name]])+out$wire[[name]]
    out
  }
  keysites<-setNames(names(conns),unlist(base$plan$keys))
  relay<-function(reply,from,to,action,category) {
    frame<-reply$messages[[base$plan$keys[[to]]]]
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
    if(!is.null(frame$blocks))for(k in seq_len(frame$blocks))send(invoke(from,"get",list(peer=base$plan$keys[[to]]),k)$value,k==frame$blocks)
    else send(frame$message,TRUE)
    .vert_model_call(conns[to],data,model,paste0("row-",action,"-last"),value=tail)[[to]]
  }
  distribute<-function(replies,action,category)for(from in names(replies))for(key in names(replies[[from]]$messages))
    relay(replies[[from]],from,keysites[[key]],action,category)
  begun<-setNames(lapply(names(conns),function(s)invoke(s,"begin",list(fraction=fraction))),names(conns))
  distribute(begun,"confirm","replies")
  for(lane in seq_len(begun[[1]]$key_lanes)) {
    keys<-setNames(lapply(names(conns),function(s)invoke(s,"keys")),names(conns))
    distribute(keys,"accept-keys","keys")
  }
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
    for(i in seq_len(prepared[[1]]$inputs))relay(invoke(b,"upload"),b,a,"input","inputs")
    check(a)
    for(branch in seq_along(branches)) {
      invoke(a,"combine")
      for(k in seq_along(groups))if(groups[[k]]$branch==branch&&groups[[k]]$owner==a)invoke(a,"evaluate",number=k-1L)
      if(isTRUE(branches[[branch]]$send)) {
        relay(invoke(a,"forward"),a,b,"receive","inputs")
        for(k in seq_along(groups))if(groups[[k]]$branch==branch&&groups[[k]]$owner==b)invoke(b,"evaluate",number=k-1L)
      }
      for(s in names(conns))invoke(s,"next")
    }
  }
  values<-errors<-numeric();unit<-2^(-fraction-1L)
  for(g in groups) {
    value<-check(g$owner);indices<-unlist(g$outputs)
    scale<-prepared[[b]]$input_scale*prepared[[a]]$branch_scales[[g$branch]]*unlist(prepared[[g$owner]]$output_scales)[indices]
    if(any(!is.finite(scale)|scale<=0))stop("Protected-row reconstruction exceeds numerical range",call.=FALSE)
    rank<-length(branches[[g$branch]]$inputs)
    aa<-unlist(prepared[[a]]$branch_amplitudes[[g$branch]])
    bb<-unlist(prepared[[b]]$input_amplitudes)[unlist(branches[[g$branch]]$inputs)]
    if(length(aa)!=rank||length(bb)!=rank||any(!is.finite(c(aa,bb))|c(aa,bb)<0|c(aa,bb)>1))
      stop("Invalid protected-factor magnitude bands",call.=FALSE)
    # Expand (a+u)(b+u)(c+u)-abc with |c|<=1, using the
    # owner's dyadic magnitude bounds for each individual factor.
    error<-base$plan$n*sum(unit*(aa*bb+aa+bb)+unit^2*(aa+bb+1)+unit^3)*scale
    values[as.character(indices)]<-value*scale
    errors[as.character(indices)]<-error+24*.Machine$double.eps*abs(value*scale)
  }
  function_error<-function_rounding<-numeric()
  for(fun in names(approximation$series)) {
    x<-prepared[[a]];y<-prepared[[b]]
    ea<-unlist(x$function_error[[fun]]);eb<-unlist(y$function_error[[fun]])
    aa<-unlist(x$function_amplitude[[fun]]);ab<-unlist(y$function_amplitude[[fun]])
    function_rounding[fun]<-sum(ea*ab+eb*aa+ea*eb+12*.Machine$double.eps*(aa+ea)*(ab+eb))
    function_error[fun]<-max(x$approximation[[fun]],y$approximation[[fun]])+function_rounding[fun]
  }
  profiles[[1]]$row_wire<-wire
  profiles[[1]]$producer<-"protected-row"
  order<-as.character(seq_along(values))
  list(value=unname(values[order]),error=unname(errors[order]),function_error=function_error,function_rounding=function_rounding,
    profiles=profiles,traffic=metrics)
}
