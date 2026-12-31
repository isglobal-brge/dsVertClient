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
  request<-c(list(model=model,kind=kind,coefficients=as.list(coefficients),producer="row",adaptive_outputs=TRUE),approximation)
  started<-proc.time()[3]
  if(nzchar(Sys.getenv("DSVERT_ROW_TRACE")))message(sprintf("row3 %.2f pass request %d",started,nchar(.vert_token(request))))
  prepared<-.vert_model_call(conns,data,base$model,"pass",request)
  preparation<-proc.time()[3]-started
  sites<-names(conns)
  order<-prepared[[1L]]$site_order
  if(!is.null(order)) {
    order<-as.character(unlist(order,use.names=FALSE))
    if(length(order)!=3L||anyDuplicated(order)||!setequal(order,sites)||
       !all(vapply(prepared,function(z)identical(z$site_order,prepared[[1L]]$site_order),logical(1))))
      stop("Owners received different three-owner roles",call.=FALSE)
    sites<-order
  }
  A<-sites[1];B<-sites[2];C<-sites[3]
  groups<-prepared[[A]]$groups;branches<-prepared[[A]]$branches;combos<-prepared[[A]]$combos
  for(s in sites)if(!identical(prepared[[s]]$groups,groups)||!identical(prepared[[s]]$branches,branches)||
      !identical(prepared[[s]]$combos,combos)||!identical(prepared[[s]]$duplicates,prepared[[A]]$duplicates)||
      prepared[[s]]$inputs!=prepared[[A]]$inputs)
    stop("Owners received different protected-row graphs",call.=FALSE)
  known<-if(identical(kind,"score")) .vert_row3_nb_constant(base,coefficients,approximation,prepared) else NULL
  if(!is.null(known)) {
    fe<-.vert_row3_function_error(prepared,sites,names(approximation$series))
    fe$error<-fe$error+known$constant_error;fe$rounding<-fe$rounding+known$constant_error
    known$constant_error<-NULL
    return(c(known,list(function_error=fe$error,function_rounding=fe$rounding,profiles=list(),
      traffic=list(keys=0,inputs=0,replies=0,relay_legs=0),preparation_seconds=unname(preparation))))
  }
  quantization<-function(g,bits) {
    indices<-unlist(g$outputs);co<-combos[[g$combo]];members<-unlist(co$branches)
    bscale<-prepared[[B]]$branch_scales[[members[1]]]
    scale<-prepared[[C]]$input_scale*bscale*prepared[[A]]$combo_scales[[g$combo]]*unlist(prepared[[g$owner]]$output_scales)[indices]
    if(any(!is.finite(scale)|scale<=0))stop("Protected-row reconstruction exceeds numerical range",call.=FALSE)
    term<-rounding<-0;count<-0L;u<-2^(-bits-1L)
    nodes<-!is.null(prepared[[A]]$combo_node_bands)&&!is.null(prepared[[B]]$branch_node_bands)
    for(j in seq_along(members)) {
      br<-branches[[members[j]]];aC<-unlist(prepared[[C]]$input_bands[unlist(br$inputs)])
      aA<-if(nodes)unlist(prepared[[A]]$combo_node_bands[[g$combo]][[j]]) else unlist(prepared[[A]]$combo_bands[[g$combo]])[j]
      aB<-if(nodes)unlist(prepared[[B]]$branch_node_bands[[members[j]]]) else unlist(prepared[[B]]$branch_bands[[members[j]]])
      if((nodes&&length(aA)!=prepared[[A]]$positions)||length(aB)!=length(aC)*length(aA)||any(!is.finite(c(aA,aB,aC))|c(aA,aB,aC)<0|c(aA,aB,aC)>1))
        stop("Invalid protected-factor magnitude bands",call.=FALSE)
      term<-term+sum(.vert_row3_product_error(rep(aA,each=length(aC)),aB,rep(aC,length(aA)),u))
      if(identical(kind,"moments")) {
        # Rank-one moments use at most two single-factor design columns and
        # one existing weight factor per owner. Charge their local products
        # against absolute bands, including cancellation in the final total.
        gamma<-16*.Machine$double.eps/(1-16*.Machine$double.eps)
        rounding<-rounding+gamma*sum(rep(aA,each=length(aC))*aB*rep(aC,length(aA)))
      }
      count<-count+length(aB)
    }
    slots<-base$plan$n*if(nodes)1 else prepared[[A]]$positions
    list(scale=scale,error=slots*(term+rounding)*(1+64*.Machine$double.eps*max(1,count))*scale)
  }
  target<-approximation$quantization_target
  if(!is.null(target)) {
    if(length(target)!=1L||!is.finite(target)||target<=0)stop("Invalid information quantization target",call.=FALSE)
    while(max(unlist(lapply(groups,function(g)quantization(g,fraction)$error)))>target) {
      fraction<-fraction+1L
      if(fraction>1024L)stop("The information error bound exceeds the available numerical range. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    }
  }
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0);profiles<-list()
  keys<-base$plan$keys[sites];keysites<-setNames(sites,unlist(keys))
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
      # One literal carries the frame. 960 KiB leaves over 16 KiB for its
      # header below rly's 1e6-character substring boundary, with fewer parses.
      width<-if(inherits(conns[[to]],"DSLiteConnection"))983040L else 131072L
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
  adjusted<-lapply(begun,`[[`,"groups")
  if(any(lengths(adjusted)>0L)) {
    if(any(lengths(adjusted)==0L)||!all(vapply(adjusted,identical,logical(1),y=adjusted[[1L]])))
      stop("Owners received different output subdivisions",call.=FALSE)
    if(!identical(.vert_row3_group_totals(groups),.vert_row3_group_totals(adjusted[[1L]])))
      stop("Output subdivision changed the requested totals",call.=FALSE)
    groups<-adjusted[[1L]]
  }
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
  duplicates<-prepared[[A]]$duplicates
  for(k in names(duplicates)) {
    from<-as.character(duplicates[[k]])
    if(!from%in%names(values)||k%in%names(values))stop("Invalid repeated protected total",call.=FALSE)
    values[k]<-values[from];errors[k]<-errors[from]
  }
  fe<-.vert_row3_function_error(prepared,sites,names(approximation$series))
  profiles[[1]]$producer<-"protected-row-three"
  order<-as.character(seq_along(values))
  list(value=unname(values[order]),error=unname(errors[order]),function_error=fe$error,function_rounding=fe$rounding,
    profiles=profiles,traffic=metrics,preparation_seconds=unname(preparation))
}

.vert_row3_group_totals <- function(groups)
  unlist(lapply(groups,function(g)paste(g$combo,g$owner,unlist(g$outputs),sep="/")),use.names=FALSE)

.vert_row3_moments <- function(base,names,conns,data,fraction) {
  values<-errors<-numeric();profiles<-list()
  traffic<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  sites<-names(conns)
  columns<-c(base$plan$columns,base$plan$ipw$columns[-1L])
  counts<-vapply(sites,function(s)sum(vapply(columns,function(col)identical(col$site,s),logical(1))),integer(1))
  # Rank-one moments have no predictor rectangle. Put the largest local
  # column block last, where many outputs share each forwarded factor.
  site_order<-as.list(sites[order(counts,seq_along(sites))])
  # Single-owner moments have the same weight-term pattern. Keep them
  # together so a batch does not repeat those branches around cross moments.
  cross<-vapply(names,function(label) {
    if(!grepl("^[0-9]+:[0-9]+$",label))return(FALSE)
    at<-as.integer(strsplit(label,":",fixed=TRUE)[[1]])
    length(unique(vapply(base$plan$columns[at],`[[`,character(1),"site")))>1L
  },logical(1))
  ordered<-order(cross,seq_along(names))
  for(ids in unname(split(ordered,(seq_along(ordered)-1L)%/%24L))) {
    z<-.vert_row3_score_pass(base,numeric(),"moments",data,conns,fraction,
      list(outputs=as.list(ids),series=list(),site_order=site_order))
    if(length(z$value)!=length(ids))stop("Incomplete row moment result",call.=FALSE)
    values[names[ids]]<-z$value;errors[names[ids]]<-z$error
    profiles<-c(profiles,z$profiles);traffic<-Map(`+`,traffic,z$traffic)
  }
  list(values=values[names],errors=errors[names],profiles=profiles,traffic=traffic)
}

# Keep only a small number of complete-cohort information accumulators live.
# Group by the middle owner's pre-column so each batch shares forwarded rows.
.vert_row3_information_groups <- function(base,sites,width=48L) {
  cols<-base$columns[-1L]
  if(attr(base$recipe$terms,"intercept"))cols<-c(list(list(site=sites[1L],factors=list())),cols)
  owner<-vapply(cols,`[[`,character(1),"site")
  real<-vapply(cols,function(col)length(col$factors)>0L,logical(1))
  family<-unlist(lapply(seq_along(cols),function(i)vapply(seq_len(i),function(j) {
    at<-c(i,j);at<-at[real[at]]
    if(any(owner[at]==sites[3L])&&any(owner[at]==sites[2L]))at[owner[at]==sites[2L]][1L] else 0L
  },integer(1))),use.names=FALSE)
  # With larger cohorts, combining middle-owner products adds padded node
  # positions and enlarges the native buffers. Keep each product family in
  # its own bounded requests; every information total still appears once.
  n<-base$plan$n
  if(is.null(n))n<-base$moments$n
  if(length(n)==1L&&is.finite(n)&&n>=8192L) {
    width<-min(width,24L)
    # The producer shares a forwarded row between totals with the same
    # first-owner pre-product and recipient. Group those totals together and
    # bound the retained combinations independently of the output count.
    route<-unlist(lapply(seq_along(cols),function(i)vapply(seq_len(i),function(j) {
      at<-c(i,j);at<-at[real[at]]
      recipient<-if(any(owner[at]==sites[3L]))sites[3L] else
        if(any(owner[at]==sites[2L]))sites[2L] else sites[1L]
      pre<-if(recipient!=sites[1L])sort(at[owner[at]==sites[1L]]) else integer()
      paste(paste(pre,collapse=","),recipient,sep="/")
    },character(1))),use.names=FALSE)
    groups<-list()
    for(ids in split(seq_along(family),family)) {
      ids<-ids[order(route[ids],ids)]
      group<-integer();keys<-character()
      for(id in ids) {
        if(length(group)>=width||(!(route[id]%in%keys)&&length(keys)>=6L)) {
          groups[[length(groups)+1L]]<-group;group<-integer();keys<-character()
        }
        group<-c(group,id);keys<-unique(c(keys,route[id]))
      }
      if(length(group))groups[[length(groups)+1L]]<-group
    }
    return(groups)
  }
  # Put equal middle-owner products together, then fill complete batches.
  # A separate partly empty batch per product repeats all input uploads and
  # probes. The server packs more nodes when a batch spans several products,
  # keeping its live forwarded-row budget unchanged.
  ids<-unlist(split(seq_along(family),family),use.names=FALSE)
  unname(split(ids,(seq_along(ids)-1L)%/%width))
}

.vert_row3_information_piece <- function(base,coefficients,data,conns,fraction,approximation,outputs,kind="information") {
  approximation$outputs<-as.list(outputs)
  .vert_row3_score_pass(base,coefficients,kind,data,conns,fraction,approximation)
}

.vert_row3_information <- function(base,coefficients,data,conns,fraction,approximation,kind="information") {
  sites<-if(is.null(approximation$site_order))names(conns) else as.character(unlist(approximation$site_order))
  q<-length(coefficients);triangle<-q*(q+1L)/2L
  family<-base$plan$family;mapping<-NULL
  if(is.null(family)||identical(family,"binomial")) {
    groups<-.vert_row3_information_groups(base,sites);count<-triangle
  } else if(identical(family,"negative.binomial")) {
    count<-2L*triangle+2L*q+3L;mapping<-seq_len(count)
    if(isTRUE(attr(base$recipe$terms,"intercept")==1L)) {
      # Multiplication by the intercept is the identity. Both linear blocks
      # and their scalar intercept totals already occur in the two triangles.
      first<-seq_len(q)*(seq_len(q)-1L)/2L+1L
      mapping[2L*triangle+seq_len(q)]<-triangle+first
      mapping[2L*triangle+q+seq_len(q)]<-first
      mapping[2L*triangle+2L*q+1:2]<-c(1L,triangle+1L)
    }
    information<-unique(mapping[c(seq_len(triangle),2L*triangle+q+seq_len(q),count-2L)])
    mean<-unique(mapping[c(triangle+seq_len(triangle),2L*triangle+seq_len(q),count-1:0)])
    # Separate function families so a lighter mean series does not inherit
    # the information series' precision or repeat its inputs in mixed batches.
    groups<-unlist(lapply(list(information,mean),function(ids)
      unname(split(ids,(seq_along(ids)-1L)%/%24L))),recursive=FALSE,use.names=FALSE)
  } else {
    count<-switch(family,ordinal=(q-1L)*q/2L+q*length(approximation$cutpoints),
      survival=((q-1L)*q/2L+q*length(approximation$periods))*if(kind=="observed")2L else 1L)
    # Encrypted output accumulators dominate scratch for multi-function
    # information. Bound their number independently of periods or columns.
    ids<-seq_len(count);groups<-unname(split(ids,(ids-1L)%/%16L))
  }
  if(is.null(mapping))mapping<-seq_len(count)
  if(!identical(as.numeric(sort(unlist(groups,use.names=FALSE))),as.numeric(sort(unique(mapping)))))stop("Incomplete information plan",call.=FALSE)
  values<-errors<-rep(NA_real_,count);profiles<-list();metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  preparation<-0;fe<-fr<-NULL
  for(k in seq_along(groups)) {
    message("Information batch ",k," of ",length(groups),".")
    ids<-groups[[k]]
    z<-if(identical(kind,"information"))
      .vert_row3_information_piece(base,coefficients,data,conns,fraction,approximation,ids) else
      .vert_row3_information_piece(base,coefficients,data,conns,fraction,approximation,ids,kind)
    if(length(z$value)!=length(ids)||length(z$error)!=length(ids))stop("Incomplete information batch",call.=FALSE)
    values[ids]<-z$value;errors[ids]<-z$error;profiles<-c(profiles,z$profiles)
    metrics<-Map(`+`,metrics,z$traffic);preparation<-preparation+z$preparation_seconds
    fe<-if(is.null(fe))z$function_error else pmax(fe,z$function_error)
    fr<-if(is.null(fr))z$function_rounding else pmax(fr,z$function_rounding)
  }
  list(value=values[mapping],error=errors[mapping],function_error=fe,function_rounding=fr,profiles=profiles,
    traffic=metrics,preparation_seconds=preparation)
}

.vert_row3_function_error <- function(prepared,sites,funs) {
  A<-sites[1];B<-sites[2];C<-sites[3]
  # Per-row error of the evaluated separable functions: certified approximation
  # plus local Clenshaw rounding of the three role factors.
  function_error<-function_rounding<-numeric()
  for(fun in funs) {
    rank<-unlist(prepared[[A]]$ranks[[fun]]);r<-rank[1];L<-rank[2]
    eA<-unlist(prepared[[A]]$function_error[[fun]]);aA<-unlist(prepared[[A]]$function_amplitude[[fun]])
    eB<-matrix(unlist(prepared[[B]]$function_error[[fun]]),L,r);aB<-matrix(unlist(prepared[[B]]$function_amplitude[[fun]]),L,r)
    eC<-unlist(prepared[[C]]$function_error[[fun]]);aC<-unlist(prepared[[C]]$function_amplitude[[fun]])
    if(length(eA)!=r||length(eC)!=L)stop("Incomplete protected-factor error bands",call.=FALSE)
    rounding<-0
    for(m in seq_len(r))rounding<-rounding+sum((aA[m]+eA[m])*(aB[,m]+eB[,m])*(aC+eC)-aA[m]*aB[,m]*aC+
      12*.Machine$double.eps*(aA[m]+eA[m])*(aB[,m]+eB[,m])*(aC+eC))
    predictor<-sum(vapply(sites,function(s) {
      e<-prepared[[s]]$predictor_error[[fun]];if(is.null(e))0 else e
    },numeric(1)))
    function_rounding[fun]<-rounding+predictor
    function_error[fun]<-max(vapply(sites,function(s)prepared[[s]]$approximation[[fun]],numeric(1)))+rounding+predictor
  }
  list(error=function_error,rounding=function_rounding)
}

# At an unweighted, offset-free NB intercept model, all link factors are
# public constants. Reuse the admitted first/cross moments for the link totals;
# gamma/digamma/saturated totals still come from the response owner.
.vert_row3_nb_constant <- function(base,coefficients,approximation,prepared) {
  if(!identical(base$plan$family,"negative.binomial")||is.null(base$plan$offsets)||
     length(base$plan$offsets)||!is.null(base$plan$weight)||any(coefficients[-1L]!=0)||
     any(vapply(prepared,function(z)is.null(z$constant_factors),logical(1))))return(NULL)
  p<-length(coefficients);values<-errors<-numeric()
  for(z in prepared)for(k in names(z$local_values)) {
    if(k%in%names(values))stop("Duplicate local model totals",call.=FALSE)
    values[k]<-z$local_values[[k]];errors[k]<-z$local_errors[[k]]
  }
  if(!all(as.character(p+4:8)%in%names(values)))return(NULL)
  scalar<-function(fun) {
    a<-unlist(prepared[[1]]$constant_factors[[fun]]);c<-unlist(prepared[[3]]$constant_factors[[fun]])
    b<-matrix(unlist(prepared[[2]]$constant_factors[[fun]]),length(c),length(a))
    operations<-length(c)+length(a)+4L;u<-operations*.Machine$double.eps
    list(value=sum(a*colSums(b*c)),error=if(u<1)u/(1-u)*sum(abs(a)*colSums(abs(b*c))) else Inf)
  }
  m<-base$moments;names<-vapply(base$columns,`[[`,character(1),"name");y<-names[1];x<-names[-1]
  theta<-approximation$theta;ysum<-m$mass*m$center[y]
  first<-c(m$mass,m$mass*m$center[x]);xy<-c(ysum,m$scatter[x,y]+m$mass*m$center[x]*m$center[y])
  mean<-scalar("mean");softplus<-scalar("softplus");q<-mean$value;sp<-softplus$value;mass<-ysum+theta*m$mass
  raw<-attr(m,"raw.error");mass_error<-if(is.null(raw))0 else raw$mass
  first_error<-if(is.null(raw))rep(0,p) else c(mass_error,raw$first[x])
  y_error<-if(is.null(raw))0 else raw$first[y]
  # Affine admission releases these raw moments with component enclosures.
  # Reconstructing their first/cross totals and multiplying constant links
  # must charge those enclosures, including the mass in theta*mass.
  eps<-16*.Machine$double.eps
  first_error<-first_error+eps*abs(first)
  xy_error<-.vert_xy_error(m,y,x,TRUE)+eps*c(abs(ysum),abs(m$scatter[x,y])+abs(m$mass*m$center[x]*m$center[y]))
  total_error<-y_error+abs(theta)*mass_error+eps*(abs(ysum)+abs(theta*m$mass))
  values['1']<-mass*sp;values[as.character(1L+seq_len(p))]<-q*(xy+theta*first)
  values[as.character(p+2L)]<-m$mass*sp;values[as.character(p+3L)]<-mass*q
  errors['1']<-abs(sp)*total_error+eps*abs(mass*sp)
  errors[as.character(1L+seq_len(p))]<-abs(q)*(xy_error+abs(theta)*first_error)+eps*abs(q)*(abs(xy)+abs(theta*first))
  errors[as.character(p+2L)]<-abs(sp)*mass_error+eps*abs(m$mass*sp)
  errors[as.character(p+3L)]<-abs(q)*total_error+eps*abs(mass*q)
  order<-as.character(seq_len(p+8L));list(value=unname(values[order]),error=unname(errors[order]),
    constant_error=c(mean=mean$error,softplus=softplus$error))
}
