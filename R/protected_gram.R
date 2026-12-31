# Exact unsigned bignum operations; conversion to double occurs only after the
# complete batch (including its probe) has passed every consistency check.
.vert_scaled_integer <- function(v,fraction,negative=FALSE) {
  bn<-openssl::bignum
  if(v==bn("0"))return(0)
  drop<-max(0L,floor((nchar(as.character(v))-1)*log2(10))-52L)
  divisor<-bn("2")^drop
  while(v%/%divisor>bn("9007199254740991")) {drop<-drop+1L;divisor<-divisor*bn("2")}
  q<-v%/%divisor;r<-v%%divisor
  if(drop>0L&&(r*bn("2")>divisor||(r*bn("2")==divisor&&q%%bn("2")==bn("1"))))q<-q+bn("1")
  value<-as.double(q)*2^(drop-2*fraction)
  if(negative)-value else value
}

.vert_open_cross <- function(profile, left, right, alpha, masked=FALSE) {
  bn<-openssl::bignum;one<-bn("1");two<-bn("2")
  q<-lapply(profile$q,bn);t<-lapply(profile$t,bn);count<-as.integer(profile$outputs)
  lanes<-length(t);residues<-replicate(count,list(),simplify=FALSE)
  if(length(alpha)!=lanes)stop("Incomplete cross-sum check",call.=FALSE)
  decode<-function(a,b,q,t) {
    a<-bn(a);b<-bn(b)
    if(a>=q||b>=q)stop("Invalid cross-sum contribution",call.=FALSE)
    z<-((a+b)*t)%%q
    if(z>q%/%two) (z%%t+t-q%%t)%%t else z%%t
  }
  for(l in seq_len(lanes)) {
    a<-bn(as.character(alpha[[l]]))
    if(a==bn("0")||a>=t[[l]])stop("Invalid consistency multiplier",call.=FALSE)
    parts<-list(left$main[[l]],left$check[[l]],right$main[[l]],right$check[[l]])
    if(any(lengths(parts)!=count+1L))stop("Incomplete cross-sum release",call.=FALSE)
    for(i in seq_len(count+1L)) {
      scale<-if(is.null(profile$scale))bn("1") else bn(profile$scale[[l]])
      inv<-openssl::bignum_mod_inv(scale,t[[l]])
      v<-(decode(parts[[1]][[i]],parts[[3]][[i]],q[[l]],t[[l]])*inv)%%t[[l]]
      c<-(decode(parts[[2]][[i]],parts[[4]][[i]],q[[l]],t[[l]])*inv)%%t[[l]]
      if(c!=(v*a)%%t[[l]])stop("Cross-sum consistency check failed",call.=FALSE)
      if(i<=count)residues[[i]][[l]]<-if(is.null(profile$slot_multiplier))v else (v*bn(as.character(profile$slot_multiplier)))%%t[[l]]
    }
  }
  if(masked)return(lapply(residues,function(r)as.list(vapply(r,as.double,numeric(1)))))
  bound<-bn(profile$bound)
  vapply(residues,function(r) {
    v<-bn("0");modulus<-one
    for(l in seq_len(lanes)) {
      d<-((r[[l]]+t[[l]]-v%%t[[l]])*openssl::bignum_mod_inv(modulus%%t[[l]],t[[l]]))%%t[[l]]
      v<-v+d*modulus;modulus<-modulus*t[[l]]
    }
    if(modulus<=two*bound)stop("Insufficient cross-sum integer capacity",call.=FALSE)
    negative<-v>modulus%/%two
    if(negative)v<-modulus-v
    if(v>bound)stop("Cross-sum result exceeds its bound",call.=FALSE)
    .vert_scaled_integer(v,profile$fraction,negative)
  },numeric(1))
}

.vert_model_call <- function(conns,data,model,action,request=list(),number=0L,value=NULL) {
  if(is.null(value))value<-.vert_token(request)
  send<-function(action,value,number) {
    if(nchar(value,type="bytes")>1024L&&(action%in%c("argument","row-put-raw","chain-put-raw")||
       ((startsWith(action,"row-")||startsWith(action,"chain-"))&&endsWith(action,"-last")))) {
      header<-.vert_token(list(data=data,model=model,action=action,number=as.integer(number)))
      return(.vert_request(conns,call("vertModelDS",paste0(sprintf("%08d",nchar(header,type="bytes")),header,value))))
    }
    expr<-call("vertModelDS",data=data,model=model,action=action,number=as.integer(number),value=value)
    # Opal's parser refuses an empty string literal; the server's value
    # defaults to "", so an empty payload is simply left out.
    if(!nzchar(value))expr$value<-NULL
    .vert_request(conns,expr)
  }
  if(action%in%c("pass","bands","series")&&nchar(value,type="bytes")>131072L) {
    at<-seq.int(1L,nchar(value),by=131072L)
    for(i in seq_along(at))send("argument",substr(value,at[i],at[i]+131071L),i)
    value<-""
  }
  # End with the opaque payload so deparsing and strict expression lexers
  # need no trailing control argument after a large literal. Names are unchanged.
  send(action,value,number)
}

.vert_pairs <- function(keys) {
  sites<-names(keys)
  if(length(sites)==2L)return(list(sites,rev(sites)))
  utils::combn(sites,2L,simplify=FALSE)
}

.vert_cross_run <- function(conns,data,model,plan,direction,fraction,admission=FALSE) {
  sites<-.vert_pairs(plan$keys)[[direction]];owner<-sites[1];evaluator<-sites[2]
  invoke<-function(site,action,request=list(),number=0L,value=NULL)
    .vert_model_call(conns[site],data,model,action,c(list(direction=direction,admission=admission),request),number,value)[[site]]
  metrics<-list(keys=0,inputs=0,replies=0,relay_legs=0)
  # rly 1.7.8 uses substring(text, position) with R's default last=1e6.
  # Keep a complete DSLite expression below that boundary, without changing
  # its strict translator. Remote connectors retain their established frame.
  frame<-if(all(vapply(conns[sites],inherits,logical(1),what="DSLiteConnection")))786432L else 131072L
  relay<-function(reply,from,to,action,kind,number=0L) {
    bytes<-0;put<-0L
    # Final fragments stay in the existing opaque encoding and travel with
    # the consuming operation, avoiding another request and base64 layer.
    tail<-frame
    send<-function(value,last=FALSE) {
      bytes<<-bytes+nchar(value,type="bytes")
      size<-nchar(value,type="bytes");start<-1L
      while(size-start+1L>if(last)tail else 0L) {
        take<-min(frame,size-start+1L-if(last)tail else 0L)
        put<<-put+1L
        invoke(to,"put",number=put,value=substr(value,start,start+take-1L))
        start<-start+take
      }
      if(last)invoke(to,paste0(action,"-last"),number=number,value=substr(value,start,size))
    }
    if(!is.null(reply$blocks)) {
      for(i in seq_len(reply$blocks)) {
        result<-send(invoke(from,"get",number=i)$value,last=i==reply$blocks)
      }
    } else result<-send(reply$message,last=TRUE)
    metrics[[kind]]<<-metrics[[kind]]+bytes
    metrics$relay_legs<<-metrics$relay_legs+2*bytes
    result
  }
  begun<-.vert_model_call(conns[sites],data,model,"begin",list(direction=direction,admission=admission,fraction=fraction))
  started<-proc.time()[3]
  while(any(vapply(begun,function(x)isTRUE(x$pending),logical(1)))) {
    if(proc.time()[3]-started>30)stop("A previous verification is still pending; ask the server administrators to review the interrupted check",call.=FALSE)
    Sys.sleep(.05)
    for(s in names(begun)[vapply(begun,function(x)isTRUE(x$pending),logical(1))])
      begun[[s]]<-invoke(s,"begin",list(fraction=fraction))
  }
  if(!identical(begun[[1]]$profile,begun[[2]]$profile)||!identical(begun[[1]]$spec,begun[[2]]$spec))
    stop("Owners did not agree on the cross-sum plan",call.=FALSE)
  for(s in sites)relay(begun[[s]],s,setdiff(sites,s),"confirm","replies")
  profile<-begun[[owner]]$profile;spec<-begun[[owner]]$spec
  for(l in seq_along(profile$t)) {
    relay(invoke(owner,"keys",number=l-1L),owner,evaluator,"accept-keys","keys",l-1L)
  }
  uploads<-profile$uploads
  if(is.null(uploads))uploads<-length(spec$Inputs)*ceiling(plan$n/8192)
  for(i in seq_len(uploads))
    relay(invoke(owner,"upload"),owner,evaluator,"add","inputs")
  left<-invoke(evaluator,"finish")
  right<-relay(left,evaluator,owner,"share","replies")
  checked<-FALSE
  on.exit(if(!checked)for(s in sites)try(invoke(s,"checked",list(valid=FALSE)),silent=TRUE))
  totals<-.vert_open_cross(profile,left$parts,right$parts,right$alpha,masked=admission)
  a<-.vert_model_call(conns[sites],data,model,"checked",list(direction=direction,admission=admission,valid=TRUE))
  for(s in sites)relay(a[[s]],s,setdiff(sites,s),"ack","replies")
  if(admission) {
    verified<-invoke(owner,"verify-counts",list(residues=totals))
    masks<-relay(verified,owner,evaluator,"reveal-counts","replies")
    counts<-relay(masks,evaluator,owner,"unmask-counts","replies")
    relay(counts,owner,evaluator,"receive-counts","replies")
    completed<-setNames(lapply(sites,function(s)invoke(s,"finish-counts")),sites)
    for(s in sites)relay(completed[[s]],s,setdiff(sites,s),"ack-counts","replies")
    totals<-numeric()
  }
  checked<-TRUE
  if(!admission)names(totals)<-vapply(spec$Totals,`[[`,character(1),"Name")
  list(totals=totals,metrics=metrics,profile=profile,spec=spec)
}

.vert_model_recipe <- function(formula, schemas) {
  if(is.character(formula))formula<-stats::as.formula(formula,env=baseenv())
  if(!inherits(formula,"formula"))stop("Supply a formula",call.=FALSE)
  terms<-stats::terms(formula)
  expressions<-as.list(attr(terms,"variables"))[-1L]
  source<-function(e) {
    if(is.symbol(e)) {
      name<-as.character(e);sites<-names(schemas)[vapply(schemas,function(x)name%in%x$columns,logical(1))]
      if(length(sites)!=1L)stop("Column ",name," is missing or ambiguous; use server$column",call.=FALSE)
      return(list(site=sites,text=name))
    }
    if(is.call(e)&&identical(e[[1]],quote(`$`))) {
      s<-as.character(e[[2]]);v<-as.character(e[[3]])
      if(!s%in%names(schemas)||!v%in%schemas[[s]]$columns)stop("Unknown qualified column",call.=FALSE)
      return(list(site=s,text=v))
    }
    if(is.atomic(e))return(list(site=character(),text=deparse(e)))
    if(!is.call(e))stop("Invalid formula expression",call.=FALSE)
    args<-lapply(as.list(e)[-1L],source);sites<-unique(unlist(lapply(args,`[[`,"site")))
    if(length(sites)>1L)stop("A transformed expression must be local to one owner",call.=FALSE)
    values<-lapply(args,function(x)parse(text=x$text)[[1]])
    names(values)<-names(as.list(e)[-1L])
    list(site=sites,text=paste(deparse(as.call(c(list(e[[1]]),values))),collapse=""))
  }
  expr<-lapply(seq_along(expressions),function(i) {
    s<-source(expressions[[i]]);if(!length(s$site))s$site<-names(schemas)[1]
    c(list(id=paste0("e",i),label=paste(deparse(expressions[[i]]),collapse="")),s)
  })
  list(formula=formula,terms=terms,expressions=expr)
}

.vert_expand_columns <- function(recipe, prepared) {
  expr<-recipe$expressions;terms<-recipe$terms
  metadata<-function(i)prepared[[expr[[i]]$site]]$expressions[[expr[[i]]$id]]
  columns<-list();response<-attr(terms,"response")
  if(response) {
    if(length(metadata(1)$one)!=1L||isTRUE(metadata(1)$factor))stop("The Gaussian response must be numeric",call.=FALSE)
    columns<-list(list(name=expr[[1]]$label,site=expr[[1]]$site,factors=list(list(id="e1",site=expr[[1]]$site,code=1L,column=1L))))
    offsets<-if(identical(recipe$family,"gaussian"))c(attr(terms,"offset"),recipe$offset) else integer()
    if(length(offsets)) {
      components<-list(list(coef=1,factors=columns[[1]]$factors))
      for(i in offsets) {
        if(isTRUE(metadata(i)$factor)||length(metadata(i)$one)!=1L)stop("Offsets must be numeric columns",call.=FALSE)
        components[[length(components)+1L]]<-list(coef=-1,factors=list(
          list(id=expr[[i]]$id,site=expr[[i]]$site,code=1L,column=1L)))
      }
      columns[[1]]$components<-components
    }
  }
  f<-attr(terms,"factors")
  if(length(f)&&attr(terms,"intercept")==0L) {
    factors<-which(vapply(seq_along(expr),function(i)isTRUE(metadata(i)$factor),logical(1)))
    for(j in seq_len(ncol(f))) {
      candidates<-intersect(which(f[,j]!=0),factors)
      if(length(candidates)) {f[candidates[1],j]<-2L;break}
    }
  }
  if(length(f))for(j in seq_len(ncol(f))) {
    rows<-which(f[,j]!=0)
    sites<-unique(vapply(expr[rows],`[[`,character(1),"site"))
    choices<-lapply(rows,function(i)seq_along(metadata(i)[[if(f[i,j]==1L)"one" else "two"]]))
    grid<-expand.grid(choices)
    for(k in seq_len(nrow(grid))) {
      names<-vapply(seq_along(rows),function(a) {
        i<-rows[a];paste0(expr[[i]]$label,metadata(i)[[if(f[i,j]==1L)"one" else "two"]][[grid[k,a]]])
      },character(1))
      columns[[length(columns)+1L]]<-list(name=paste(names,collapse=":"),site=if(length(sites)==1L)sites else "joint",
        factors=lapply(seq_along(rows),function(a)list(id=expr[[rows[a]]]$id,site=expr[[rows[a]]]$site,
          code=as.integer(f[rows[a],j]),column=as.integer(grid[k,a]))))
    }
  }
  columns
}

.vert_gram_cache <- new.env(parent=emptyenv())

# Released score moments may serve a later fit after fresh preparation and
# admission. Keep a bounded, process-local cache; never cache native state,
# shares, masks or session keys. Oversized entries simply run normally.
.vert_score_cache <- new.env(parent=emptyenv())
.vert_score_signature <- function(plan,coordinates,definitions,cohort,fraction) {
  plan$session<-NULL
  digest::digest(list(plan=plan,coordinates=coordinates,definitions=definitions,
    cohort=cohort,fraction=fraction),algo="sha256")
}
.vert_save_score_moments <- function(moments) {
  key<-attr(moments,"score.signature")
  if(is.null(key))return(invisible(NULL))
  limit<-16*1024^2
  if(as.numeric(object.size(moments))>limit)return(invisible(NULL))
  .vert_score_cache[[key]]<-moments
  keys<-setdiff(ls(.vert_score_cache,all.names=TRUE),key)
  size<-function()sum(vapply(as.list(.vert_score_cache),function(x)as.numeric(object.size(x)),numeric(1)))
  while(length(keys)&&size()>limit) {
    rm(list=keys[1L],envir=.vert_score_cache);keys<-keys[-1L]
  }
  invisible(NULL)
}

.vert_protected_moments <- function(formula,data,datasources,subset=NULL,fraction=36L,weights=NULL,offset=NULL,
                                    mode="gram",family="gaussian",retain=FALSE,joint=TRUE,na.action="na.omit",
                                    auxiliary=NULL,ipw=NULL,precise=FALSE,survival=NULL,normalize=FALSE) {
  conns<-.dsvert_datasources(datasources)
  if(length(conns)<2L)stop("Use at least two owners",call.=FALSE)
  # Joint admission supplies every owner's eligibility to the chain and the
  # three-owner separable-link graph, including both IPW model designs.
  multi<-length(conns)>2L
  if(multi) {
    chainable<-mode=="gram"||(mode%in%c("score-base","score-gram")&&family=="poisson")||(mode%in%c("totals","score-base","score-gram")&&family=="gaussian")||
      (length(conns)==3L&&mode=="score-gram"&&family%in%c("binomial","survival","negative.binomial","ordinal"))
    if(!chainable)stop("This iterative model needs the multi-owner separable-link producer",call.=FALSE)
    # Survival always admits its period counts jointly, whatever the cohort.
    joint<-if(identical(family,"survival"))TRUE else
      joint&&na.action%in%c("na.omit","na.exclude")
  }
  if(!is.character(data)||length(data)!=1L)stop("Supply the aligned table name with data=",call.=FALSE)
  model<-paste0("model-",paste(format(openssl::rand_bytes(16)),collapse=""))
  schema<-.vert_model_call(conns,data,model,"schema")
  if(length(unique(vapply(schema,`[[`,character(1),"alignment")))!=1L)
    stop("The servers have different aligned cohorts",call.=FALSE)
  recipe<-.vert_model_recipe(formula,schema)
  recipe$family<-family
  if(attr(recipe$terms,"response"))recipe$expressions[[1]]$role<-"response"
  for(i in attr(recipe$terms,"offset"))recipe$expressions[[i]]$role<-"offset"
  for(role in c("weight","offset")) {
    extra<-if(role=="weight")weights else offset
    if(is.null(extra))next
    if(is.numeric(extra)&&length(extra)==1L)extra<-as.character(extra)
    if(!is.character(extra)||length(extra)!=1L)stop("Use a server expression for ",role,call.=FALSE)
    r<-.vert_model_recipe(stats::as.formula(paste("~ I(",extra,")")),schema)
    e<-r$expressions[[1]];e$id<-paste0("e",length(recipe$expressions)+1L);e$role<-role
    recipe$expressions[[length(recipe$expressions)+1L]]<-e;recipe[[role]]<-length(recipe$expressions)
  }
  extra_recipe<-extra_ids<-NULL
  append_recipe<-function(f,propensity=FALSE) {
    extra<-.vert_model_recipe(f,schema);ids<-character(length(extra$expressions))
    for(i in seq_along(extra$expressions)) {
      e<-extra$expressions[[i]];ids[i]<-e$id<-paste0("e",length(recipe$expressions)+1L)
      e$role<-if(propensity&&i==1L)"ipw-response" else "auxiliary"
      recipe$expressions[[length(recipe$expressions)+1L]]<<-e
    }
    list(recipe=extra,ids=ids)
  }
  if(!is.null(auxiliary))append_recipe(auxiliary)
  if(!is.null(survival)) {
    # The time column is admitted with the model but is not a design column.
    r<-.vert_model_recipe(stats::as.formula(paste("~ I(",survival$time,")")),schema)
    e<-r$expressions[[1]];e$id<-paste0("e",length(recipe$expressions)+1L);e$role<-"time"
    if(!identical(e$site,recipe$expressions[[1]]$site))stop("The survival time and event must be held by one owner",call.=FALSE)
    recipe$expressions[[length(recipe$expressions)+1L]]<-e
  }
  if(!is.null(ipw)) {
    extra<-append_recipe(ipw$formula,TRUE);extra_recipe<-extra$recipe;extra_ids<-extra$ids
  }
  retained<-FALSE
  on.exit(if(!retained)try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  subsets<-if(joint).vert_local_subsets(subset,schema) else NULL
  preparation<-setNames(lapply(names(conns),function(s)call("vertModelDS",data=data,model=model,
    action=if(joint)"prepare-joint" else "prepare",value=.vert_token(
      c(list(expressions=unname(Filter(function(x)x$site==s,recipe$expressions)),
        subset=if(joint)subsets[[s]] else subset,family=family,na.action=na.action),
        if(!is.null(survival))list(breaks=as.list(survival$breaks)))))),names(conns))
  prepared<-.vert_request(conns,preparation)
  if(multi&&joint&&!identical(family,"survival")&&all(vapply(prepared,function(z)isTRUE(z$complete),logical(1)))) {
    # Every owner states that its eligibility covers every aligned row: the
    # joint cohort is the aligned cohort, so no admission is needed (step 17).
    try(.vert_model_call(conns,data,model,"close"),silent=TRUE)
    model<-paste0("model-",paste(format(openssl::rand_bytes(16)),collapse=""));joint<-FALSE;subsets<-NULL
    prepared<-.vert_request(conns,setNames(lapply(names(conns),function(s)call("vertModelDS",data=data,model=model,
      action="prepare",value=.vert_token(list(expressions=unname(Filter(function(x)x$site==s,recipe$expressions)),
        subset=NULL,family=family,na.action=na.action)))),names(conns)))
  }
  columns<-.vert_expand_columns(recipe,prepared)
  p<-length(columns)-attr(recipe$terms,"response")+attr(recipe$terms,"intercept")
  if(family=="ordinal")p<-p+length(prepared[[recipe$expressions[[1]]$site]]$expressions$e1$levels)-2L
  periods<-length(survival$breaks)+1L
  if(family=="survival")p<-p+periods-1L
  if(p<1)stop("The model needs at least one parameter",call.=FALSE)
  if(mode=="gram")fraction<-max(fraction,36L+ceiling(log2(max(1,p/5))))
  # Moments are reused only from the computation a fresh call would run: the
  # same coordinates (normalize, and the owners centre exactly when the model
  # has an intercept), so stored values and error bounds equal a fresh result.
  signature<-digest::digest(list(data=data,revision=lapply(prepared,`[[`,"revision"),
    alignment=prepared[[1]]$alignment,weights=weights,offset=offset,subset=subset,na.action=na.action,
    normalize=normalize,centred=!identical(normalize,FALSE)&&attr(recipe$terms,"intercept")==1L,formula_offsets=lapply(recipe$expressions[attr(recipe$terms,"offset")],`[[`,"text"),ipw=ipw,auxiliary=auxiliary,survival=survival),algo="sha256")
  requested<-vapply(columns,`[[`,character(1),"name")
  definitions<-setNames(lapply(columns,function(col) {
    factors<-lapply(col$factors,function(a) {
      i<-match(a$id,vapply(recipe$expressions,`[[`,character(1),"id"));e<-recipe$expressions[[i]]
      meta<-prepared[[e$site]]$expressions[[e$id]]
      list(text=e$text,site=e$site,code=a$code,column=a$column,
        basis=list(factor=meta$factor,one=meta$one,two=meta$two,contrasts=meta$contrasts))
    })
    digest::digest(factors,algo="sha256")
  }),requested)
  # The admission plan precedes admitted level labels; the propensity design is
  # bound only into the plan of the admitted model.
  make_plan<-function(session,keys,final=TRUE) {
    p1<-list(session=session,alignment=prepared[[1]]$alignment,n=prepared[[1]]$n,keys=as.list(keys),
      columns=columns,parameters=p,formula=paste(deparse(recipe$formula),collapse=""),mode=mode)
    p1$offsets<-lapply(Filter(function(e)identical(e$role,"offset"),recipe$expressions),function(e)e[c("id","site")])
    if(family=="ordinal")p1$levels<-prepared[[recipe$expressions[[1]]$site]]$expressions$e1$levels
    p1$normalize<-normalize;p1$family<-family;p1$precise<-isTRUE(precise);p1$revisions<-lapply(prepared,`[[`,"revision")
    if(family=="survival"){p1$breaks<-as.list(survival$breaks);p1$periods<-periods;if(!is.null(survival$link))p1$link<-survival$link}
    if(joint) {
      p1$metadata<-do.call(c,unname(lapply(prepared,`[[`,"expressions")))
      p1$expressions<-unname(recipe$expressions);p1$subsets<-subsets;p1$na.action<-na.action
      p1$revisions<-lapply(prepared,`[[`,"revision")
    }
    if(!is.null(recipe$weight)) {
      w<-recipe$expressions[[recipe$weight]];p1$weight<-list(id=w$id,site=w$site,code=1L,column=1L)
    }
    if(!is.null(ipw)&&final) {
      extra_prepared<-prepared
      for(i in seq_along(extra_ids)) {
        site<-extra_recipe$expressions[[i]]$site
        extra_prepared[[site]]$expressions[[paste0("e",i)]]<-prepared[[site]]$expressions[[extra_ids[i]]]
      }
      cols<-.vert_expand_columns(extra_recipe,extra_prepared)
      for(j in seq_along(cols))for(a in seq_along(cols[[j]]$factors)) {
        factor<-cols[[j]]$factors[[a]];factor$id<-extra_ids[as.integer(sub("^e","",factor$id))]
        cols[[j]]$factors[[a]]<-factor
      }
      design<-c(if(attr(extra_recipe$terms,"intercept"))"(Intercept)",vapply(cols[-1],`[[`,character(1),"name"))
      if(!identical(design,names(ipw$coefficients)))stop("The propensity design changed between the two stages",call.=FALSE)
      p1$ipw<-list(columns=cols,intercept=attr(extra_recipe$terms,"intercept"),coefficients=as.list(unname(ipw$coefficients)),
        offsets=as.list(extra_ids[attr(extra_recipe$terms,"offset")]),estimand=ipw$estimand)
      if(!is.null(ipw$coordinates)) {
        p1$ipw$coordinates<-lapply(ipw$coordinates,as.list)
        p1$ipw$coordinate_coefficients<-as.list(unname(ipw$coordinate.coefficients))
      }
      if(!is.null(ipw$share))p1$ipw$share<-ipw$share
    }
    p1
  }
  cohort<-digest::digest(list(expressions=recipe$expressions,subset=subset,na.action=na.action),algo="sha256")
  # Several column sets of the same rows may be cached, most recent first.
  entries<-if(mode=="gram").vert_gram_cache[[signature]] else NULL
  for(cached in entries)if(joint&&identical(attr(cached,"cohort"),cohort)&&attr(cached,"fraction")>=fraction) {
    attr(cached,"cost.estimate")<-.vert_mpc_preflight(list(family=family,n=prepared[[1]]$n,parameters=p,mode=mode),length(conns),fraction,cached=TRUE)
    attr(cached,"traffic")<-list(cached=TRUE,keys=0,inputs=0,replies=0,relay_legs=0)
    return(list(moments=cached,recipe=recipe,columns=attr(cached,"columns"),prepared=attr(cached,"prepared")))
  }
  for(cached in entries)if(cached$n==prepared[[1]]$n&&all(requested%in%names(cached$center))&&attr(cached,"fraction")>=fraction&&
      identical(attr(cached,"definitions")[requested],definitions)) {
    attr(cached,"cost.estimate")<-.vert_mpc_preflight(list(family=family,n=prepared[[1]]$n,parameters=p,mode=mode),length(conns),fraction,cached=TRUE)
    if(!joint).vert_model_call(conns,data,model,"plan",make_plan("",ds.vert.key(conns)))
    attr(cached,"traffic")<-list(cached=TRUE,keys=0,inputs=0,replies=0,relay_legs=0)
    return(list(moments=cached,recipe=recipe,columns=columns,prepared=prepared))
  }
  f<-.vert_start(data,"model",conns)
  on.exit(if(!retained)try(.vert_request(conns,call("vertCloseDS",session=f$session)),silent=TRUE),add=TRUE)
  plan<-make_plan(f$session,f$keys,final=!joint)
  admission<-if(joint).vert_joint_admission(conns,data,model,plan,prepared) else NULL
  if(joint) {
    prepared<-.vert_model_call(conns,data,model,"admitted")
    columns<-.vert_expand_columns(recipe,prepared)
    p<-length(columns)-attr(recipe$terms,"response")+attr(recipe$terms,"intercept")
    if(family=="ordinal")p<-p+length(prepared[[recipe$expressions[[1]]$site]]$expressions$e1$levels)-2L
    if(family=="survival") {
      periods<-unique(vapply(prepared,function(z)as.integer(z$periods),integer(1)))
      if(length(periods)!=1L||periods<1L)stop("Owners disagree on the admitted survival periods",call.=FALSE)
      p<-p+periods-1L
    }
    requested<-vapply(columns,`[[`,character(1),"name")
    plan<-make_plan(f$session,f$keys)
  }
  estimate<-.vert_mpc_preflight(plan,length(conns),fraction)
  planned<-.vert_model_call(conns,data,model,"plan",plan)
  coordinates<-list(center=setNames(rep(0,length(columns)),requested),scale=setNames(rep(1,length(columns)),requested))
  for(site in planned)for(i in names(site$coordinates)) {
    j<-as.integer(i);coordinates$center[j]<-site$coordinates[[i]]$center;coordinates$scale[j]<-site$coordinates[[i]]$scale
  }
  # Three or more owners: weighted, offset, interaction and total products run
  # on the keyed chain, one local factor per owner and row.
  chained<-length(conns)>2L&&any(vapply(planned,function(x)!is.null(x$chain),logical(1)))
  score_signature<-NULL
  if(chained&&mode=="score-gram") {
    # This point is deliberately after all owners' current plan, disclosure
    # checks and (for private cohorts) fresh joint admission. Bind the exact
    # plan, coordinates, definitions and precision, not just column names.
    score_signature<-.vert_score_signature(plan,coordinates,definitions,cohort,fraction)
    cached<-.vert_score_cache[[score_signature]]
    if(!is.null(cached)) {
      attr(cached,"traffic")<-if(joint)admission$traffic else list(keys=0,inputs=0,replies=0,relay_legs=0)
      attr(cached,"profiles")<-admission$profiles
      attr(cached,"cost.estimate")<-estimate
      attr(cached,"cost.actual")<-list(scope="fresh preparation and admission; reused released moments",
        traffic=attr(cached,"traffic"),complete_fit=FALSE)
      retained<-isTRUE(retain)
      return(list(moments=cached,recipe=recipe,columns=columns,prepared=prepared,
        model=model,plan=plan,cost_estimate=estimate))
    }
  }
  if(mode=="gram")message("Computing model moments for ",plan$n," aligned people.")
  runs<-if(chained)list() else lapply(seq_along(.vert_pairs(plan$keys)),function(direction).vert_cross_run(conns,data,model,plan,direction,fraction))
  locals<-.vert_model_call(conns,data,model,"local")
  generic<-any(vapply(locals,function(x)isTRUE(x$generic),logical(1)))
  n<-if(joint)locals[[1]]$n else plan$n
  center<-scale<-setNames(numeric(length(columns)),requested)
  g<-matrix(0,length(columns),length(columns),dimnames=list(requested,requested))
  if(!generic)for(z in locals) {
    i<-as.integer(unlist(z$index));center[i]<-unlist(z$means);scale[i]<-unlist(z$scales)
    if(length(i))g[i,i]<-matrix(unlist(z$scatter),length(i),length(i),byrow=TRUE)
  }
  if(!generic)for(run in runs)for(k in names(run$totals))if(k!="count") {
    i<-as.integer(strsplit(k,":",fixed=TRUE)[[1]])
    g[i[1],i[2]]<-g[i[2],i[1]]<-run$totals[[k]]
  }
  if(generic) {
    values<-errors<-numeric();qe<-plan$n*(2^(-fraction+1)+2^(-2*fraction-2))
    if(chained) {
      groups<-planned[[1]]$chain
      if(!all(vapply(planned,function(x)identical(x$chain,groups),logical(1))))stop("Owners received different product chains",call.=FALSE)
      add<-function(full,value,error) {
        name<-strsplit(full,"#",fixed=TRUE)[[1]][1]
        if(!name%in%names(values)){values[name]<<-0;errors[name]<<-0}
        errors[name]<<-errors[name]+error+2*.Machine$double.eps*(abs(values[name])+abs(value))
        values[name]<<-values[name]+value
      }
      moment_names<-planned[[1]]$moment_names
      if(!is.null(moment_names)) {
        if(!all(vapply(planned,function(z)identical(z$moment_names,moment_names),logical(1))))
          stop("Owners received different moment output plans",call.=FALSE)
        chain<-.vert_row3_moments(list(model=model,plan=plan),unlist(moment_names),conns,data,fraction)
        for(name in names(chain$values))add(name,chain$values[[name]],chain$errors[[name]])
      } else {
        chain<-.vert_chain_groups(model,groups,lapply(planned,`[[`,"scales"),conns,data,plan,fraction)
        for(group in groups)for(k in seq_along(group$outputs)) {
          id<-as.character(group$outputs[[k]]);add(group$names[[k]],chain$values[[id]],chain$errors[[id]])
        }
      }
      for(z in planned)for(full in names(z$local_totals)) {
        t<-unlist(z$local_totals[[full]]);add(full,t[1],t[2])
      }
      runs<-list(list(metrics=chain$traffic,profile=chain$profiles))
    }
    if(!chained)for(run in runs) {
      own<-names(plan$keys)[vapply(plan$keys,identical,logical(1),y=run$spec$Owner)]
      other<-setdiff(names(plan$keys),own)
      for(total in run$spec$Totals) {
        input<-which(nzchar(unlist(total$Weights)))
        a<-run$spec$Inputs[[input]];b<-total$Weights[[input]]
        s<-locals[[own]]$scales[[a]]*locals[[other]]$scales[[b]]
        name<-strsplit(total$Name,"#",fixed=TRUE)[[1]][1]
        if(!name%in%names(values)){values[name]<-0;errors[name]<-0}
        values[name]<-values[name]+run$totals[[total$Name]]*s+
          plan$n*locals[[own]]$means[[a]]*locals[[other]]$means[[b]]
        errors[name]<-errors[name]+qe*s
      }
    }
    mass<-values[["mass"]];center[]<-values[paste0("mean:",seq_along(columns))]/mass
    if(mode=="totals")return(list(totals=unname(values[paste0("mean:",seq_along(columns))]),
      error=unname(errors[paste0("mean:",seq_along(columns))]),
      profiles=lapply(runs,`[[`,"profile"),
      traffic=Reduce(function(x,y)Map(`+`,x,y),lapply(runs,`[[`,"metrics"))))
    err<-g
    for(i in seq_along(columns))for(j in seq_len(i)) {
      if(mode=="score-base"&&i!=j&&j!=1L)next
      name<-paste(i,j,sep=":");g[i,j]<-g[j,i]<-values[[name]]-mass*center[i]*center[j]
      fi<-values[[paste0("mean:",i)]];fj<-values[[paste0("mean:",j)]]
      ei<-errors[[paste0("mean:",i)]];ej<-errors[[paste0("mean:",j)]];em<-errors[["mass"]]
      if(mass<=em)stop("The cohort mass cannot be resolved; check the weights and refit",call.=FALSE)
      bound<-errors[[name]]+(abs(fi)*ej+abs(fj)*ei+ei*ej)/(mass-em)+abs(fi*fj)*em/(mass*(mass-em))+
        8*.Machine$double.eps*(abs(values[[name]])+abs(mass*center[i]*center[j]))
      err[i,j]<-err[j,i]<-bound
    }
    moments<-if(mode=="score-base")structure(list(n=n,mass=mass,center=center,scatter=g),class="vert_score_moments") else
      .vert_moments(n,mass,center,g)
    attr(moments,"scatter.error")<-err
    attr(moments,"center.error")<-(errors[paste0("mean:",seq_along(columns))]+abs(center)*errors[["mass"]])/(mass-errors[["mass"]])+
      2*.Machine$double.eps*abs(center)
    names(attr(moments,"center.error"))<-requested
    raw_error<-g
    for(i in seq_along(columns))for(j in seq_len(i)) {
      name<-paste(i,j,sep=":")
      if(name%in%names(errors))raw_error[i,j]<-raw_error[j,i]<-errors[[name]]
    }
    attr(moments,"raw.error")<-list(mass=errors[["mass"]],first=setNames(errors[paste0("mean:",seq_along(columns))],requested),second=raw_error)
  } else {
    scatter<-g*outer(scale,scale)
    moments<-if(mode=="score-base")structure(list(n=plan$n,mass=plan$n,center=center,scatter=scatter),class="vert_score_moments") else
      .vert_moments(plan$n,plan$n,center,scatter)
  }
  attr(moments,"traffic")<-Reduce(function(x,y)Map(`+`,x,y),lapply(runs,`[[`,"metrics"))
  if(joint)attr(moments,"traffic")<-Map(`+`,attr(moments,"traffic"),admission$traffic)
  attr(moments,"profiles")<-c(admission$profiles,lapply(runs,`[[`,"profile"))
  attr(moments,"cost.estimate")<-estimate
  attr(moments,"cost.actual")<-list(scope="initial moments and admission",traffic=attr(moments,"traffic"),complete_fit=FALSE)
  # Cauchy-Schwarz: ||u||_1 <= n for vectors normalized to RMS one.
  # R's normalization rounding is accounted for by the conservative factor 2.
  attr(moments,"quantization")<-plan$n*(2^(-fraction+1)+2^(-2*fraction-2))
  attr(moments,"fraction")<-fraction
  attr(moments,"definitions")<-definitions
  attr(moments,"log_weights")<-if(generic&&joint&&"logweights"%in%names(values))values[["logweights"]] else
    sum(vapply(locals,function(x)if(is.null(x$log_weights))0 else x$log_weights,numeric(1)))
  attr(moments,"weight_min")<-min(vapply(locals,function(x)if(is.null(x$weight_min))1 else x$weight_min,numeric(1)))
  attr(moments,"cohort")<-cohort;attr(moments,"columns")<-columns;attr(moments,"prepared")<-prepared
  attr(moments,"stage")<-if(joint&&multi)"multi-owner joint admission (draft 1, steps 1-8)" else
    if(joint)"joint admission (draft 3, steps 12-16)" else "complete aligned cohort (draft 3, step 17)"
  if(!is.null(ipw)) {
    attr(moments,"ipw.design.radius")<-sqrt(sum(vapply(locals,`[[`,numeric(1),"ipw_design_radius")^2))
    attr(moments,"ipw.error")<-sum(vapply(locals,`[[`,numeric(1),"ipw_error"))
    # sum(w*||x_propensity||^2), the intercept included, with its error bound.
    if(generic) {
      square<-grepl("^ipw:",names(values))
      attr(moments,"ipw.square")<-c(value=unname(values[["mass"]]+sum(values[square])),error=unname(errors[["mass"]]+sum(errors[square])))
    }
  }
  if(!identical(normalize,FALSE))attr(moments,"coordinates")<-coordinates
  if(identical(normalize,"moments"))moments<-.vert_restore_moments(moments)
  if(!is.null(score_signature)) {
    attr(moments,"score.signature")<-score_signature
    .vert_save_score_moments(moments)
  }
  if(mode=="gram") {
    # Keep other column sets of these rows; drop the entries that this result
    # serves under the same conditions, at least as precisely.
    covered<-function(e)attr(moments,"fraction")>=attr(e,"fraction")&&(identical(attr(e,"cohort"),cohort)||
      moments$n==plan$n&&e$n==plan$n&&all(names(e$center)%in%names(moments$center))&&
      identical(attr(moments,"definitions")[names(e$center)],attr(e,"definitions")))
    .vert_gram_cache[[signature]]<-c(list(moments),Filter(Negate(covered),.vert_gram_cache[[signature]]))
  }
  retained<-isTRUE(retain)
  list(moments=moments,recipe=recipe,columns=columns,prepared=prepared,
    model=model,plan=plan,cost_estimate=estimate)
}

.vert_score_pass <- function(base,coefficients,kind,data,conns,fraction,approximation=NULL) {
  if(length(conns)==3L&&base$plan$family%in%c("binomial","negative.binomial","ordinal","survival")&&
     kind%in%c("information","observed")&&!is.null(approximation))
    return(.vert_row3_information(base,coefficients,data,conns,fraction,approximation,kind))
  # Amortize cold packing keys over at least one minimum-size row block and
  # a sufficiently wide information matrix. Small passes retain their producer.
  row_information<-base$plan$family%in%c("binomial","negative.binomial","ordinal","survival")&&is.null(base$plan$ipw)&&length(conns)==2L&&isTRUE(kind%in%c("information","observed"))&&base$plan$n>=8192L&&
    length(coefficients)*(length(coefficients)+1)/2>=128L
  if(row_information&&!is.null(approximation))return(.vert_row_score_pass(base,coefficients,kind,data,conns,fraction,approximation))
  if(length(conns)==3L&&!identical(base$plan$family,"poisson")&&(!identical(kind,"constants")||identical(base$plan$family,"ordinal")||!is.null(base$plan$ipw)))
    return(.vert_row3_score_pass(base,coefficients,kind,data,conns,fraction,approximation))
  if(length(conns)>2L)return(.vert_chain_score_pass(base,coefficients,kind,data,conns,fraction))
  model<-paste0("pass-",paste(format(openssl::rand_bytes(16)),collapse=""))
  on.exit(try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  request<-c(list(model=model,kind=kind,coefficients=as.list(coefficients)),approximation)
  .vert_model_call(conns,data,base$model,"pass",request)
  runs<-lapply(seq_along(.vert_pairs(base$plan$keys)),function(direction).vert_cross_run(conns,data,model,base$plan,direction,fraction))
  locals<-.vert_model_call(conns,data,model,"local")
  values<-errors<-numeric();qe<-base$plan$n*(2^(-fraction+1)+2^(-2*fraction-2))
  for(run in runs) {
    own<-names(conns)[vapply(base$plan$keys,identical,logical(1),y=run$spec$Owner)]
    other<-setdiff(names(conns),own)
    for(total in run$spec$Totals) {
      name<-strsplit(total$Name,"#",fixed=TRUE)[[1]][1]
      if(name=="count")next
      index<-which(nzchar(unlist(total$Weights)))
      a<-run$spec$Inputs[[index[1]]];b<-total$Weights[[index[1]]]
      scale<-locals[[own]]$scales[[a]]*locals[[other]]$scales[[b]]
      values[name]<-run$totals[[total$Name]]*scale;errors[name]<-length(index)*qe*scale+4*.Machine$double.eps*abs(values[name])
    }
  }
  index<-as.character(seq_along(values))
  function_error<-function_rounding<-numeric()
  if(!is.null(approximation))for(fun in names(approximation$series)) {
    a<-locals[[1]];b<-locals[[2]]
    ea<-unlist(a$function_error[[fun]]);eb<-unlist(b$function_error[[fun]])
    aa<-unlist(a$function_amplitude[[fun]]);ab<-unlist(b$function_amplitude[[fun]])
    function_rounding[fun]<-sum(ea*ab+eb*aa+ea*eb+12*.Machine$double.eps*(aa+ea)*(ab+eb))
    function_error[fun]<-max(a$approximation[[fun]],b$approximation[[fun]])+function_rounding[fun]
  }
  list(value=unname(values[index]),error=unname(errors[index]),function_error=function_error,function_rounding=function_rounding,
    profiles=lapply(runs,`[[`,"profile"),
    traffic=Reduce(function(x,y)Map(`+`,x,y),lapply(runs,`[[`,"metrics")))
}

.vert_joint_admission <- function(conns,data,model,plan,prepared) {
  if(length(conns)>2L)return(.vert_chain_admission(conns,data,model,plan,prepared))
  plan$counts<-lapply(prepared,`[[`,"counts")
  .vert_model_call(conns,data,model,"admission-plan",plan)
  runs<-lapply(seq_along(.vert_pairs(plan$keys)),function(direction).vert_cross_run(conns,data,model,plan,direction,0L,admission=TRUE))
  decisions<-.vert_model_call(conns,data,model,"admit",list(direction=1L,admission=TRUE))
  replies<-setNames(lapply(names(conns),function(site) {
    other<-setdiff(names(conns),site)
    .vert_model_call(conns[site],data,model,"confirm-admission",
      list(direction=1L,admission=TRUE,message=decisions[[other]]$message))[[site]]
  }),names(conns))
  rule<-unique(unlist(lapply(replies,`[[`,"rule")));rule<-rule[nzchar(rule)]
  if(length(rule)||!all(vapply(replies,function(z)isTRUE(z$admitted),logical(1))))
    stop("Joint model refused: ",paste(rule,collapse=", "),call.=FALSE)
  list(traffic=Reduce(function(x,y)Map(`+`,x,y),lapply(runs,`[[`,"metrics")),profiles=lapply(runs,`[[`,"profile"))
}

.vert_local_subsets <- function(subset,schemas) {
  out<-setNames(vector("list",length(schemas)),names(schemas))
  if(is.null(subset))return(out)
  if(is.list(subset)) {
    if(is.null(names(subset))||any(!names(subset)%in%names(schemas)))stop("Name each subset by its server",call.=FALSE)
    for(site in names(subset))out[[site]]<-as.list(subset[[site]])
    return(out)
  }
  if(!is.character(subset)||length(subset)!=1L)stop("Supply a server subset expression",call.=FALSE)
  visit<-function(e) {
    if(is.call(e)&&identical(e[[1]],quote(`(`)))return(visit(e[[2]]))
    if(is.call(e)&&identical(e[[1]],quote(`&`)))return(c(visit(e[[2]]),visit(e[[3]])))
    list(e)
  }
  for(e in visit(parse(text=subset)[[1]])) {
    text<-paste(deparse(e),collapse="")
    recipe<-.vert_model_recipe(stats::as.formula(paste0("~I(",text,")")),schemas)
    part<-recipe$expressions[[1]];out[[part$site]]<-c(out[[part$site]],list(part$text))
  }
  out
}
