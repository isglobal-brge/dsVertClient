# Contingency tables across owners from masked joint counts. Each run is a
# joint admission: both owners learn its counts, apply nfilter.subset and
# nfilter.tab to every one of them, and only an admitted run releases counts.
# The level side restricts its eligibility to one combination of its own
# table variables per run, so the other owner's combination counts are the
# cells of that slice. No cell below nfilter.tab is ever released.

.vert_table_run <- function(recipe,schema,data,conns,subset,na.action,levels=NULL,level_site=NULL) {
  model<-paste0("model-",paste(format(openssl::rand_bytes(16)),collapse=""))
  on.exit(try(.vert_model_call(conns,data,model,"close"),silent=TRUE),add=TRUE)
  subsets<-.vert_local_subsets(subset,schema)
  preparation<-setNames(lapply(names(conns),function(s)call("vertModelDS",data=data,model=model,action="prepare-joint",
    value=.vert_token(c(list(expressions=unname(Filter(function(x)x$site==s,recipe$expressions)),subset=subsets[[s]],
      family="table",na.action=na.action),if(identical(s,level_site))list(table=levels))))),names(conns))
  prepared<-.vert_request(conns,preparation)
  f<-.vert_start(data,"model",conns)
  on.exit(try(.vert_request(conns,call("vertCloseDS",session=f$session)),silent=TRUE),add=TRUE)
  plan<-list(session=f$session,alignment=prepared[[1]]$alignment,n=prepared[[1]]$n,keys=as.list(f$keys),columns=list(),
    parameters=1L,formula="~1",mode="totals",family="table",
    metadata=do.call(c,unname(lapply(prepared,`[[`,"expressions"))),expressions=unname(recipe$expressions),
    subsets=subsets,na.action=na.action,revisions=lapply(prepared,`[[`,"revision"))
  admission<-.vert_joint_admission(conns,data,model,plan,prepared)
  out<-.vert_model_call(conns,data,model,"table")
  flat<-lapply(out,function(z)unlist(lapply(z$counts,unlist)))
  if(length(flat)>1L&&!all(vapply(flat[-1],function(z)identical(z,flat[[1]]),logical(1))))
    stop("Owners released different table counts",call.=FALSE)
  counts<-flat[[1]];counts<-counts[!duplicated(names(counts))]
  labels<-do.call(c,unname(lapply(out,`[[`,"labels")))
  list(counts=counts,labels=labels,traffic=admission$traffic)
}

# With three or more owners a table runs between the (at most two) owners that
# hold its variables and subset, on the common aligned cohort. Counts whose
# factors sit at three owners need a multi-owner admission lane, which the
# keyed-chain specification leaves open, so they are refused.
.vert_table_owners <- function(conns,data,variables,subset) {
  if(length(conns)<=2L)return(conns)
  schema<-.vert_model_call(conns,data,paste0("model-",paste(format(openssl::rand_bytes(16)),collapse="")),"schema")
  recipe<-.vert_model_recipe(stats::as.formula(paste("~",paste0("factor(",variables,")",collapse="+")),env=baseenv()),schema)
  sites<-unique(vapply(recipe$expressions,`[[`,character(1),"site"))
  if(!is.null(subset))sites<-unique(c(sites,names(Filter(length,.vert_local_subsets(subset,schema)))))
  if(length(sites)>2L)stop("A table whose variables or subset span three or more owners needs the multi-owner admission lane, not yet specified",call.=FALSE)
  if(length(sites)<2L)sites<-c(sites,setdiff(names(conns),sites)[1])
  conns[names(conns)%in%sites]
}

.vert_table <- function(variables,data,subset,na.action,datasources) {
  conns<-.dsvert_datasources(datasources)
  if(!is.character(variables)||!length(variables)||anyNA(variables))stop("Name the table variables",call.=FALSE)
  conns<-.vert_table_owners(conns,data,variables,subset)
  if(length(conns)!=2L)stop("Tables across owners need two owners",call.=FALSE)
  if(!is.character(data)||length(data)!=1L)stop("Supply the aligned table name with data=",call.=FALSE)
  if(!is.character(variables)||!length(variables)||anyNA(variables))stop("Name the table variables",call.=FALSE)
  schema<-.vert_model_call(conns,data,paste0("model-",paste(format(openssl::rand_bytes(16)),collapse="")),"schema")
  recipe<-.vert_model_recipe(stats::as.formula(paste("~",paste0("factor(",variables,")",collapse="+")),env=baseenv()),schema)
  if(length(recipe$expressions)!=length(variables))stop("Each table variable must be a distinct column",call.=FALSE)
  ids<-vapply(recipe$expressions,`[[`,character(1),"id");sites<-vapply(recipe$expressions,`[[`,character(1),"site")
  # Joint admission would show both owners every cell count, small ones
  # included: refuse before any count is formed (one-owner tables unchanged).
  if(length(unique(sites))>1L)stop("Tables across hospitals wait for the protected comparison that keeps small cells hidden",call.=FALSE)
  margins<-.vert_table_run(recipe,schema,data,conns,subset,na.action)
  traffic<-margins$traffic;runs<-1L
  present<-lapply(ids,function(id)unlist(margins$labels[[id]]$index))
  labels<-lapply(ids,function(id)unlist(margins$labels[[id]]$label))
  combo<-function(local,index)paste0("table:",paste(sprintf("%s=%d",local,index),collapse=":"))
  cells<-function(counts,local,grid)vapply(seq_len(nrow(grid)),function(r) {
    name<-combo(local,unlist(grid[r,]));value<-counts[[name]]
    if(is.null(value))stop("A table count is missing",call.=FALSE)
    value
  },numeric(1))
  owners<-unique(sites);counted<-owners[1];level<-if(length(owners)>1L)owners[2] else NULL
  if(!is.null(level)) {
    size<-function(s)prod(lengths(present[sites==s]))
    if(size(owners[1])<size(owners[2])){counted<-owners[2];level<-owners[1]}
  }
  a<-which(sites==counted);b<-which(sites==level)
  grid_a<-expand.grid(present[a]);grid_b<-if(length(b))expand.grid(present[b]) else data.frame(row.names=1L)
  value<-matrix(0,nrow(grid_a),nrow(grid_b))
  if(!length(b))value[,1]<-cells(margins$counts,ids[a],grid_a) else for(r in seq_len(nrow(grid_b))) {
    index<-unlist(grid_b[r,])
    if(margins$counts[[combo(ids[b],index)]]==0)next
    slice<-.vert_table_run(recipe,schema,data,conns,subset,na.action,
      levels=lapply(seq_along(b),function(k)list(id=ids[b][k],level=index[k])),level_site=level)
    traffic<-Map(`+`,traffic,slice$traffic);runs<-runs+1L
    value[,r]<-cells(slice$counts,ids[a],grid_a)
  }
  # Reorder to the requested variable order: a varies fastest within value's rows.
  dims<-lengths(present)
  full<-array(0,dims)
  for(i in seq_len(nrow(grid_a)))for(r in seq_len(nrow(grid_b))) {
    position<-integer(length(ids))
    for(k in seq_along(a))position[a[k]]<-match(grid_a[i,k],present[[a[k]]])
    for(k in seq_along(b))position[b[k]]<-match(grid_b[r,k],present[[b[k]]])
    full[matrix(position,1)]<-value[i,r]
  }
  names<-sub("^[^$]*\\$","",variables)
  dimnames(full)<-setNames(labels,names)
  out<-as.table(full)
  attr(out,"traffic")<-traffic;attr(out,"runs")<-runs
  out
}

#' Contingency table of variables held by different owners
#'
#' Counts the joint cohort (complete for every variable, inside \code{subset}) by
#' masked joint counts that both owners check before release: a table with a
#' cell between zero and nfilter.tab, or a cohort below nfilter.subset, is
#' refused. Levels absent from the cohort are dropped, as \code{table(factor(x))}.
#'
#' @param x,y,z Variable names (optionally \code{server$variable}); \code{y}
#'   and \code{z} are optional.
#' @param data Aligned table name.
#' @param subset,na.action Row selection and missing-value action.
#' @param datasources DataSHIELD connections (two owners).
#' @return An R \code{table}.
#' @export
ds.vert.table <- function(x,y=NULL,z=NULL,data=NULL,subset=NULL,na.action=NULL,datasources=NULL) {
  .vert_table(c(x,y,z),data,subset,.vert_na_action(na.action),datasources)
}

.vert_htest <- function(test,table,call,name) {
  test$data.name<-name;attr(test,"table")<-table;attr(test,"traffic")<-attr(table,"traffic");test
}

#' Pearson's chi-squared test on a protected table
#' @inheritParams ds.vert.table
#' @param correct Continuity correction for 2 by 2 tables, as \code{chisq.test}.
#' @export
ds.vert.chisq.test <- function(x,y,data=NULL,correct=TRUE,subset=NULL,na.action=NULL,datasources=NULL) {
  table<-ds.vert.table(x,y,data=data,subset=subset,na.action=na.action,datasources=datasources)
  test<-suppressWarnings(stats::chisq.test(table,correct=correct))
  test$observed<-table;.vert_htest(test,table,match.call(),paste(x,"and",y))
}

#' Fisher's exact test on a protected table
#' @inheritParams ds.vert.table
#' @param alternative,conf.int,conf.level,simulate.p.value,B As \code{fisher.test}.
#' @export
ds.vert.fisher.test <- function(x,y,data=NULL,alternative="two.sided",conf.int=TRUE,conf.level=.95,
                                simulate.p.value=FALSE,B=2000,subset=NULL,na.action=NULL,datasources=NULL) {
  table<-ds.vert.table(x,y,data=data,subset=subset,na.action=na.action,datasources=datasources)
  test<-stats::fisher.test(table,alternative=alternative,conf.int=conf.int,conf.level=conf.level,
    simulate.p.value=simulate.p.value,B=B)
  .vert_htest(test,table,match.call(),paste(x,"and",y))
}

#' Cochran-Mantel-Haenszel test on a protected stratified table
#' @inheritParams ds.vert.table
#' @param alternative,correct,exact,conf.level As \code{mantelhaen.test}.
#' @export
ds.vert.mantelhaen.test <- function(x,y=NULL,z=NULL,data=NULL,alternative="two.sided",correct=TRUE,exact=FALSE,
                                    conf.level=.95,subset=NULL,na.action=NULL,datasources=NULL,...) {
  if(!is.character(x))return(ds.vertMantelHaenszel(x,...))
  table<-ds.vert.table(x,y,z,data=data,subset=subset,na.action=na.action,datasources=datasources)
  test<-stats::mantelhaen.test(table,alternative=alternative,correct=correct,exact=exact,conf.level=conf.level)
  .vert_htest(test,table,match.call(),paste(x,"and",y,"and",z))
}

#' Epidemiological 2 by 2 measures from a protected table
#'
#' With variable names, the exposure by outcome table is counted across owners
#' first; with a released table the local calculation runs directly.
#' @inheritParams ds.vert.table
#' @param exposed,event,level,zero_correction As in \code{ds.vertEpi2x2}.
#' @export
ds.vert.epi2x2 <- function(x,y=NULL,data=NULL,exposed=2L,event=2L,level=.95,zero_correction=c("none","if_zero","always"),
                           subset=NULL,na.action=NULL,datasources=NULL) {
  if(is.character(x)) {
    table<-ds.vert.table(x,y,data=data,subset=subset,na.action=na.action,datasources=datasources)
    out<-ds.vertEpi2x2(table,exposed=exposed,event=event,level=level,zero_correction=zero_correction)
    attr(out,"traffic")<-attr(table,"traffic");return(out)
  }
  ds.vertEpi2x2(x,exposed=exposed,event=event,level=level,zero_correction=zero_correction)
}

#' Direct or indirect standardisation from protected counts
#'
#' Counts events and people by stratum across owners (cells below nfilter.tab are
#' never released), then applies the released-table calculation: direct
#' standardisation with a standard population, or indirect with standard rates.
#' @inheritParams ds.vert.table
#' @param event Binary event variable; \code{stratum} the stratum variable.
#' @param standard Named standard population (direct) or standard rates (indirect), by stratum label.
#' @param method "direct" or "indirect".
#' @param ... Passed to the released-table calculation (scale, level, ci_method or measure).
#' @export
ds.vert.standardize <- function(event,stratum,data=NULL,standard,method=c("direct","indirect"),subset=NULL,
                                na.action=NULL,datasources=NULL,...) {
  method<-match.arg(method)
  table<-ds.vert.table(stratum,event,data=data,subset=subset,na.action=na.action,datasources=datasources)
  levels<-colnames(table);events<-if("1"%in%levels)"1" else if("TRUE"%in%levels)"TRUE" else levels[length(levels)]
  cases<-table[,events];people<-rowSums(table)
  if(is.null(names(standard))||!all(rownames(table)%in%names(standard)))stop("Name the standard by stratum label",call.=FALSE)
  out<-if(method=="direct")ds.vertDirectStandardization(cases,people,standard[rownames(table)],...) else
    ds.vertIndirectStandardization(sum(cases),sum(standard[rownames(table)]*people),...)
  attr(out,"table")<-table;attr(out,"traffic")<-attr(table,"traffic");out
}
