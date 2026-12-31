# Benchmark continuation only: combine complete, verified output requests in
# their requested order. This is the same assembly used by row3 information;
# every numerical enclosure comes from the actual native request that ran.
# Synthetic continuation only. The caller has already checked the complete
# fixture, installed implementation and moment request, and this runs only at
# the production cache lookup after fresh owner preparation and admission.
# Service identities may have recovered; no native state or key is replayed.
row3_rebind_moments <- function(moments,plan,coordinates,definitions,cohort,fraction,key) {
  stopifnot(identical(attr(moments,'coordinates'),coordinates),
    identical(attr(moments,'definitions'),definitions),
    identical(attr(moments,'cohort'),cohort),
    identical(attr(moments,'fraction'),fraction),
    identical(attr(moments,'columns'),plan$columns),
    identical(moments$n,plan$n),
    is.character(key),length(key)==1L,nzchar(key))
  attr(moments,'score.signature')<-key
  moments
}

row3_information_families <- function(base,sites) {
  cols<-base$columns[-1L]
  if(attr(base$recipe$terms,'intercept'))cols<-c(list(list(site=sites[1L],factors=list())),cols)
  owner<-vapply(cols,`[[`,character(1),'site')
  real<-vapply(cols,function(col)length(col$factors)>0L,logical(1))
  unlist(lapply(seq_along(cols),function(i)vapply(seq_len(i),function(j) {
    at<-c(i,j);at<-at[real[at]]
    if(any(owner[at]==sites[3L])&&any(owner[at]==sites[2L]))at[owner[at]==sites[2L]][1L] else 0L
  },integer(1))),use.names=FALSE)
}

# Completed requests form an immutable prefix. New requests never cross a
# middle-owner family boundary, which would add padded node positions. This
# only subdivides a released information request; no additional total opens.
row3_information_chunks <- function(outputs,family,completed=list(),width=24L) {
  stopifnot(length(outputs)>0L,!anyDuplicated(outputs),length(family)==length(outputs),
    length(width)==1L,is.finite(width),width>=1L,width==as.integer(width))
  used<-0L;chunks<-list()
  for(ids in completed) {
    stopifnot(length(ids)>0L,used+length(ids)<=length(outputs))
    at<-used+seq_along(ids)
    stopifnot(identical(ids,outputs[at]))
    chunks[[length(chunks)+1L]]<-at;used<-used+length(ids)
  }
  while(used<length(outputs)) {
    first<-used+1L;last<-min(length(outputs),used+width)
    change<-which(family[seq.int(first,last)]!=family[first])
    if(length(change))last<-first+change[1L]-2L
    chunks[[length(chunks)+1L]]<-seq.int(first,last);used<-last
  }
  stopifnot(identical(as.integer(unlist(chunks,use.names=FALSE)),seq_along(outputs)))
  chunks
}

row3_merge_pieces <- function(parts, sizes) {
  stopifnot(length(parts)>0L,length(parts)==length(sizes),all(sizes>0L))
  first<-parts[[1L]]
  for(k in seq_along(parts)) {
    z<-parts[[k]]
    stopifnot(length(z$value)==sizes[k],length(z$error)==sizes[k],
      identical(names(z$function_error),names(first$function_error)),
      identical(names(z$function_rounding),names(first$function_rounding)),
      identical(names(z$traffic),names(first$traffic)),
      all(is.finite(c(z$value,z$error,z$function_error,z$function_rounding))),
      all(c(z$error,z$function_error,z$function_rounding)>=0))
  }
  list(value=unlist(lapply(parts,`[[`,'value'),use.names=FALSE),
    error=unlist(lapply(parts,`[[`,'error'),use.names=FALSE),
    function_error=Reduce(pmax,lapply(parts,`[[`,'function_error')),
    function_rounding=Reduce(pmax,lapply(parts,`[[`,'function_rounding')),
    profiles=unlist(lapply(parts,`[[`,'profiles'),recursive=FALSE,use.names=FALSE),
    traffic=Reduce(function(a,b)Map(`+`,a,b),lapply(parts,`[[`,'traffic')),
    preparation_seconds=sum(vapply(parts,`[[`,numeric(1),'preparation_seconds')))
}
