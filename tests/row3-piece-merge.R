# Benchmark continuation only: combine complete, verified output requests in
# their requested order. This is the same assembly used by row3 information;
# every numerical enclosure comes from the actual native request that ran.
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
