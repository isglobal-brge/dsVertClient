# Rscript tests/catalogue-row3-information-check.R CACHE OUTPUT_CSV
# Independently check every completed information batch against pooled R at
# exactly the public coefficient vector used by that batch. No new native work.
args<-commandArgs(TRUE);cache<-args[1];output<-args[2]
m<-readRDS(file.path(cache,'moments-001.rds'))
n<-as.integer(m$moments$n);P<-length(m$columns)-1L
lines<-readLines('tests/catalogue-three.R')
first<-grep('^set.seed',lines);last<-grep('^f<-step1_fixture',lines)[1L]-1L
stopifnot(length(first)==1L,is.finite(last))
eval(parse(text=lines[seq.int(first,last)]))
dataset<-digest::digest(list(d=d,owners=owners),algo='sha256')
paths<-list.files(cache,pattern='^information-[0-9]+-[0-9]+[.]rds$',full.names=TRUE)
stopifnot(length(paths)>0L)
groups<-split(paths,sub('^information-([0-9]+)-.*','\\1',basename(paths)))
records<-list()
for(group in names(groups)) {
  first<-readRDS(groups[[group]][1L]);beta<-first$signature$coefficients
  predictors<-names(beta)[-1L]
  x<-cbind('(Intercept)'=1,as.matrix(d[predictors]))
  stopifnot(identical(colnames(x),names(beta)))
  mu<-plogis(drop(x%*%beta));h<-crossprod(x*sqrt(mu*(1-mu)))
  moments<-first$signature$moments
  scale<-c(moments$mass,diag(moments$scatter[predictors,predictors])+
    moments$mass*moments$center[predictors]^2)
  pairs<-unlist(lapply(seq_along(beta),function(i)lapply(seq_len(i),function(j)c(i,j))),recursive=FALSE)
  expected<-vapply(pairs,function(ij)h[ij[1L],ij[2L]],numeric(1))
  amplitude<-vapply(pairs,function(ij)sqrt(scale[ij[1L]]*scale[ij[2L]]),numeric(1))
  found<-integer()
  for(path in groups[[group]]) {
    z<-readRDS(path)
    stopifnot(identical(z$signature$dataset,dataset),identical(z$signature$coefficients,beta))
    ids<-unlist(z$signature$outputs);error<-abs(z$pass$value-expected[ids])
    bound<-z$pass$error+amplitude[ids]*z$pass$function_error[['information']]
    stopifnot(all(is.finite(error)),all(is.finite(bound)),all(error<=bound))
    found<-c(found,ids)
    records[[length(records)+1L]]<-data.frame(pass=as.integer(group),entry=ids,error=error,bound=bound)
  }
  stopifnot(identical(sort(found),seq_along(expected)))
}
out<-do.call(rbind,records)
write.csv(out[order(out$pass,out$entry),],output,row.names=FALSE)
print(c(entries=nrow(out),maximum_error=max(out$error),maximum_bound=max(out$bound),
  maximum_error_bound_ratio=max(out$error/out$bound)))
cat('PASS: every native information entry agrees with R inside its component bound.\n')
