# DSVERT_BENCH_CACHE=CACHE Rscript tests/catalogue-row3-private-continue.R FAMILY N OUT
# Repeat with unchanged packages and cache, a fresh OUT, and an external <15 min
# deadline. Sum all segment.json / resource records, including failed attempts.
cache_root<-Sys.getenv('DSVERT_BENCH_CACHE');stopifnot(nzchar(cache_root))
dir.create(cache_root,recursive=TRUE,showWarnings=FALSE)
code<-readLines('tests/catalogue-row3-private.R')
code<-sub("f<-step1_fixture(lapply(owners,function(cols)d[sample.int(n),cols,drop=FALSE]),root)",
  "f<-step1_fixture(lapply(owners,function(cols)d[sample.int(n),cols,drop=FALSE]),file.path(cache_root,'services'))",code,fixed=TRUE)
code<-sub("invisible(ds.vert.align('D',id='id',datasources=f$conns))",
  "ticket<-file.path(cache_root,'alignment.rds');aligned<-if(file.exists(ticket))ds.vert.align(readRDS(ticket),datasources=f$conns) else ds.vert.align('D',id='id',datasources=f$conns);saveRDS(aligned,ticket)",code,fixed=TRUE)
first<-grep("original<-getFromNamespace",code,fixed=TRUE);last<-grep("},.package='dsVertClient',.env=globalenv())",code,fixed=TRUE)
stopifnot(length(first)==1L,length(last)==1L)
code<-c(code[seq_len(first-1L)],readLines('tests/row3-cache.R'),code[seq.int(last+1L,length(code))])
completed<-FALSE
tryCatch({eval(parse(text=code),envir=globalenv());completed<-TRUE},benchmark_checkpoint=function(e)message(conditionMessage(e)),
  finally={if(exists('f',envir=globalenv())) {
    if(exists('start',envir=globalenv()))writeLines(jsonlite::toJSON(list(seconds=unname(proc.time()[3]-start),bytes=f$metrics$bytes,
      calls=f$metrics$calls,completed=completed),auto_unbox=TRUE,pretty=TRUE),file.path(root,'segment.json'))
    try(f$cleanup(),silent=TRUE)
  }})
