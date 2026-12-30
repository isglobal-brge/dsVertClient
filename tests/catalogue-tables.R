# Installed tables: one-owner tables equal R; tables across owners are refused
# before any count is formed (small cells must stay hidden from the other owner).
# Rscript tests/catalogue-tables.R 500 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);n<-as.integer(args[1]);root<-args[2]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261234+n)
d<-data.frame(id=seq_len(n),x=rnorm(n));d$smoke<-factor(ifelse(d$x>0,'yes','no'))
d$site<-factor(sample(c('north','south'),n,TRUE));d$case<-factor(sample(c('case','control'),n,TRUE))
f<-step1_fixture(list(A=d[c('id','smoke','site','x')],B=d[sample.int(n),c('id','case')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
t1<-ds.vert.table('smoke','site',data='D',datasources=f$conns)
errors<-c(one_owner=max(abs(unclass(t1)-unclass(table(d$smoke,d$site)))))
refused<-tryCatch({ds.vert.table('smoke','case',data='D',datasources=f$conns);FALSE},
  error=function(e)grepl('keeps small cells hidden',conditionMessage(e)))
errors['cross_owner_refused']<-as.numeric(!refused)
print(errors);stopifnot(all(errors==0));f$cleanup();cat('PASS: one-owner tables and the cross-owner refusal\n')
