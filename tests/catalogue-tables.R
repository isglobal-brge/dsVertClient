# Installed two-owner tables across owners compared with plain R on the pooled rows.
# Rscript tests/catalogue-tables.R 500 OUTPUT_DIRECTORY
args<-commandArgs(TRUE);n<-as.integer(args[1]);root<-args[2]
dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root,mustWork=TRUE)
source('tests/step1-fixture.R')
set.seed(20261234+n)
d<-data.frame(id=seq_len(n),smoke=factor(sample(c("no","yes"),n,TRUE,c(.6,.4))),
  age=factor(sample(c("young","mid","old"),n,TRUE)),site=factor(sample(c("north","south"),n,TRUE)))
d$case<-rbinom(n,1,plogis(-1+.8*(d$smoke=="yes")+.4*(d$age=="old")))
d$rare<-factor(ifelse(seq_len(n)<=2L,"r","c"))
d$x<-rnorm(n);d$x[seq.int(7L,n,by=29L)]<-NA
f<-step1_fixture(list(A=d[c('id','smoke','age','rare')],B=d[sample.int(n),c('id','case','site','x')]),root)
invisible(ds.vert.align('D',id='id',datasources=f$conns))
for(name in c('bytes','calls','request_bytes','reply_bytes'))f$metrics[[name]]<-0
start<-proc.time()[3]
cc<-d[stats::complete.cases(d$x)&d$x> -1.5,]
check<-function(name,a,b,tol=1e-12) {
  e<-max(abs(unlist(a)-unlist(b)));cat(sprintf("%-28s %.3g\n",name,e));if(!(e<=tol))stop(name," differs from R")
  e
}
errors<-c()
t1<-ds.vert.table("smoke","case",data='D',subset='x > -1.5',datasources=f$conns)
errors["table"]<-check("table",t1,table(factor(cc$smoke),factor(cc$case)))
chi<-ds.vert.chisq.test("smoke","case",data='D',subset='x > -1.5',datasources=f$conns)
ref<-chisq.test(table(cc$smoke,cc$case))
errors["chisq"]<-check("chisq.test",c(chi$statistic,chi$parameter,chi$p.value),c(ref$statistic,ref$parameter,ref$p.value))
chi3<-ds.vert.chisq.test("age","case",data='D',datasources=f$conns)
ref3<-chisq.test(table(d$age,d$case))
errors["chisq_3x2"]<-check("chisq.test 3x2",c(chi3$statistic,chi3$p.value,chi3$expected),c(ref3$statistic,ref3$p.value,ref3$expected))
fi<-ds.vert.fisher.test("smoke","case",data='D',subset='x > -1.5',datasources=f$conns)
reff<-fisher.test(table(cc$smoke,cc$case))
errors["fisher"]<-check("fisher.test",c(fi$p.value,fi$estimate,fi$conf.int),c(reff$p.value,reff$estimate,reff$conf.int))
mh<-ds.vert.mantelhaen.test("smoke","case","site",data='D',datasources=f$conns)
refm<-mantelhaen.test(table(d$smoke,d$case,d$site))
errors["mantelhaen"]<-check("mantelhaen.test",c(mh$statistic,mh$p.value,mh$estimate,mh$conf.int),
  c(refm$statistic,refm$p.value,refm$estimate,refm$conf.int))
mh2<-ds.vert.mantelhaen.test("smoke","site","age",data='D',datasources=f$conns)
refm2<-mantelhaen.test(table(d$smoke,d$site,d$age))
errors["mantelhaen_local"]<-check("mantelhaen.test, strata at A",c(mh2$statistic,mh2$p.value),c(refm2$statistic,refm2$p.value))
epi<-ds.vert.epi2x2("smoke","case",data='D',datasources=f$conns)
epir<-dsVertClient:::ds.vertEpi2x2(table(d$smoke,d$case))
errors["epi2x2"]<-check("epi2x2",unlist(epi[c("risks","risk_difference","risk_ratio","odds_ratio")]),
  unlist(epir[c("risks","risk_difference","risk_ratio","odds_ratio")]))
standard<-c(young=30000,mid=40000,old=30000)
ds<-ds.vert.standardize("case","age",data='D',standard=standard,method="direct",datasources=f$conns)
tab<-table(d$age,d$case);dsr<-dsVertClient:::ds.vertDirectStandardization(tab[,"1"],rowSums(tab),standard[rownames(tab)])
errors["direct"]<-check("direct standardisation",c(ds$estimate,ds$conf_int),c(dsr$estimate,dsr$conf_int))
refused<-tryCatch({ds.vert.table("rare","case",data='D',datasources=f$conns);FALSE},error=function(e)grepl("nfilter",conditionMessage(e)))
cat("rare cell refused:",refused,"\n")
elapsed<-proc.time()[3]-start
result<-data.frame(family="tables",n=n,seconds=elapsed,bytes=f$metrics$bytes,calls=f$metrics$calls,t(errors),refused=refused)
write.csv(result,file.path(root,'result.csv'),row.names=FALSE);print(result)
stopifnot(refused);f$cleanup();cat('PASS: tables across owners\n')
