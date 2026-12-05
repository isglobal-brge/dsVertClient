args <- commandArgs(TRUE)
out <- normalizePath(args[[1L]],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(DSI);library(DSLite);library(dsVertClient)
source('bench/federation/fixture.R')
n <- 24L; set.seed(193)
parts <- list(A=data.frame(id=seq_len(n),x1=c(1,rep(0,n-1L)),y=rnorm(n),
  binary=rep(0:1,n/2),count=rep(0:3,n/4),category=factor(rep(c('a','b','c'),each=8)),
  time=seq_len(n),event=c(rep(0:1,10),0,1,0,0),group=rep(1:6,each=4),ipw=2),
 B=data.frame(id=seq_len(n),x2=rnorm(n)))
parts$A$a_leq <- as.numeric(as.integer(parts$A$category) <= 1L)
parts$A$b_leq <- as.numeric(as.integer(parts$A$category) <= 2L)
parts$A$b_ind <- as.numeric(parts$A$category == 'b')
parts$A$c_ind <- as.numeric(parts$A$category == 'c')
f<-provision_federation(parts,file.path(out,'custodians'),Sys.getenv('DSVERT_MPC_BINARY'),worker=TRUE)
conns<-f$conns;ds.psiAlign('D','id','DA',datasources=conns)
glm_call <- function(response,family) ds.vertGLM(reformulate(c('x1','x2'),response),
 data='DA',family=family,lambda=0,verbose=FALSE,datasources=conns)
cases <- list(
 gaussian=function()glm_call('y','gaussian'),
 binomial=function()glm_call('binary','binomial'),
 poisson=function()glm_call('count','poisson'),
 negative_binomial=function()ds.vertNB(count~x1+x2,data='DA',verbose=FALSE,datasources=conns),
 ordinal=function()ds.vertOrdinal(category~x1+x2,data='DA',levels_ordered=c('a','b','c'),verbose=FALSE,datasources=conns),
 multinomial=function()ds.vertMultinom(category~x1+x2,data='DA',classes=c('a','b','c'),verbose=FALSE,datasources=conns),
 lasso=function()ds.vertLASSOProximal(glm_call('y','gaussian'),lambda=.01),
 lmm=function()ds.vertLMM(y~x1+x2,data='DA',cluster_col='group',verbose=FALSE,datasources=conns),
 glmm=function()ds.vertGLMM(binary~x1+x2,data='DA',cluster_col='group',verbose=FALSE,datasources=conns),
 gee=function()ds.vertGEE(y~x1+x2,data='DA',id_col='group',verbose=FALSE,datasources=conns),
 cox=function()ds.vertCox(survival::Surv(time,event)~x1+x2,data='DA',verbose=FALSE,datasources=conns),
 ipw=function()ds.vertIPW(y~x1+x2,binary~x1+x2,data='DA',weights_column='ipw',verbose=FALSE,datasources=conns),
 multiple_imputation=function()ds.vertMI(y~x1+x2,data='DA',impute_columns='x2',m=2,verbose=FALSE,datasources=conns))
rows <- lapply(names(cases),function(name){
 t0<-proc.time()[[3L]]
 previous_errors<-length(f$diagnostics$errors)
 error<-tryCatch({cases[[name]]();NULL},error=identity)
 message<-if(is.null(error))'output was released' else conditionMessage(error)
 row<-data.frame(family=name,elapsed=proc.time()[[3L]]-t0,
   refused=!is.null(error)&&any(grepl('filter threshold|nfilter|disclosure|too many parameters',
     c(message,tail(f$diagnostics$errors,length(f$diagnostics$errors)-previous_errors)))),message=message)
 print(row);row
})
result<-do.call(rbind,rows)
write.csv(result,file.path(out,'refusals.csv'),row.names=FALSE)
DSI::datashield.logout(conns)
stopifnot(all(result$refused))
