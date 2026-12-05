args <- commandArgs(TRUE)
`%||%` <- function(a,b) if(is.null(a)) b else a
kind <- args[[1L]]; out <- normalizePath(args[[2L]],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(DSI); library(DSLite); library(dsVertClient)
source('bench/federation/fixture.R')
set.seed(1264); n <- as.integer(Sys.getenv('DSVERT_DERIVED_N', '64'))
stopifnot(n >= 20L, n %% 4L == 0L)
corstr <- Sys.getenv('DSVERT_GEE_CORSTR', 'independence')
x1 <- rnorm(n,sd=.3); x2 <- rnorm(n,sd=.3); g <- rep(1:4,each=n/4)
visit <- rep(seq_len(n/4),4)
y <- .1 + .6*x1 - .3*x2 + rnorm(n,sd=.3)
D <- data.frame(y,x1,x2,g,visit)
reference <- if(kind=='lasso') glmnet::glmnet(as.matrix(D[c('x1','x2')]),y,
  lambda=.01,alpha=1,standardize=FALSE,thresh=1e-12) else
  geepack::geeglm(y~x1+x2,id=g,waves=visit,data=D,corstr=corstr,
    control=geepack::geese.control(1e-10,100L))
parts <- list(A=data.frame(id=seq_len(n),y,x1,g,visit),B=data.frame(id=seq_len(n),x2))
fixture <- provision_federation(parts,file.path(out,'custodians'),Sys.getenv('DSVERT_MPC_BINARY'),worker=TRUE)
conns <- fixture$conns; fit <- NULL; status <- 'ok'; t0 <- proc.time()[[3L]]
tryCatch({
 ds.psiAlign('D','id','DA',datasources=conns)
 if(kind=='lasso') {
  ols <- ds.vertGLM(y~x1+x2,data='DA',family='gaussian',lambda=0,tol=1e-7,datasources=conns)
  fit <- ds.vertLASSOProximal(ols,lambda=.01,tol=1e-10)
 } else fit <- ds.vertGEE(y~x1+x2,data='DA',id_col='g',order_col=if(corstr=='ar1')'visit' else NULL,
   family='gaussian',corstr=corstr,tol=1e-7,datasources=conns)
},error=function(e)status <<- conditionMessage(e))
elapsed <- proc.time()[[3L]]-t0
try(DSI::datashield.logout(conns),silent=TRUE)
beta_ref <- if(kind=='lasso') as.numeric(coef(reference)) else coef(reference)
se_ref <- if(kind=='lasso') NULL else sqrt(diag(vcov(reference)))
row <- data.frame(family=kind,corstr=if(kind=='lasso')NA_character_ else corstr,n=n,p=2,elapsed=elapsed,status=status,
 converged=if(is.null(fit)) FALSE else isTRUE(fit$converged %||% fit$fit$converged),
 coefficient_error=if(is.null(fit)) NA_real_ else max(abs(fit$coefficients-beta_ref)),
 se_error=if(is.null(fit)||is.null(se_ref)) NA_real_ else max(abs(fit$robust_se-se_ref)))
row <- validate_comparison(row, if(kind=="lasso") 1e-6 else 1e-5, kind!="lasso")
status <- row$status
write.csv(row,file.path(out,paste0(kind,'.csv')),row.names=FALSE)
saveRDS(list(result=row,fit=fit,reference=list(beta=beta_ref,se=se_ref)),file.path(out,paste0(kind,'.rds')))
print(row)
if(!identical(status,'ok'))quit(status=1L)
