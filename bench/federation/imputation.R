args <- commandArgs(TRUE); out <- normalizePath(args[[1L]],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(DSI); library(DSLite); library(dsVertClient)
source('bench/federation/fixture.R')
set.seed(4812); n <- 48L; x1 <- rnorm(n,sd=.2); x2 <- rnorm(n,sd=.2)
y <- .1+.6*x1-.3*x2+rnorm(n,sd=.2); x1[seq_len(8)] <- NA_real_
parts <- list(A=data.frame(id=seq_len(n),y,x1),B=data.frame(id=seq_len(n),x2))
f <- provision_federation(parts,file.path(out,'custodians'),Sys.getenv('DSVERT_MPC_BINARY'),worker=TRUE)
conns <- f$conns; fit <- NULL; status <- 'ok'; elapsed <- system.time(tryCatch({
 ds.psiAlign('D','id','DA',na.action='none',datasources=conns)
 fit <- ds.vertMI(y~x1+x2,data='DA',impute_columns='x1',m=2,seed=12L,tol=1e-7,datasources=conns)
},error=function(e)status <<- conditionMessage(e)))[['elapsed']]
reference <- NULL
if(!is.null(fit)) {
 # Administrator-only oracle: inspect the two server working frames after
 # the distributed fit. This is not a registered analyst release endpoint.
 sessions <- f$server$getSessionIds()
 owner <- sessions[vapply(sessions,function(s)'y' %in% names(f$server$getSessionData(s,'D')),logical(1L))]
 peer <- setdiff(sessions,owner)
 objects <- ls(f$server$getSession(owner),pattern='^dsvert_mi_[a-f0-9]{32}$')
 refs <- lapply(objects,function(object) {
  a <- f$server$getSessionData(owner,object); b <- f$server$getSessionData(peer,object)
  joined <- cbind(a,b[setdiff(names(b),names(a))]); stats::glm(y~x1+x2,data=joined)
 })
 stopifnot(length(refs)==2L)
 beta <- do.call(cbind,lapply(refs,coef)); within <- Reduce('+',lapply(refs,vcov))/2
 reference <- list(beta=rowMeans(beta),covariance=within+1.5*stats::cov(t(beta)))
}
DSI::datashield.logout(conns)
row <- data.frame(family='multiple_imputation',n=n,p=2,m=2,elapsed=elapsed,status=status,
 converged=!is.null(fit)&&all(vapply(fit$fits,function(x)isTRUE(x$converged),logical(1L))),
 coefficient_error=if(is.null(reference))NA_real_ else max(abs(fit$coefficients-reference$beta)),
 se_error=if(is.null(reference))NA_real_ else max(abs(fit$std_errors-sqrt(diag(reference$covariance)))))
row <- validate_comparison(row, 1e-6, TRUE)
status <- row$status
print(row); write.csv(row,file.path(out,'imputation.csv'),row.names=FALSE)
saveRDS(list(result=row,fit=fit,reference=reference),file.path(out,'imputation.rds'))
if(!identical(status,'ok'))quit(status=1L)
