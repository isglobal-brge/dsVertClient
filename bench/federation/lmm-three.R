args <- commandArgs(TRUE)
out <- normalizePath(args[[1L]],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(DSI); library(DSLite); library(dsVertClient)
source("bench/federation/fixture.R")
set.seed(1029)
n <- 96L; g <- factor(rep(1:8,each=12)); x1 <- rnorm(n,sd=.3); x2 <- rnorm(n,sd=.3); x3 <- rnorm(n,sd=.3)
y <- .3 + .4*x1 - .2*x2 + .1*x3 + rnorm(8,sd=.6)[g] + rnorm(n,sd=.4)
reference <- lme4::lmer(y ~ x1 + x2 + x3 + (1|g), REML=TRUE)
parts <- list(A=data.frame(id=seq_len(n),y,x1,g), B=data.frame(id=seq_len(n),x2), C=data.frame(id=seq_len(n),x3))
fixture <- provision_federation(parts,file.path(out,"custodians"),Sys.getenv("DSVERT_MPC_BINARY"),worker=TRUE)
conns <- fixture$conns; fit <- NULL; status <- "ok"; t0 <- proc.time()[[3L]]
tryCatch({
 ds.psiAlign("D","id","DA",datasources=conns)
 fit <- ds.vertLMM(y ~ x1 + x2 + x3,data="DA",cluster_col="g",tol=1e-7,datasources=conns)
},error=function(e) status <<- conditionMessage(e))
elapsed <- proc.time()[[3L]]-t0
try(DSI::datashield.logout(conns),silent=TRUE)
row <- data.frame(family="LMM",servers=3,n=n,p=3,elapsed=elapsed,status=status,
 converged=if(is.null(fit)) FALSE else fit$converged,
 coefficient_error=if(is.null(fit)) NA_real_ else max(abs(fit$coefficients-lme4::fixef(reference))),
 se_error=if(is.null(fit)) NA_real_ else max(abs(fit$std_errors-sqrt(diag(as.matrix(vcov(reference)))))))
row <- validate_comparison(row, 1e-5, TRUE)
status <- row$status
write.csv(row,file.path(out,"lmm.csv"),row.names=FALSE)
saveRDS(list(result=row, fit=fit, reference=list(beta=lme4::fixef(reference),se=sqrt(diag(as.matrix(vcov(reference)))),sigma2=sigma(reference)^2,random=as.numeric(lme4::VarCorr(reference)[[1L]]))),file.path(out,"lmm.rds"))
print(row)
if(!identical(status,"ok"))quit(status=1L)
