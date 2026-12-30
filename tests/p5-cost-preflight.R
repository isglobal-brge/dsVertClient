# Installed integration: cost-only stops after admission/complete-cohort decision, before the final
# model plan/uploads; the ordinary path retains the estimate and R parity.
args <- commandArgs(TRUE)
source("tests/step1-fixture.R")
set.seed(5311)
D <- data.frame(id=1:60,x=rnorm(60),y=rnorm(60))
parts <- list(A=D[c("id","y")],B=D[c("id","x")])
if(length(args)>1L&&as.integer(args[2])==3L)parts$C <- D["id"]
f <- step1_fixture(parts,args[1])
invisible(ds.vert.align("D",id="id",datasources=f$conns))
requests <- character()
f$metrics$observe <- function(kind,bytes,seconds,expr) {
  if(kind=="request")requests <<- c(requests,as.character(expr))
}
options(dsvert.cost.only=TRUE)
e <- tryCatch(ds.vert.glm(y~x,"D",datasources=f$conns),dsvert_cost_only=function(e)e)
stopifnot(inherits(e,"dsvert_cost_only"),e$estimate$status=="undecided",e$estimate$n==60,
  any(grepl(if(length(parts)==2L)'action="admitted"' else 'action="prepare"',requests,fixed=TRUE)),
  !any(grepl('action="plan"',requests,fixed=TRUE)))
options(dsvert.cost.only=FALSE)
printed <- capture.output(fit <- ds.vert.glm(y~x,"D",datasources=f$conns))
stopifnot(!any(grepl("cost estimate|Unpriced|undecided", printed)))
stopifnot(max(abs(coef(fit)-coef(lm(y~x,D))))<1e-8,
  !is.null(attr(fit$moments,"cost.estimate")),
  identical(attr(fit$moments,"cost.actual")$complete_fit,FALSE))
options(dsvert.cost.only=TRUE)
cached <- tryCatch(ds.vert.glm(y~x,"D",datasources=f$conns),dsvert_cost_only=function(e)e)
stopifnot(inherits(cached,"dsvert_cost_only"),cached$estimate$assumptions$cached_initial_moments)
options(dsvert.cost.only=FALSE)
f$cleanup()
