# Exercise the existing production refusal before any count producer is called.
api <- new.env(parent=globalenv());sys.source("R/tables.R",envir=api)
api$.dsvert_datasources <- identity
api$.vert_model_call <- function(...)list()
api$.vert_model_recipe <- function(...)list(expressions=list(
  list(id="a",site="A"),list(id="b",site="B")))
api$.vert_table_run <- function(...)stop("Count producer must not be reached")
for(owners in 2:3) {
  conns <- setNames(as.list(seq_len(owners)),LETTERS[seq_len(owners)])
  message <- tryCatch({api$.vert_table(c("a","b"),"D",NULL,NULL,conns);""},error=conditionMessage)
  stopifnot(identical(message,"Tables across hospitals wait for the protected comparison that keeps small cells hidden"))
}
# All new composition code belongs only to explicit test files; no registration
# or generic worker command can source either R harness.
files <- c(list.files("R",full.names=TRUE),"NAMESPACE","DESCRIPTION")
text <- unlist(lapply(files,readLines,warn=FALSE))
stopifnot(!any(grepl("p5-hidden-counts|joint-guard-reference|protected-guard|runHiddenCounts|runJointGuard|GuardFixture|GuardProtected",text,fixed=FALSE)))
cat("PASS: production cross-owner table gate and test-only call boundary\n")
