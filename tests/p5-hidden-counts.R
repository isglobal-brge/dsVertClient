# Opt-in step-M fixture. All owner data here are synthetic; entry is the test
# dealer. No installed method or production gate is modified.
# Usage: Rscript tests/p5-hidden-counts.R BINARY SCRATCH OWNERS DSBASE_TABLE_SOURCE
args <- commandArgs(TRUE)
library(jsonlite)
binary <- normalizePath(args[1]); root <- normalizePath(args[2], mustWork=FALSE)
owners <- as.integer(args[3]); stopifnot(owners %in% 2:3)
dir.create(root, recursive=TRUE, showWarnings=FALSE, mode="0700")
sha <- function(path) { con<-file(path,"rb");on.exit(close(con));paste0(openssl::sha256(con)) }
binary_sha256 <- sha(binary)

# Execute the supplied dsBase tableDS source, replacing only its package
# settings lookup with the fixture's settings. Retain all disclosure logic.
dsbase <- new.env(parent=globalenv()); sys.source(args[4], envir=dsbase)
settings_call <- function(x) {
  if(identical(x, quote(dsBase::listDisclosureSettingsDS()))) return(quote(settings))
  if(is.call(x)) return(as.call(lapply(as.list(x), settings_call)))
  x
}
body(dsbase$tableDS) <- settings_call(body(dsbase$tableDS))
glm_source <- file.path(dirname(args[4]),"glmDS1.R")
sys.source(glm_source,envir=dsbase)
saturation_rule <- Filter(function(x)is.call(x)&&identical(x[[1]],as.name("if"))&&
  identical(x[[2]],quote(num.p>nfilter.glm*num.N)),as.list(body(dsbase$glmDS1)))
stopifnot(length(saturation_rule)==1L)
dsbase_table <- function(d, tab) {
  dsbase$settings <- list(nfilter.tab=tab)
  e <- list2env(as.list(d), parent=globalenv()); vars <- names(d)
  a <- list(rvar.transmit=vars[1], cvar.transmit=if(length(vars)>1)vars[2],
    stvar.transmit=if(length(vars)>2)vars[3], rvar.all.unique.levels.transmit=paste(levels(d[[1]]),collapse=","),
    cvar.all.unique.levels.transmit=if(length(vars)>1)paste(levels(d[[2]]),collapse=","),
    stvar.all.unique.levels.transmit=if(length(vars)>2)paste(levels(d[[3]]),collapse=","),
    exclude.transmit=NULL, useNA.transmit="no", force.nfilter.transmit=NULL)
  tryCatch(do.call(dsbase$tableDS,a,envir=e), error=conditionMessage)
}

expand <- function(counts, dims, labels=NULL) {
  if(is.null(labels)) labels <- lapply(dims, function(n) paste0("L",seq_len(n)))
  grid <- expand.grid(labels, KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  names(grid) <- letters[seq_along(dims)]
  d <- grid[rep(seq_len(nrow(grid)), counts),,drop=FALSE]
  for(j in seq_along(d)) d[[j]] <- factor(d[[j]], levels=labels[[j]])
  rownames(d) <- NULL; d
}
fixtures <- list(
  one_dimension=expand(c(3,8,0),3),
  zero_cell=expand(c(0,8,7,9),c(2,2)),
  rectangular=expand(c(3,5,8,4,7,10),c(2,3)),
  stratified=expand(c(3,6,9,4,5,8,4,6,7,3,5,9),c(2,2,3)),
  stratified_general=expand(rep(6,12),c(2,3,2)),
  empty_stratum=expand(c(0,0,0,0,6,6,6,6),c(2,2,2)),
  unused_levels=expand(c(4,5,0,6,7,0),c(3,2),list(c("z","a","empty"),c("no","yes"))),
  small_one=expand(c(1,8,7,9),c(2,2)),
  below_threshold=expand(c(2,8,7,9),c(2,2)),
  at_threshold=expand(c(3,8,7,9),c(2,2)),
  stricter_owner=expand(c(3,8,7,9),c(2,2)),
  private_eligibility=expand(rep(8,8),c(2,2,2)))
requests <- list(); refs <- list(); dsbase_checks <- 0L
for(name in names(fixtures)) {
  d <- fixtures[[name]]; n <- nrow(d); who <- (seq_along(d)-1L)%%owners+1L
  masks <- matrix(TRUE,n,owners)
  if(name=="private_eligibility") {
    # Different hospitals exclude different people; missingness is local too.
    d[1,1] <- NA; d[12,2] <- NA
    for(o in seq_len(owners)) masks[seq.int(2L+o,n,by=19L),o] <- FALSE
  }
  for(j in seq_along(d)) masks[,who[j]] <- masks[,who[j]] & !is.na(d[[j]])
  joint <- apply(masks,1,all)
  ref <- do.call(table,c(as.list(d[joint,,drop=FALSE]),list(useNA="no")))
  grid <- expand.grid(lapply(d,levels),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  count <- nrow(grid)
  terms <- lapply(seq_len(n),function(i) lapply(seq_len(owners),function(o) {
    v <- rep(as.integer(masks[i,o]),count+1L)
    for(j in which(who==o)) v[-1L] <- v[-1L]*as.integer(!is.na(d[i,j]) & grid[[j]]==as.character(d[i,j]))
    v
  }))
  tab <- rep(3L,owners); if(name=="stricter_owner")tab[owners]<-4L
  reference <- dsbase_table(d[joint,,drop=FALSE],max(tab))
  pass <- inherits(reference,"table")
  if(pass) stopifnot(identical(as.integer(ref),as.integer(reference)))
  dsbase_checks <- dsbase_checks+1L
  requests[[length(requests)+1L]] <- list(Name=name,Mode="table",Owners=owners,Terms=terms,Tab=tab,
    Subset=rep(3L,owners),GLM=rep("1/3",owners),Parameters=0L,Revisions=paste0("source-",seq_len(owners)))
  refs[[name]] <- list(pass=pass,table=ref)
}

# Joint level counts, including levels emptied by another owner's eligibility.
# One input slot per factor/binary level, as core admission specifies. N and
# parameter saturation are protected too. Only N accompanies the later result.
for(name in c("admission_pass","admission_small","admission_absent","subset_fail","saturation_equal","saturation_fail")) {
  n <- 18L; d <- data.frame(a=factor(rep(c("a","b"),c(9,9))),
                           b=factor(rep(c("x","y","z"),6)))
  masks <- matrix(TRUE,n,owners)
  if(name=="admission_small") masks[2:9,owners] <- FALSE
  if(name=="admission_absent") masks[1:9,owners] <- FALSE
  if(name=="subset_fail") masks[3:n,owners] <- FALSE
  # For the subset-only fixture use a constant factor with no small nonzero level.
  if(name=="subset_fail")d <- data.frame(a=factor(rep("a",n)))
  who <- (seq_along(d)-1L)%%owners+1L
  slots <- do.call(rbind,lapply(seq_along(d),function(j)data.frame(j=j,level=levels(d[[j]]))))
  terms <- lapply(seq_len(n),function(i)lapply(seq_len(owners),function(o) {
    v <- rep(as.integer(masks[i,o]),nrow(slots)+1L)
    for(h in seq_len(nrow(slots)))if(who[slots$j[h]]==o)v[h+1L]<-v[h+1L]*as.integer(d[i,slots$j[h]]==slots$level[h])
    v
  }))
  joint <- apply(masks,1,all); counts <- unlist(lapply(d,function(x)table(x[joint])))
  parameters <- if(name=="saturation_equal")6L else if(name=="saturation_fail")7L else 2L
  level_pass <- all(vapply(d,function(x)inherits(dsbase_table(data.frame(level=x[joint]),3),"table"),logical(1)))
  rule_env <- list2env(list(num.p=parameters,num.N=sum(joint),nfilter.glm=1/3,glm.saturation.invalid=0))
  eval(saturation_rule[[1]],rule_env)
  pass <- sum(joint)>=3 && level_pass && rule_env$glm.saturation.invalid==0
  stopifnot(identical(level_pass,all(counts==0|counts>=3)))
  requests[[length(requests)+1L]] <- list(Name=name,Mode="admission",Owners=owners,Terms=terms,
    Tab=rep(3L,owners),Subset=rep(3L,owners),GLM=rep("1/3",owners),Parameters=parameters,
    Revisions=paste0("admission-source-",seq_len(owners)))
  refs[[name]] <- list(pass=pass,N=sum(joint))
}
input <- file.path(root,"input.json"); output <- file.path(root,"output.json")
write_json(requests,input,auto_unbox=TRUE,digits=16)
rc <- system2(binary,c("-test.run=^TestHiddenCountsFile$","-test.v","-test.timeout=870s"),
  env=c(paste0("DSVERT_P5_COUNTS_INPUT=",input),paste0("DSVERT_P5_COUNTS_OUTPUT=",output),"GOMEMLIMIT=1250MiB"),
  stdout=file.path(root,"native.log"),stderr=file.path(root,"native.err"),timeout=880)
stopifnot(rc==0)
actual <- fromJSON(output,simplifyVector=FALSE)

# Use the existing public R result constructors with the table supplied only
# by the synthetic client's reconstructed release. This binding lives solely
# in this test environment; the installed cross-owner refusal is untouched.
api <- new.env(parent=globalenv()); sys.source("R/tables.R",envir=api)
api$.vert_na_action <- function(x)x
api$.vert_table <- function(...) released
comparisons <- 0L; max_error <- 0
compare <- function(got,want) {
  got <- tryCatch(force(got),error=conditionMessage)
  want <- tryCatch(force(want),error=conditionMessage)
  if(is.character(got)||is.character(want)) {
    stopifnot(identical(got,want));comparisons<<-comparisons+1L;return(invisible(NULL))
  }
  # Transport metadata and the dsVert display label are not R test statistics.
  attributes(got)[c("table","traffic")] <- NULL
  got$data.name <- want$data.name
  if(!is.null(got$observed))attributes(got$observed)[c("traffic","runs")] <- NULL
  stopifnot(isTRUE(all.equal(got,want,tolerance=1e-8)))
  numeric <- c("statistic","parameter","p.value","estimate","null.value","conf.int","observed","expected","residuals","stdres")
  for(k in numeric)if(!is.null(got[[k]])) {
    delta <- abs(as.numeric(got[[k]])-as.numeric(want[[k]])); delta <- delta[is.finite(delta)]
    if(length(delta))max_error <<- max(max_error,max(delta))
  }
  comparisons <<- comparisons+1L
}
for(result in actual) {
  ref <- refs[[result$name]]
  stopifnot(identical(result$pass,ref$pass),all(unlist(result$owner_bits)==ref$pass),
    result$owner_count_releases==0,result$released_bits==1,!result$production_release)
  if(!result$pass) { stopifnot(is.null(result$client_counts)); next }
  if(result$mode=="admission") { stopifnot(identical(as.numeric(unlist(result$client_counts)),as.numeric(ref$N))); next }
  released <- as.table(array(as.integer(unlist(result$client_counts)),dim(ref$table),dimnames(ref$table)))
  stopifnot(identical(released,ref$table))
  comparisons <- comparisons+1L
  if(length(dim(released))==2L) {
    for(correct in c(TRUE,FALSE))compare(suppressWarnings(api$ds.vert.chisq.test("a","b",correct=correct)),
      suppressWarnings(chisq.test(ref$table,correct=correct)))
    for(alternative in c("two.sided","less","greater")) {
      compare(api$ds.vert.fisher.test("a","b",alternative=alternative,conf.level=.9),
        fisher.test(ref$table,alternative=alternative,conf.level=.9))
    }
    compare(api$ds.vert.fisher.test("a","b",conf.int=FALSE),fisher.test(ref$table,conf.int=FALSE))
    compare({set.seed(5317);api$ds.vert.fisher.test("a","b",simulate.p.value=TRUE,B=99)},
      {set.seed(5317);fisher.test(ref$table,simulate.p.value=TRUE,B=99)})
  }
  if(length(dim(released))==3L)
    for(exact in c(FALSE,TRUE))for(correct in c(FALSE,TRUE))for(alternative in c("two.sided","less","greater"))
      compare(api$ds.vert.mantelhaen.test("a","b","c",exact=exact,correct=correct,alternative=alternative,conf.level=.9),
        mantelhaen.test(ref$table,exact=exact,correct=correct,alternative=alternative,conf.level=.9))
}
write_json(list(owners=owners,dsbase_table_checks=dsbase_checks,R_comparisons=comparisons,
  binary_sha256=binary_sha256,dsbase_table_sha256=sha(args[4]),dsbase_glm_sha256=sha(glm_source),
  dsbase_admission_checks=6L,maximum_error=max_error,results=actual,production_release=FALSE),file.path(root,"counts-results.json"),
  auto_unbox=TRUE,pretty=TRUE,digits=16)
cat("PASS: hidden counts and R table inference,",owners,"owners,",comparisons,"comparisons\n")
