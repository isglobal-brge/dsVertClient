source("tests/step1-fixture.R")
root<-Sys.getenv("DSVERT_TEST_ROOT")
set.seed(12)
parts<-list(A=data.frame(id=sample(1:40),x=rnorm(40)),
  B=data.frame(id=sample(11:50),y=rnorm(40)),C=data.frame(id=sample(21:60),z=rnorm(40)))
fixture<-step1_fixture(parts,root)
fed<-ds.vert.align("D",id="id",datasources=fixture$conns)
check_rows<-function(fixture) {
  frames<-lapply(fixture$server$getSessionIds(),function(s)get("D_aligned",envir=fixture$server$getSession(s)))
  stopifnot(all(vapply(frames,function(x)identical(x$id,frames[[1]]$id),logical(1))))
  got<-Reduce(function(x,y)merge(x,y,by="id"),frames)
  want<-Reduce(function(x,y)merge(x,y,by="id"),parts)
  attr(got,"dsvert.alignment")<-NULL
  stopifnot(isTRUE(all.equal(got,want,check.attributes=FALSE)))
}
check_rows(fixture)
stopifnot(fed$n==20L,!fed$reused)
path<-file.path(root,"alignment.rds");saveRDS(fed,path)
again<-ds.vert.align(readRDS(path),datasources=fixture$conns)
stopifnot(again$reused,again$n==20L)
fixture$cleanup()
# A lost login has no worker state; only the service's key files survive.
parts$A$x<-parts$A$x+1
fixture<-step1_fixture(parts,root)
again<-ds.vert.align(readRDS(path),datasources=fixture$conns)
stopifnot(again$reused,again$n==20L)
check_rows(fixture)
fixture$cleanup()
# Changes to identifier positions require a fresh match.
parts$B<-parts$B[rev(seq_len(nrow(parts$B))),]
fixture<-step1_fixture(parts,root)
again<-ds.vert.align(readRDS(path),datasources=fixture$conns)
stopifnot(!again$reused,again$n==20L)
check_rows(fixture)
fixture$cleanup()
cat("PASS: merge parity, saved RDS, same-login reuse, lost-login reuse, covariate change, identifier reorder rematch\n")
