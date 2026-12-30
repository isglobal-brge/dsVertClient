# A changed or replayed matching packet with three owners ends the session as an incident. Run from the package root:
#   DSVERT_TEST_ROOT=$(mktemp -d) Rscript tests/multi-owner-incident.R
# The client changes one character of a relayed packet, or delivers one twice. The receiving server refuses it,
# records a consistency incident with the sender and ends its session; a fresh login is then refused for that pair
# until its administrator clears the incident, and clearing it lets the servers match people again.
source("tests/step1-fixture.R")
root<-Sys.getenv("DSVERT_TEST_ROOT");stopifnot(nzchar(root))
set.seed(31)
ids<-sprintf("P%04d",sample.int(5000,300))
parts<-list(A=data.frame(id=sample(ids[1:200])),B=data.frame(id=sample(ids[51:250])),C=data.frame(id=sample(ids[c(1:100,151:300)])))
relay<-dsVertClient:::.vert_relay_call
results<-character()
for(mode in c("changed","replayed")) {
  base<-file.path(root,mode);calls<-0L
  fx<-step1_fixture(parts,base)
  testthat::local_mocked_bindings(.vert_relay_call=function(conn,session,action,tokens,budget) {
    calls<<-calls+1L
    if(calls>=12L&&length(tokens)&&calls<1000L) {
      calls<<-1000L
      if(mode=="changed"){t<-tokens[1];i<-nchar(t)-12L;substr(t,i,i)<-if(substr(t,i,i)=="A")"B" else "A";tokens[1]<-t}
      else tokens<-c(tokens[1],tokens)
    }
    relay(conn,session,action,tokens,budget)
  },.package="dsVertClient")
  first<-tryCatch({ds.vert.align("D",id="id",datasources=fx$conns);"ok"},error=conditionMessage)
  testthat::local_mocked_bindings(.vert_relay_call=relay,.package="dsVertClient")
  stopifnot(grepl("locked until its administrator clears the incident",first))
  fx$cleanup()
  fx<-step1_fixture(parts,base)
  again<-tryCatch({ds.vert.align("D",id="id",datasources=fx$conns);"ok"},error=conditionMessage)
  stopifnot(grepl("locked after a consistency incident",again))
  fx$cleanup()
  # The administrator of the server that recorded it clears the incident locally.
  site<-names(fx$roots)[vapply(fx$roots,function(r)length(Sys.glob(file.path(r,"*","cross-incident-*.json")))+
    length(Sys.glob(file.path(r,"cross-incident-*.json")))>0,logical(1))]
  stopifnot(length(site)==1L)
  record<-c(Sys.glob(file.path(fx$roots[[site]],"*","cross-incident-*.json")),Sys.glob(file.path(fx$roots[[site]],"cross-incident-*.json")))
  folder<-dirname(record[1])
  peer<-jsonlite::fromJSON(readLines(record[1],warn=FALSE))$Peer
  out<-system2(Sys.getenv("DSVERT_MPC_BINARY"),c("clear-cross-incident",folder,peer,shQuote(paste("test:",mode))),stdout=TRUE,stderr=TRUE)
  stopifnot(any(grepl('"cleared":true',out)))
  fx<-step1_fixture(parts,base)
  a<-ds.vert.align("D",id="id",datasources=fx$conns)
  stopifnot(a$n==100L)
  fx$cleanup()
  results[[mode]]<-sprintf("PASS  a %s packet: %s",mode,substr(gsub("\\s+"," ",first),1,150))
}
cat(results,sep="\n");cat("PASS: changed and replayed matching packets are incidents\n")
