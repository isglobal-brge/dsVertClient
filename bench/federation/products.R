args <- commandArgs(TRUE)
out <- normalizePath(args[[1L]],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(DSI); library(DSLite); library(dsVertClient)
source('bench/federation/fixture.R')
n <- 24L; y <- seq_len(n)/25; g <- rep(1:6,each=4); visit <- rep(c(3,1,4,2),6)
parts <- list(A=data.frame(id=seq_len(n),y,x1=y*.2,g,visit),
              B=data.frame(id=seq_len(n),x2=rev(y)*.3))
f <- provision_federation(parts,file.path(out,'custodians'),Sys.getenv('DSVERT_MPC_BINARY'),worker=TRUE)
conns <- f$conns; parties <- names(conns); sid <- dsVertClient:::.dsvert_uuid4()
agg <- dsVertClient:::.dsvert_aggregate_strict
pks <- dsVertClient:::.dsvert_setup_peer_transport(conns,parties,parties,sid)
res <- lapply(parties,function(s) agg(conns[s],call(name='k2ShareInputDS',data_name='D',x_vars=if(s=='A')'x1' else 'x2',y_var=if(s=='A')'y' else NULL,peer_pk=pks[[setdiff(parties,s)]],ring=127L,session_id=sid))[[1L]])
names(res) <- parties
for(s in parties) {
 peer <- setdiff(parties,s)
 dsVertClient:::.dsvert_store_transfer_or_legacy(res[[s]]$encrypted_x_share,res[[s]]$encrypted_x_transfer,conns[peer],sid,producer_conns=conns)
 if(!is.null(res[[s]]$encrypted_y_share)) dsVertClient:::.dsvert_store_transfer_or_legacy(res[[s]]$encrypted_y_share,res[[s]]$encrypted_y_transfer,conns[peer],sid,producer_conns=conns)
}
for(s in parties) agg(conns[s],call(name='k2ReceiveShareDS',peer_p=1L,peer_name=setdiff(parties,s),session_id=sid))
chunks <- as.integer(strsplit(Sys.getenv('DSVERT_PRODUCT_CHUNKS',
  '480,128,32,480'),',',fixed=TRUE)[[1L]])
stopifnot(length(chunks)>0L,all(is.finite(chunks)),all(chunks>=16L),all(chunks<=8192L))
results <- list()
for (i in seq_along(chunks)) {
 chunk <- chunks[[i]]
 options(dsvert.exact_gc.chunk_bytes=chunk*1024)
 t0 <- proc.time()[[3L]]
 key <- paste0('product_',i)
 dsVertClient:::.dsvert_shared_product('k2_y_share_fp_original',
   'k2_y_share_fp_original',key,n,127L,conns,parties,pks,sid)
 observed <- dsVertClient:::.dsvert_open_sum(key,conns,parties,sid,127L)
 row <- data.frame(chunk_kib=chunk,n=n,elapsed=proc.time()[[3L]]-t0,
   error=abs(observed-sum(y*y)))
 print(row); results[[i]] <- row
 write.csv(do.call(rbind,results),file.path(out,'products.csv'),row.names=FALSE)
 stopifnot(row$error < 1e-10)
}
agg(conns,call(name='mpcCleanupDS',session_id=sid));DSI::datashield.logout(conns)
