args <- commandArgs(TRUE)
out <- normalizePath(args[[1L]],mustWork=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(DSI); library(DSLite); library(dsVertClient)
source('bench/federation/fixture.R')
n <- 12L; y <- seq_len(n)/13; g <- rep(1:3,each=4); visit <- rep(c(3,1,4,2),3)
parts <- list(A=data.frame(id=seq_len(n),y,x1=y*.2,g,visit),
              B=data.frame(id=seq_len(n),x2=rev(y)*.3))
f <- provision_federation(parts,file.path(out,'custodians'),Sys.getenv('DSVERT_MPC_BINARY'),worker=TRUE)
conns <- f$conns; parties <- names(conns); sid <- dsVertClient:::.dsvert_uuid4()
agg <- dsVertClient:::.dsvert_aggregate_strict
pks <- dsVertClient:::.dsvert_setup_peer_transport(conns,parties,parties,sid)
res <- lapply(parties,function(s) agg(conns[s],call(name='k2ShareInputDS',data_name='D',x_vars=if(s=='A')'x1' else 'x2',y_var=if(s=='A')'y' else NULL,peer_pk=pks[[setdiff(parties,s)]],ring=63L,session_id=sid))[[1L]])
names(res) <- parties
for(s in parties) {
 peer <- setdiff(parties,s)
 dsVertClient:::.dsvert_store_transfer_or_legacy(res[[s]]$encrypted_x_share,res[[s]]$encrypted_x_transfer,conns[peer],sid,producer_conns=conns)
 if(!is.null(res[[s]]$encrypted_y_share)) dsVertClient:::.dsvert_store_transfer_or_legacy(res[[s]]$encrypted_y_share,res[[s]]$encrypted_y_transfer,conns[peer],sid,producer_conns=conns)
}
for(s in parties) agg(conns[s],call(name='k2ReceiveShareDS',peer_p=1L,peer_name=setdiff(parties,s),session_id=sid))
meta <- agg(conns['A'],call(name='dsvertGEEAR1OrderBroadcastDS',data_name='D',cluster_col='g',order_col='visit',peer_pk=pks[['B']],session_id=sid))[[1L]]
agg(conns['B'],call(name='dsvertGEEAR1OrderReceiveDS',n=meta$n,n_clusters=meta$n_clusters,n_pairs=meta$n_pairs,max_lag=meta$max_lag,session_id=sid))
stopifnot(setequal(names(meta),c('n','n_clusters','n_pairs','max_lag')))
previous <- following <- integer(n)
for(group in unique(g)) {
 ix <- which(g==group); ix <- ix[order(visit[ix])]
 following[ix[-length(ix)]] <- ix[-1L]; previous[ix[-1L]] <- ix[-length(ix)]
}
rows <- list()
for(kind in c('lead','lag','nonlast','nonfirst','interior')) {
 t0 <- proc.time()[[3L]]
 dsVertClient:::.dsvert_private_ar1_transform('k2_y_share_fp_original','validated_ar1_share',kind,n,conns,parties,'A',pks,sid,63L)
 observed <- dsVertClient:::.dsvert_open_sum('validated_ar1_share',conns,parties,sid,63L)
 index <- switch(kind,lead=following,lag=previous,nonlast=seq_len(n)*(following>0),nonfirst=seq_len(n)*(previous>0),interior=seq_len(n)*(following>0 & previous>0))
 expected <- sum(y[index[index>0]])
 rows[[kind]] <- data.frame(transform=kind,elapsed=proc.time()[[3L]]-t0,error=abs(observed-expected))
}
result <- do.call(rbind,rows); print(result)
write.csv(result,file.path(out,'ar1-transform.csv'),row.names=FALSE)
agg(conns,call(name='mpcCleanupDS',session_id=sid))
DSI::datashield.logout(conns)
stopifnot(all(result$error<2e-5))
