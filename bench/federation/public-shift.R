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
res <- lapply(parties,function(s) agg(conns[s],call(name='k2ShareInputDS',data_name='D',x_vars=if(s=='A')'x1' else 'x2',y_var=if(s=='A')'y' else NULL,peer_pk=pks[[setdiff(parties,s)]],ring=127L,session_id=sid))[[1L]])
names(res) <- parties
for(s in parties) {
 peer <- setdiff(parties,s)
 dsVertClient:::.dsvert_store_transfer_or_legacy(res[[s]]$encrypted_x_share,res[[s]]$encrypted_x_transfer,conns[peer],sid,producer_conns=conns)
 if(!is.null(res[[s]]$encrypted_y_share)) dsVertClient:::.dsvert_store_transfer_or_legacy(res[[s]]$encrypted_y_share,res[[s]]$encrypted_y_transfer,conns[peer],sid,producer_conns=conns)
}
for(s in parties) agg(conns[s],call(name='k2ReceiveShareDS',peer_p=1L,peer_name=setdiff(parties,s),session_id=sid))
# Exercise the exact public-shift path on genuine input shares.
t0 <- proc.time()[[3L]]
aggregate <- function(conns, expr) dsVertClient:::.dsvert_aggregate_strict(conns,expr)
for(shift in c(1L,3L)) {
 dsVertClient:::.ring127_public_shift('k2_y_share_fp_original','validated_shift_share',shift,n,
   conns,parties,parties,sid,aggregate)
 observed <- dsVertClient:::.dsvert_open_sum('validated_shift_share',conns,parties,sid,127L)
 stopifnot(abs(observed - sum(y)/2^shift)<1e-10)
}
result <- data.frame(primitive='public_shift',n=n,elapsed=proc.time()[[3L]]-t0,status='ok')
print(result);write.csv(result,file.path(out,'public-shift.csv'),row.names=FALSE)
agg(conns,call(name='mpcCleanupDS',session_id=sid));DSI::datashield.logout(conns)
