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
group <- agg(conns['A'],call(name='dsvertGroupDesignShareDS',data_name='D',cluster_col='g',peer_pk=pks[['B']],session_id=sid,ring=127L))[[1L]]
dsVertClient:::.dsvert_store_blob(group$peer_blob,'group_design_blob',conns['B'],sid)
agg(conns['B'],call(name='dsvertGroupDesignReceiveDS',session_id=sid))
for(s in parties) agg(conns[s],call(name='dsvertGEEInterceptShareDS',output_key='working_one',n=n,is_party0=s=='A',session_id=sid,frac_bits=50L,ring=127L))
t0 <- proc.time()[[3L]]
h <- dsVertClient:::.dsvert_secure_group_sums('k2_y_share_fp_original',conns,parties,pks,sid,127L,retain_key='glmm_h_group')
q <- dsVertClient:::.dsvert_secure_group_sums('working_one',conns,parties,pks,sid,127L,retain_key='glmm_q_1')
fit <- list(y_server='A',server_list=parties,transport_pks=pks,session_id=sid,n_obs=n)
step <- list(beta_std=c('(Intercept)'=.2),tau=.7)
comp <- list(cluster_sizes=group$sizes,s_by_cluster=q$values)
dsVertClient:::.ds_glmm_private_offset(fit,step,comp,conns)
# The fixture administrator checks the private state; no registered analyst
# method opens this vector or either party's share.
sessions <- f$server$getSessionIds()
shares <- lapply(sessions,function(s) {
 env <- f$server$getSession(s)
 get(".dsvert_sessions", envir=env, inherits=FALSE)[[sid]]$k2_offset_fp
})
expected <- (as.numeric(rowsum(y,g))-.2*group$sizes)/(group$sizes+1/.7)
# DSLite temporarily switches the DataSHIELD session environment per call;
# its internal namespaces are inspected only by this administrator oracle.
observed <- dsVert:::.callMpcTool('k2-ring63-aggregate',list(share_a=shares[[1L]],share_b=shares[[2L]],frac_bits=50L,ring='ring127'))$values
result <- data.frame(primitive='shared_glmm_offset',n=n,elapsed=proc.time()[[3L]]-t0,error=max(abs(as.numeric(observed)-expected[g])))
print(result);write.csv(result,file.path(out,'glmm-offset.csv'),row.names=FALSE)
agg(conns,call(name='mpcCleanupDS',session_id=sid));DSI::datashield.logout(conns)
stopifnot(result$error<1e-7)
