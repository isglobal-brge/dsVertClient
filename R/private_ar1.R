# Apply an order known only to the outcome owner to a shared vector. Every
# receiver operand is an integer selector; products therefore retain the
# source fixed-point scale without a truncation step.
.dsvert_private_ar1_transform <- function(source_key, output_key, transform, n,
    datasources, parties, owner, transport_pks, session_id, ring) {
  if (length(parties) != 2L || !owner %in% parties)
    stop("A private AR1 transform requires two computation peers", call. = FALSE)
  peer <- setdiff(parties, owner)
  sender <- match(peer, names(datasources)); receiver <- match(owner, names(datasources))
  aggregate <- function(conns, expr) .dsvert_aggregate_strict(conns, expr)
  send <- function(blob, contract, conn_idx) .dsvert_store_transfer_or_legacy(
    blob, contract, datasources[conn_idx], session_id, producer_conns = datasources)
  block <- max(1L, min(16L, floor(65536/n)))
  for (start in seq.int(1L,n,by=block)) {
    count <- min(block,n-start+1L)
    operation <- make.names(paste0("ar1_",.dsvert_uuid4()))
    aggregate(datasources[parties],call(name="dsvertGEEAR1TransformShareDS",
      source_key=source_key,output_key=output_key,transform=transform,
      start=as.integer(start),count=as.integer(count),ring=ring,
      operation_id=operation,session_id=session_id))
    .iknp_beaver_direction(datasources, sender, receiver,
      x_key=".__ar1_inputs",y_key=".__ar1_choices",
      output_sender_key=".__ar1_cross",output_receiver_key=".__ar1_cross",
      iknp_key=operation,
      n=as.integer(n*count),ring=ring,session_id=session_id,
      sender_name=peer,receiver_name=owner,sender_pk=transport_pks[[peer]],
      receiver_pk=transport_pks[[owner]],.dsAgg=aggregate,.sendBlob=send)
    aggregate(datasources[parties],call(name="dsvertGEEAR1TransformCommitDS",session_id=session_id))
  }
  invisible(output_key)
}
