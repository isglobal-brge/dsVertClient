.dsvert_public_scalar_shift <- function(scalar_fp) {
  value <- chartr("-_", "+/", scalar_fp)
  value <- paste0(value, strrep("=", (4L - nchar(value) %% 4L) %% 4L))
  bytes <- as.integer(jsonlite::base64_dec(value))
  active <- which(bytes != 0L)
  if (length(bytes) != 16L || length(active) != 1L) return(NULL)
  bit <- log2(bytes[[active]])
  if (bit != floor(bit)) return(NULL)
  shift <- 50L - ((active - 1L) * 8L + bit)
  if (shift < 1L || shift > 50L) return(NULL)
  as.integer(shift)
}

.ring127_public_shift <- function(in_key, output_key, shift, n,
    datasources, server_list, server_names, session_id, .dsAgg,
    transport_ready = FALSE) {
  .ring127_transport_once(transport_ready, datasources, server_list,
    server_names, session_id, .dsAgg)
  conns <- datasources[match(server_list, server_names)]; names(conns) <- server_list
  aggregate <- .ring127_aggregate_adapter(.dsAgg)
  for (offset in seq.int(0L, n - 1L, by = 1024L)) {
    count <- min(1024L, n - offset)
    context <- .dsvert_exact_gc_new_context()
    purpose <- paste0("ring127.public-shift.v1.", digest::digest(paste(in_key,
      output_key, shift, offset, count, n, sep = "|"), algo = "sha256", serialize = FALSE))
    initialized <- .dsvert_aggregate_strict(conns, call(
      name = "exactGCPublicShiftStartDS", source_key = in_key, output_key = output_key,
      shift = shift, offset = offset, count = count, total_n = n,
      operation_id = context$operation_id, session_id = session_id), .aggregate = aggregate)
    .dsvert_exact_gc_run(conns, session_id = session_id,
      operation_id = context$operation_id, source_key = context$source_key,
      output_key = context$output_key, operation = "truncate-floor", ring = 127L,
      frac_bits = shift, vector_len = count, purpose = purpose,
      transport_ready = TRUE, initialized = initialized, .aggregate = aggregate)
    .dsvert_aggregate_strict(conns, call(name = "exactGCPublicShiftCommitDS",
      operation_id = context$operation_id, session_id = session_id), .aggregate = aggregate)
  }
  invisible(output_key)
}
