#' @title Cross-server chi-square (one-hot + Beaver cross-products)
#' @description Pearson chi-square and Fisher-exact tests on a two-way
#'   contingency table where the row variable is held on one server and
#'   the column variable is held on another. Uses the existing Ring63
#'   Beaver cross-product infrastructure: one-hot indicator matrices are
#'   constructed server-side via \code{\link[dsVert]{dsvertOneHotDS}},
#'   then the \eqn{K \times L} cell counts \eqn{n_{kl} = \sum_i X_{ik}
#'   Y_{il}} are obtained by Beaver dot products on the shared
#'   indicator vectors. When cell suppression is active, the DCF parties
#'   first run a pre-release threshold check over the shared cell-count
#'   vector; the exact \eqn{K \times L} aggregate table is returned to the
#'   client only if every positive cell passes the configured privacy
#'   threshold. The client never sees any \eqn{n}-length indicator vector.
#'
#' @param data Aligned data-frame name.
#' @param var1 Row variable (categorical or numeric treated as factor).
#' @param var2 Column variable.
#' @param correct Apply Yates continuity correction (2x2 only).
#' @param fisher Also return a Fisher-exact p-value (via R's
#'   \code{fisher.test} applied to the reconstructed aggregate table).
#' @param datasources DataSHIELD connection object.
#' @param verbose Print progress.
#' @return An object of class \code{ds.vertChisq} (same print method as
#'   the same-server helper) with components \code{observed},
#'   \code{expected}, \code{chisq}, \code{df}, \code{p_value},
#'   \code{fisher_p} (if requested), \code{n}, \code{row_levels},
#'   \code{col_levels}.
#' @export
ds.vertChisqCross <- function(data, var1, var2, correct = TRUE,
                               fisher = FALSE, datasources = NULL,
                               verbose = TRUE) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  server_names <- names(datasources)

  # Locate each variable's server.
  var1_srv <- NULL; var2_srv <- NULL
  for (srv in server_names) {
    ci <- which(server_names == srv)
    cols <- tryCatch(
      .dsvert_aggregate_strict(datasources[ci],
        call(name = "dsvertColNamesDS", data_name = data))[[1]]$columns,
      error = function(e) character(0))
    if (var1 %in% cols) var1_srv <- srv
    if (var2 %in% cols) var2_srv <- srv
  }
  if (is.null(var1_srv)) stop("var1='", var1, "' not found", call. = FALSE)
  if (is.null(var2_srv)) stop("var2='", var2, "' not found", call. = FALSE)
  if (var1_srv == var2_srv) {
    if (verbose) message("Both variables on '", var1_srv,
                          "': delegating to ds.vertChisq (same-server path)")
    return(ds.vertChisq(data, var1, var2, correct = correct,
                         datasources = datasources))
  }

  session_id <- .mpc_session_id()
  on.exit({
    for (.srv in unique(c(var1_srv, var2_srv))) {
      .ci <- which(server_names == .srv)
      tryCatch(.dsvert_aggregate_strict(datasources[.ci],
        call(name = "mpcCleanupDS", session_id = session_id)),
        error = function(e) NULL)
    }
  }, add = TRUE)

  if (verbose) message(sprintf(
    "[ds.vertChisqCross] %s@%s x %s@%s, session=%s",
    var1, var1_srv, var2, var2_srv, substr(session_id, 1L, 8L)))

  # Exchange transport keys and establish the identity-verified peer set on both
  # servers, so a share can only ever be sealed to a verified peer transport key
  # (not to an analyst-supplied key).
  pks <- list()
  identity_info <- list()
  chisq_srvs <- c(var1_srv, var2_srv)
  for (srv in chisq_srvs) {
    ci <- which(server_names == srv)
    r <- .dsvert_aggregate_strict(datasources[ci],
      call(name = "glmRing63TransportInitDS", session_id = session_id))
    if (is.list(r) && length(r) == 1L) r <- r[[1]]
    pks[[srv]] <- r$transport_pk
    if (!is.null(r$identity_pk)) {
      identity_info[[srv]] <- list(identity_pk = r$identity_pk,
                                   signature = r$signature)
    }
  }
  pk_sorted <- pks[sort(names(pks))]
  id_sorted <- if (length(identity_info) > 0) identity_info[sort(names(identity_info))] else NULL
  .to_b64url <- function(x) gsub("\\+", "-", gsub("/", "_", gsub("=+$", "", x, perl = TRUE), fixed = TRUE), fixed = TRUE)
  .json_to_b64url <- function(x) .to_b64url(gsub("\n", "", jsonlite::base64_enc(charToRaw(jsonlite::toJSON(x, auto_unbox = TRUE))), fixed = TRUE))
  pk_b64 <- .json_to_b64url(pk_sorted)
  id_b64 <- if (!is.null(id_sorted)) .json_to_b64url(id_sorted) else ""
  for (srv in chisq_srvs) {
    ci <- which(server_names == srv)
    .dsvert_aggregate_strict(datasources[ci],
      call(name = "mpcStoreTransportKeysDS",
           transport_keys_b64 = pk_b64, identity_info_b64 = id_b64,
           session_id = session_id))
  }

  # Build one-hot indicators on each server (session-stored).
  oh1 <- .dsvert_aggregate_strict(
    datasources[which(server_names == var1_srv)],
    call(name = "dsvertOneHotDS", data_name = data, var = var1,
         session_id = session_id))
  if (is.list(oh1) && length(oh1) == 1L) oh1 <- oh1[[1]]
  oh2 <- .dsvert_aggregate_strict(
    datasources[which(server_names == var2_srv)],
    call(name = "dsvertOneHotDS", data_name = data, var = var2,
         session_id = session_id))
  if (is.list(oh2) && length(oh2) == 1L) oh2 <- oh2[[1]]

  if (length(oh1$levels) < 2L || length(oh2$levels) < 2L) {
    stop("Each variable must have at least 2 non-missing levels",
         call. = FALSE)
  }

  # The server-side Beaver cross-product for a K x L table is:
  #   n_kl = sum_i X_ik * Y_il
  # which is a bilinear form on the shared indicator vectors. The
  # primitive `k2CrossOneHotCountsDS(session_id, var1, var2, peer_pk)`
  # packages the Beaver triple + double-round exchange needed to
  # produce the K*L counts as a single aggregate.
  #
  # Beaver joint cells via K*L element-wise products over shared
  # indicator vectors. For each (k, l):
  #   1. var1_srv extracts column k of its one-hot matrix into a
  #      per-patient FP share (and shares n-length zeros to the peer).
  #   2. var2_srv does the symmetric thing with column l.
  #   3. After the usual input-sharing preamble, both parties hold
  #      shares of X_k and Y_l; we run the already-shipped 4-step
  #      Beaver vecmul (GenTriples / Consume / R1 / R2) to obtain
  #      shares of (X_k .* Y_l); the client sums the two shares of
  #      sum_i (X_k Y_l)_i to get n_{kl}. No per-patient indicator
  #      ever leaves the owning server.
  counts <- tryCatch({
    .dsvert_chisq_bilinear_counts(
      datasources, server_names,
      var1_srv, var2_srv, var1, var2,
      oh1, oh2, pks, session_id, verbose)
  }, error = function(e) {
    msg <- conditionMessage(e)
    if (grepl("pre-release disclosure guard|release blocked", msg)) {
      stop(msg, call. = FALSE)
    }
    stop("Beaver bilinear cross-count path failed: ",
         msg,
         ". Refusing to substitute margin-based expected cells because ",
         "they are not the observed contingency table.",
         call. = FALSE)
  })

  n <- sum(counts)
  if (n == 0) stop("No observations; cannot compute chi-square", call. = FALSE)

  pre_release_guard <- attr(counts, "pre_release_guard", exact = TRUE)

  # Standard Pearson chi-square on the reconstructed K x L table.
  row_m <- as.integer(rowSums(counts))
  col_m <- as.integer(colSums(counts))
  disclosure_guard <- .dsvert_guard_table_release(
    counts,
    row_margins = row_m,
    col_margins = col_m,
    n = n,
    what = "cross-server contingency table")
  disclosure_guard$pre_release_guard <- pre_release_guard
  res_list <- .dsvert_chisq_compute(counts,
    row_margins = row_m, col_margins = col_m, n = n,
    correct = correct)
  names(res_list)[names(res_list) == "statistic"] <- "chisq"
  fisher_p <- NA_real_
  if (isTRUE(fisher)) {
    fisher_p <- tryCatch(
      stats::fisher.test(counts, simulate.p.value = TRUE,
                          B = 5000L)$p.value,
      error = function(e) NA_real_)
  }

  out <- list(
    observed      = counts,
    expected      = res_list$expected,
    chisq         = res_list$chisq %||% res_list$statistic,
    df            = res_list$df,
    p_value       = res_list$p_value,
    fisher_p      = fisher_p,
    n             = n,
    row_levels    = oh1$levels,
    col_levels    = oh2$levels,
    var1          = var1,
    var2          = var2,
    var1_server   = var1_srv,
    var2_server   = var2_srv,
    correct       = correct,
    disclosure_guard = disclosure_guard,
    method        = "Cross-server chi-square (Ring63 Beaver cross-products)")
  class(out) <- c("ds.vertChisq", "list")
  out
}

#' @keywords internal
.dsvert_chisq_bilinear_counts <- function(datasources, server_names,
                                           var1_srv, var2_srv,
                                           var1, var2, oh1, oh2, pks,
                                           session_id, verbose = FALSE) {
  # Helpers.
  v1_ci <- which(server_names == var1_srv)
  v2_ci <- which(server_names == var2_srv)
  K <- length(oh1$levels); L <- length(oh2$levels); n <- oh1$n
  if (oh1$n != oh2$n) {
    stop("one-hot vectors have mismatched length (", oh1$n, " vs ",
         oh2$n, "); rerun PSI alignment", call. = FALSE)
  }
  sendBlob <- function(blob, key, conn_idx) {
    .dsvert_aggregate_strict(datasources[conn_idx],
      call(name = "mpcStoreBlobDS", key = key, chunk = blob,
           session_id = session_id))
  }

  # Step A: mutually share the full one-hot matrices between the two
  # servers. Each party splits its plaintext matrix into (own_share,
  # peer_share), keeps own_share overwriting the session slot, and
  # sends peer_share sealed to the other server.
  var1_src <- paste0("k2_onehot_", var1, "_fp")
  var2_src <- paste0("k2_onehot_", var2, "_fp")
  var1_peer <- paste0("k2_onehot_peer_", var1, "_fp")
  var2_peer <- paste0("k2_onehot_peer_", var2, "_fp")

  share1 <- .dsvert_aggregate_strict(datasources[v1_ci],
    call(name = "k2BeaverShareVectorDS",
         source_key = var1_src,
         peer_pk = pks[[var2_srv]],
         session_id = session_id))
  if (is.list(share1) && length(share1) == 1L) share1 <- share1[[1L]]
  sendBlob(share1$peer_blob, paste0("bshr_", var1), v2_ci)
  .dsvert_aggregate_strict(datasources[v2_ci],
    call(name = "k2BeaverReceiveVectorDS",
         blob_key = paste0("bshr_", var1),
         output_key = var1_peer,
         session_id = session_id))

  share2 <- .dsvert_aggregate_strict(datasources[v2_ci],
    call(name = "k2BeaverShareVectorDS",
         source_key = var2_src,
         peer_pk = pks[[var1_srv]],
         session_id = session_id))
  if (is.list(share2) && length(share2) == 1L) share2 <- share2[[1L]]
  sendBlob(share2$peer_blob, paste0("bshr_", var2), v1_ci)
  .dsvert_aggregate_strict(datasources[v1_ci],
    call(name = "k2BeaverReceiveVectorDS",
         blob_key = paste0("bshr_", var2),
         output_key = var2_peer,
         session_id = session_id))

  # After this step:
  #   var1_srv session holds SHARE of both var1 (in var1_src) and
  #     SHARE of var2 (in var2_peer).
  #   var2_srv session holds SHARE of var1 (in var1_peer) and SHARE of
  #     var2 (in var2_src).
  #
  # For the Beaver vecmul we need (X, Y) each as shares on BOTH
  # parties. Convention: party 0 = var1_srv.
  #   on var1_srv:  X_share = column k of var1_src; Y_share = col l of var2_peer
  #   on var2_srv:  X_share = column k of var1_peer; Y_share = col l of var2_src
  # (Both pairs sum to the true X_k, Y_l.)

  dealer_ci <- v2_ci
  count_key <- "k2_chisq_cross_count_shares"

  dsAgg <- function(ds, expr) .dsvert_aggregate_strict(ds, expr)

  conns <- datasources[c(v1_ci, v2_ci)]
  parties <- c(var1_srv, var2_srv)
  .dsvert_setup_exact_gc_transport(conns, parties, 1:2, session_id)
  for (kk in seq_len(K)) for (ll in seq_len(L)) {
    manifests <- .dsvert_aggregate_strict(conns, call(name = "exactGCChisqProductPrepareDS",
      row_variable = var1, column_variable = var2, row_server = var1_srv,
      column_server = var2_srv, row_index = kk, column_index = ll,
      n = as.integer(n), row_levels = oh1$levels, column_levels = oh2$levels,
      session_id = session_id), operation = "contingency product admission")
    .dsvert_exact_gc_vecmul_run(conns, server_names = parties, servers = 1:2,
      session_id = session_id, total_n = n, input_manifests = manifests,
      transport_ready = TRUE)
    .dsvert_aggregate_strict(conns, call(name = "k2ChisqCrossAccumulateCountDS",
      cell_index = as.integer((kk - 1L) * L + ll), total_cells = as.integer(K * L),
      session_id = session_id), operation = "contingency accumulation")
  }
  manifests <- .dsvert_aggregate_strict(conns,
    call(name = "exactGCChisqGuardPrepareDS", session_id = session_id),
    operation = "contingency count guard admission")
  context <- .dsvert_exact_gc_new_context()
  requests <- setNames(lapply(parties, function(site) call(name = "exactGCChisqGuardStartDS",
    manifest_handle = manifests[[site]]$manifest_handle,
    operation_id = context$operation_id, session_id = session_id)), parties)
  started <- .dsvert_fanout_by_site(conns, requests, operation = "contingency count guard start")
  .dsvert_exact_gc_run(conns, server_names = parties, servers = 1:2,
    session_id = session_id, operation_id = context$operation_id,
    source_key = context$source_key, output_key = context$output_key,
    operation = "count-guard", ring = 63L, frac_bits = 0L,
    vector_len = K * L, purpose = "chisq.cross.positive-cell-guard.v1",
    transport_ready = TRUE, initialized = started)
  for (site in parties) requests[[site]][[1L]] <- as.name("exactGCChisqGuardFinalizeDS")
  sealed <- .dsvert_fanout_by_site(conns, requests, operation = "contingency count guard seal")
  for (site in parties) {
    requests[[site]][[1L]] <- as.name("exactGCChisqGuardAuthorizeDS")
    requests[[site]]$peer_blob <- sealed[[setdiff(parties, site)]]$peer_blob
  }
  authorized <- .dsvert_fanout_by_site(conns, requests,
    operation = "contingency count guard verification")
  if (!all(vapply(authorized, function(x) isTRUE(x$authorized), logical(1L))))
    stop("A positive contingency count is below nfilter.tab", call. = FALSE)
  pre_release_guard <- list(required = TRUE, checked = TRUE, passed = TRUE)
  counts <- .dsvert_chisq_cross_reconstruct_counts(
    datasources = datasources,
    party_conns = c(v1_ci, v2_ci),
    source_key = count_key,
    K = K,
    L = L,
    row_levels = oh1$levels,
    col_levels = oh2$levels,
    session_id = session_id)
  if (isTRUE(verbose)) {
    for (kk in seq_len(K)) {
      for (ll in seq_len(L)) {
        message(sprintf("  n[%s,%s] = %d",
                        oh1$levels[kk], oh2$levels[ll], counts[kk, ll]))
      }
    }
  }
  attr(counts, "pre_release_guard") <- pre_release_guard
  counts
}

#' @keywords internal
.dsvert_chisq_cross_reconstruct_counts <- function(datasources, party_conns,
                                                    source_key, K, L,
                                                    row_levels, col_levels,
                                                    session_id) {
  s1 <- .dsvert_aggregate_strict(datasources[party_conns[[1L]]],
    call(name = "k2GetStoredShareDS",
         source_key = source_key,
         session_id = session_id))
  s2 <- .dsvert_aggregate_strict(datasources[party_conns[[2L]]],
    call(name = "k2GetStoredShareDS",
         source_key = source_key,
         session_id = session_id))
  if (is.list(s1) && length(s1) == 1L) s1 <- s1[[1L]]
  if (is.list(s2) && length(s2) == 1L) s2 <- s2[[1L]]
  agg <- dsVert:::.callMpcTool("k2-ring63-aggregate", list(
    share_a = s1$share_fp,
    share_b = s2$share_fp,
    frac_bits = 20L))
  vals <- pmax(0L, as.integer(round(as.numeric(agg$values))))
  if (length(vals) != K * L) {
    stop("cross-server count vector length mismatch after disclosure precheck",
         call. = FALSE)
  }
  matrix(vals, nrow = K, ncol = L, byrow = TRUE,
         dimnames = list(row_levels, col_levels))
}

#' @keywords internal
.mpc_session_id <- function() {
  hex <- sample(c(0:9, letters[1:6]), 32, replace = TRUE)
  hex[13] <- "4"; hex[17] <- sample(c("8","9","a","b"), 1)
  paste0(paste(hex[1:8], collapse = ""),  "-",
         paste(hex[9:12], collapse = ""), "-",
         paste(hex[13:16], collapse = ""), "-",
         paste(hex[17:20], collapse = ""), "-",
         paste(hex[21:32], collapse = ""))
}
