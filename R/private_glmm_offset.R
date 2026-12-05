# Compute (h_g - q_g beta)/(s_g + 1/tau) entirely in shares, then multiply
# by the private group design. Only model parameters and dimensions are public.
.ds_glmm_private_offset <- function(fit, step, components, datasources) {
  parties <- c(fit$y_server, setdiff(fit$server_list, fit$y_server)[1L])
  if (length(parties) != 2L || anyNA(parties))
    stop("Shared GLMM offsets require two computation peers", call. = FALSE)
  conns <- datasources[parties]; sid <- fit$session_id
  ng <- length(components$cluster_sizes)
  aggregate <- function(conns, expr) .dsvert_aggregate_strict(conns, expr)
  send <- function(blob, contract, conn_idx) .dsvert_store_transfer_or_legacy(
    blob, contract, conns[conn_idx], sid, producer_conns = conns)
  common <- list(n = ng, datasources = conns, dealer_ci = 2L,
    server_list = parties, server_names = parties, y_server = parties[[1L]],
    nl = parties[[2L]], transport_pks = fit$transport_pks, session_id = sid,
    .dsAgg = aggregate, .sendBlob = send)
  affine <- function(a, b = NULL, sign_b = 0, out) {
    expressions <- stats::setNames(lapply(parties, function(s) call(
      name = "k2Ring127AffineCombineDS", a_key = a, b_key = b, sign_a = 1,
      sign_b = sign_b, output_key = out, n = ng,
      is_party0 = identical(s, parties[[1L]]), session_id = sid)), parties)
    aggregate(conns, expressions)
  }
  affine("glmm_h_group", out = "glmm_effect_numerator")
  for (j in seq_along(step$beta_std)) {
    scalar <- dsVert:::.callMpcTool("k2-float-to-fp", list(
      values = I(as.numeric(step$beta_std[[j]])), ring = "ring127", frac_bits = 50L))$fp_data
    do.call(.ring127_exact_public_scale, c(list(in_key = paste0("glmm_q_", j),
      scalar_fp = .to_b64url(scalar), output_key = "glmm_qbeta_group"), common))
    affine("glmm_effect_numerator", "glmm_qbeta_group", -1, "glmm_effect_numerator")
  }
  denominators <- components$s_by_cluster + 1 / step$tau
  expressions <- stats::setNames(lapply(parties, function(s) call(
    name = "dsvertGLMMOffsetDS", action = "prepare", denominators = denominators,
    is_party0 = identical(s, parties[[1L]]), session_id = sid)), parties)
  aggregate(conns, expressions)
  do.call(.ring127_vecmul, c(list(x_key = "glmm_effect_numerator",
    y_key = "glmm_precision_inverse", output_key = "glmm_effect_share"), common))
  for (g in seq_len(ng)) {
    aggregate(conns, call(name = "dsvertGLMMOffsetDS", action = "expand",
      group = g, session_id = sid))
    .dsvert_shared_product("glmm_effect_rows", paste0("group_design_", g, "_1"),
      "glmm_offset_product", fit$n_obs, 127L, conns, parties,
      fit$transport_pks, sid)
    aggregate(conns, call(name = "dsvertGLMMOffsetDS", action = "accumulate", session_id = sid))
  }
  aggregate(conns, call(name = "dsvertGLMMOffsetDS", action = "finish", session_id = sid))
  invisible(NULL)
}
