# Expected information for canonical GLMs. All row vectors remain in the
# existing two-party share store; only columns of X'WX are reconstructed.
.dsvert_glm_information <- function(family, beta, intercept, p_coord,
    n_obs, p_total, weights_active, datasources, server_list, server_names,
    y_server, nl, transport_pks, session_id, .dsAgg, .sendBlob) {
  stopifnot(family %in% c("gaussian", "binomial", "poisson"))
  dealer_ci <- which(server_names == nl)
  context <- list(n_obs = n_obs, datasources = datasources,
    server_list = server_list, server_names = server_names,
    y_server = y_server, session_id = session_id, .dsAgg = .dsAgg)
  affine <- function(...) do.call(.nb_fullreg_nd_affine_key, c(list(...), context))
  multiply <- function(x, y, output) .ring127_vecmul(
    x_key = x, y_key = y, output_key = output, n = n_obs,
    datasources = datasources, dealer_ci = dealer_ci,
    server_list = server_list, server_names = server_names,
    y_server = y_server, nl = nl, transport_pks = transport_pks,
    session_id = session_id, .dsAgg = .dsAgg, .sendBlob = .sendBlob)
  beta_coord <- if (p_coord) beta[seq_len(p_coord)] else numeric()
  beta_peer <- if (p_total > p_coord) beta[seq.int(p_coord + 1L, p_total)] else numeric()
  expressions <- lapply(server_list, function(server) call(name = "k2ComputeEtaShareDS",
    beta_coord = beta_coord, beta_nl = beta_peer,
    intercept = if (identical(server, y_server)) intercept else 0,
    is_coordinator = identical(server, y_server), session_id = session_id))
  names(expressions) <- server_list
  .dsAgg(datasources[server_list], expressions)
  if (family == "gaussian") {
    .dsAgg(datasources[server_list], call(name = "k2IdentityLinkDS", session_id = session_id))
    affine(output_key = "k2_information_weight", public_const = 1)
  } else {
    .glm_share_link(family = family, n = n_obs, datasources = datasources,
      dealer_ci = dealer_ci, server_list = server_list, server_names = server_names,
      y_server = y_server, nl = nl, transport_pks = transport_pks,
      session_id = session_id, .dsAgg = .dsAgg, .sendBlob = .sendBlob)
    if (family == "binomial") {
      affine(a_key = "secure_mu_share", sign_a = -1L, public_const = 1,
        output_key = "k2_information_complement")
      multiply("secure_mu_share", "k2_information_complement", "k2_information_weight")
    } else affine(a_key = "secure_mu_share", sign_a = 1L,
      output_key = "k2_information_weight")
  }
  weight_key <- "k2_information_weight"
  if (isTRUE(weights_active)) {
    multiply(weight_key, "k2_weights_share_fp", "k2_information_prior_weight")
    weight_key <- "k2_information_prior_weight"
  }
  affine(a_key = "k2_y_share_fp", sign_a = 1L, output_key = "k2_information_saved_y")
  affine(a_key = "secure_mu_share", sign_a = 1L, output_key = "k2_information_saved_mu")
  restore <- function() {
    affine(a_key = "k2_information_saved_y", sign_a = 1L, output_key = "k2_y_share_fp")
    affine(a_key = "k2_information_saved_mu", sign_a = 1L, output_key = "secure_mu_share")
  }
  restored <- FALSE
  on.exit(if (!restored) try(restore(), silent = TRUE), add = TRUE)
  affine(output_key = "k2_y_share_fp")
  information <- matrix(0, p_total + 1L, p_total + 1L)
  for (j in 0:p_total) {
    residual_key <- weight_key
    if (j > 0L) {
      .dsAgg(datasources[server_list], call(name = "k2BeaverExtractColumnDS",
        source_key = "k2_x_full_fp", n = as.numeric(n_obs), K = as.numeric(p_total),
        col_index = as.numeric(j), output_key = "k2_information_column",
        session_id = session_id, frac_bits = 50, ring = "ring127"))
      residual_key <- paste0("k2_information_weighted_column_", j)
      multiply(weight_key, "k2_information_column", residual_key)
    }
    information[, j + 1L] <- .nb_fullreg_nd_gradient_from_residual(
      residual_key = residual_key, n_obs = n_obs, p_total = p_total,
      datasources = datasources, dealer_ci = dealer_ci, server_list = server_list,
      server_names = server_names, y_server = y_server, nl = nl,
      transport_pks = transport_pks, session_id = session_id,
      .dsAgg = .dsAgg, .sendBlob = .sendBlob)
  }
  restore()
  restored <- TRUE
  information <- (information + t(information)) / 2
  if (any(!is.finite(information))) stop("Non-finite model information", call. = FALSE)
  information
}
