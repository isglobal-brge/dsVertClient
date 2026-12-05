.client_padded_attestation <- function(contract_hash = strrep("4", 64L)) {
  list(
    attestation_version = 3L,
    alignment_attested = TRUE,
    alignment_protocol = "dsvert-pinned-padded-psi-v5",
    attestation_id = paste0("attest_", strrep("3", 64L)),
    contract_hash = contract_hash,
    policy_id = paste0("policy_", strrep("1", 64L)),
    alignment_purpose = "patient-record-alignment-v1",
    dataset_id = "test-logical-cohort",
    dataset_version = "v1",
    id_column = "patient_id",
    source_binding_id = paste0("source_", strrep("6", 64L)),
    pinset_id = paste0("pinset_", strrep("2", 64L)),
    capacity_bucket = 64L,
    relay_frame_bytes = 65536L,
    inline_max_bytes = 65536L,
    peer_count = 2L,
    reference_peer = "site_a",
    compute_peers = c("site_a", "site_b"))
}
