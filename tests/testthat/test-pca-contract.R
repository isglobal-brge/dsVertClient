

make_cor_result <- function(R) {
  structure(list(correlation = R, n_obs = 100L,
    var_names = paste0("x", seq_len(nrow(R)))), class = "ds.cor")
}
.pca_fixture_postprocess <- function(result, n_components = NULL)
  ds.vertPCA(cor_result = result, n_components = n_components, verbose = FALSE)

test_that("PCA clamps only quantization-scale negative eigenvalues", {
  R <- matrix(c(1, 1 + 1e-14, 1 + 1e-14, 1), 2L)
  fit <- .pca_fixture_postprocess(make_cor_result(R))

  expect_equal(min(fit$eigenvalues), 0)
  expect_identical(fit$psd_diagnostic$tiny_negative_eigenvalues_clamped, 1L)
  expect_lt(abs(fit$psd_diagnostic$minimum_eigenvalue),
            fit$psd_diagnostic$tolerance)
})


test_that("PCA component count is explicit and bounded", {
  cor <- make_cor_result(diag(3))
  expect_error(.pca_fixture_postprocess(cor, n_components = 0),
               "n_components")
  expect_error(.pca_fixture_postprocess(cor, n_components = 4),
               "n_components")
  expect_equal(ncol(.pca_fixture_postprocess(cor, n_components = 2)$loadings),
               2L)
  tied <- .pca_fixture_postprocess(cor, n_components = 2)
  expect_false(tied$loading_identifiability$individual_directions_identifiable)
  expect_true(
    tied$loading_identifiability$tied_or_unresolved_eigenspaces_identifiable)
})
