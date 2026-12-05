test_that("client preflight uses dsBase defaults without diagnostic bypasses", {
  withr::local_options(list(nfilter.glm = NULL, nfilter.tab = NULL,
    nfilter.subset = NULL, default.nfilter.glm = NULL, default.nfilter.tab = NULL,
    default.nfilter.subset = NULL, dsvert.allow_high_dim_aggregates = TRUE,
    dsvert.allow_small_cell_tables = TRUE, dsvert.min_cell_count = 0,
    dsvert.max_p_over_n = 1))
  expect_invisible(.dsvert_guard_matrix_release(100, 33))
  expect_error(.dsvert_guard_matrix_release(100, 34), "Model has too many parameters")
  expect_error(.dsvert_guard_matrix_release(2, 1), "nfilter.subset")
  expect_error(.dsvert_guard_table_release(matrix(c(1, 50, 50, 50), 2)), "filter threshold")
  expect_no_error(.dsvert_guard_table_release(matrix(c(3, 50, 50, 50), 2)))
  withr::local_options(list(default.nfilter.tab = 4))
  expect_error(.dsvert_guard_table_release(matrix(c(3, 50, 50, 50), 2)), "filter threshold")
  withr::local_options(list(nfilter.tab = 3))
  expect_no_error(.dsvert_guard_table_release(matrix(c(3, 50, 50, 50), 2)))
})

test_that("numeric profile strings are accepted but malformed settings fail", {
  withr::local_options(list(nfilter.glm = "0.33", nfilter.tab = "3", nfilter.subset = "3"))
  expect_invisible(.dsvert_guard_matrix_release(100, 33))
  withr::local_options(list(nfilter.glm = "invalid"))
  expect_error(.dsvert_guard_matrix_release(100, 33), "Invalid disclosure setting")
})
