test_that("the IPW alias forwards a propensity model and the server weight column", {
  seen <- NULL
  testthat::local_mocked_bindings(
    ds.vertIPW = function(...) {
      seen <<- list(...)
      structure(list(ok = TRUE), class = "ipw_sentinel")
    },
    .dsvert_datasources = function(datasources) datasources,
    .dsvert_set_frontdoor = function(out, ...) out,
    .dsvert_add_policy = function(out, ...) out,
    .package = "dsVertClient")
  result <- ds.vert.ipw(
    outcome ~ treatment, treatment ~ 1, data = "cohort", weights_column = "ipw",
    datasources = list(site_a = structure(list(), class = "mock")))
  expect_s3_class(result, "ipw_sentinel")
  expect_identical(seen$propensity_formula, treatment ~ 1)

  expect_identical(seen$weights_column, "ipw")
})
