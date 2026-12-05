test_that("identifiability solver fails closed with a stable condition", {
  err <- tryCatch(
    dsVertClient:::.dsvert_solve_identifiable(
      matrix(c(1, 1, 1, 1), 2L), c(1, 1),
      context = "Test model",
      reason = "rank_deficient_test_design",
      symmetric = TRUE),
    error = identity)

  expect_s3_class(err, "non_identifiable")
  expect_identical(err$reason, "rank_deficient_test_design")
  expect_match(conditionMessage(err), "No ridge, Firth, or pseudoinverse")
})

test_that("identifiability solver preserves a regular estimable system", {
  out <- dsVertClient:::.dsvert_solve_identifiable(
    diag(c(2, 4)), c(2, 8), context = "Test model", symmetric = TRUE)

  expect_equal(as.numeric(out), c(1, 2))
})

test_that("indefinite information is rejected even when algebraically invertible", {
  err <- tryCatch(
    dsVertClient:::.dsvert_solve_identifiable(
      diag(c(1, -1)), c(0, 0),
      context = "Indefinite model",
      reason = "indefinite_information",
      symmetric = TRUE),
    error = identity)

  expect_s3_class(err, "non_identifiable")
  expect_identical(err$reason, "indefinite_information")
  expect_match(conditionMessage(err), "not positive definite")
})

test_that("binomial separation and singular information have a typed cause", {
  err <- tryCatch(
    dsVertClient:::.dsvert_solve_identifiable(
      diag(c(1, 0)), c(0, 0),
      context = "Protected binomial model",
      reason = "separation_or_singular_information",
      symmetric = TRUE),
    error = identity)

  expect_s3_class(err, "non_identifiable")
  expect_identical(err$reason, "separation_or_singular_information")
})

test_that("empty contingency margins fail instead of using artificial divisors", {
  err <- tryCatch(
    dsVertClient:::.dsvert_chisq_compute(
      matrix(c(4, 0, 6, 0), 2L),
      row_margins = c(10, 0), col_margins = c(4, 6), n = 10),
    error = identity)

  expect_s3_class(err, "non_identifiable")
  expect_identical(err$reason, "degenerate_contingency_margins")
})


test_that("regularization and imputation alternatives require explicit input", {
  expect_identical(formals(ds.vertGEE)$lambda, 0)
  expect_identical(formals(ds.vertMI)$lambda, 0)
  expect_identical(eval(formals(ds.vertMI)$intercept_only)[[1L]], "aggregate")
})
