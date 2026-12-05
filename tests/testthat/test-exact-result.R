test_that("final result parsing checks the agreed family, names and schema", {
  make_result <- function() {
    nm <- c("intercept", "x")
    list(schema = "dsvert-exact-result-v1", family = "gaussian",
      coefficients = stats::setNames(c(1, 2), nm), std_errors = stats::setNames(c(1, 1), nm),
      covariance = matrix(c(1, 0, 0, 1), 2, 2, dimnames = list(nm, nm)),
      fit_statistics = c(nobs = 100, deviance = 42),
      convergence = list(converged = TRUE, iterations = 1L))
  }
  check <- function(x) .dsvert_validate_exact_result(x, "gaussian", c("intercept", "x"))
  value <- make_result()
  expect_identical(check(value), value)
  for (field in c("residuals", "gradient", "trace", "model", "fitted.values", "y", "x")) {
    bad <- value
    bad[[field]] <- 1:100
    expect_error(check(bad), "Invalid final model result")
  }
  bad <- value; bad$coefficients <- rev(bad$coefficients)
  expect_error(check(bad), "Invalid final model result")
  bad <- value; bad$family <- "binomial"
  expect_error(check(bad), "Invalid final model result")
  bad <- value; bad$std_errors[1] <- 2
  expect_error(check(bad), "Invalid final model result")
  bad <- value; bad$convergence$iterations <- 2^32
  expect_error(check(bad), "Invalid final model result")
  bad <- value; bad$fit_statistics <- c(score = 1)
  expect_error(check(bad), "Invalid final model result")
  bad <- value; bad$convergence$trace <- list(1:100)
  expect_error(check(bad), "Invalid final model result")
  bad <- value
  attr(bad, "patient_values") <- 1:100
  attr(bad$coefficients, "patient_values") <- 1:100
  attr(bad$convergence$converged, "patient_values") <- 1:100
  expect_identical(check(bad), value)
})
