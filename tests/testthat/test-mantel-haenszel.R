.mh_cells <- function() {
  matrix(
    c(
      12, 8, 5, 15,
      20, 10, 10, 30,
      8, 12, 4, 16),
    nrow = 3L, byrow = TRUE,
    dimnames = list(
      c("young", "middle", "old"),
      c(
        "exposed_event", "exposed_nonevent",
        "unexposed_event", "unexposed_nonevent")))
}

.mh_array <- function(cells = .mh_cells()) {
  out <- array(
    0, dim = c(2L, 2L, nrow(cells)),
    dimnames = list(
      exposure = c("unexposed", "exposed"),
      outcome = c("no_event", "event"),
      stratum = rownames(cells)))
  out["exposed", "event", ] <- cells[, "exposed_event"]
  out["exposed", "no_event", ] <- cells[, "exposed_nonevent"]
  out["unexposed", "event", ] <- cells[, "unexposed_event"]
  out["unexposed", "no_event", ] <- cells[, "unexposed_nonevent"]
  out
}


test_that("exact Mantel-Haenszel output matches stats for authorised arrays", {
  input <- .mh_array()
  fit <- ds.vertMantelHaenszel(
    input, exposed = "exposed", event = "event", correct = TRUE)
  reference <- stats::mantelhaen.test(
    fit$oriented_tables, correct = TRUE, exact = FALSE,
    conf.level = 0.95)

  expect_s3_class(fit, "ds.vertMantelHaenszel")
  expect_identical(fit$status, "ok")
  expect_identical(fit$common_odds_ratio$estimate_type, "finite")
  expect_equal(
    fit$common_odds_ratio$estimate, unname(reference$estimate),
    tolerance = 1e-15)
  expect_equal(
    fit$mantel_haenszel_test$statistic, unname(reference$statistic),
    tolerance = 1e-15)
  expect_equal(
    fit$mantel_haenszel_test$p_value, unname(reference$p.value),
    tolerance = 1e-15)
  expect_equal(
    as.numeric(fit$mantel_haenszel_test$confidence_interval),
    as.numeric(reference$conf.int), tolerance = 1e-15)
  expect_identical(fit$additional_server_calls, 0L)
  expect_match(fit$inferential_scope, "already-authorized", fixed = TRUE)
  expect_output(print(fit), "classical p-value")

  uncorrected <- ds.vertMantelHaenszel(
    input, exposed = "exposed", event = "event", correct = FALSE)
  reference_uncorrected <- stats::mantelhaen.test(
    uncorrected$oriented_tables, correct = FALSE, exact = FALSE)
  expect_equal(
    uncorrected$mantel_haenszel_test$statistic,
    unname(reference_uncorrected$statistic), tolerance = 1e-15)
})

test_that("matrix cell mapping is explicit, order-invariant, and guarded", {
  canonical <- .mh_cells()
  shuffled <- canonical[, c(3L, 1L, 4L, 2L), drop = FALSE]
  colnames(shuffled) <- c("ue", "ee", "un", "en")
  map <- c(
    exposed_event = "ee", exposed_nonevent = "en",
    unexposed_event = "ue", unexposed_nonevent = "un")

  expected <- ds.vertMantelHaenszel(canonical)
  actual <- ds.vertMantelHaenszel(shuffled, cell_map = map)
  indexed <- ds.vertMantelHaenszel(
    unname(shuffled),
    cell_map = c(
      exposed_event = 2, exposed_nonevent = 4,
      unexposed_event = 1, unexposed_nonevent = 3))
  expect_equal(actual$common_odds_ratio, expected$common_odds_ratio)
  expect_equal(indexed$common_odds_ratio$estimate,
               expected$common_odds_ratio$estimate)
  expect_identical(actual$orientation$strata, rownames(canonical))

  checked <- list(
    observed = canonical,
    disclosure_guard = list(passed = TRUE, threshold = 5L))
  checked_fit <- ds.vertMantelHaenszel(checked)
  expect_identical(
    checked_fit$input_provenance,
    "disclosure_checked_authorized_aggregate")
  expect_identical(checked_fit$disclosure_guard, checked$disclosure_guard)

  checked$disclosure_guard$passed <- FALSE
  expect_error(ds.vertMantelHaenszel(checked), "disclosure guard")
  expect_error(ds.vertMantelHaenszel(unname(canonical)), "cell_map")
  expect_error(
    ds.vertMantelHaenszel(
      shuffled, cell_map = c(
        exposed_event = "ee", exposed_nonevent = "ee",
        unexposed_event = "ue", unexposed_nonevent = "un")),
    "distinct")
})
