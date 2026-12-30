test_that("cost preflight is quiet unless requested, including cached fits", {
  plan <- list(family="gaussian", n=60, parameters=2, mode="test")
  withr::local_options(list(dsvert.cost.show=FALSE, dsvert.cost.only=FALSE))
  expect_output(estimate <- dsVertClient:::.vert_mpc_preflight(plan, 2L, 36L), NA)
  expect_identical(estimate$status, "undecided")
  options(dsvert.cost.show=TRUE)
  expect_output(shown <- dsVertClient:::.vert_mpc_preflight(plan, 2L, 36L, cached=TRUE),
    "^No cost estimate is available yet for this model\\.$")
  expect_true(shown$assumptions$cached_initial_moments)
  options(dsvert.cost.show=FALSE, dsvert.cost.only=TRUE)
  expect_output(stopped <- tryCatch(dsVertClient:::.vert_mpc_preflight(plan, 2L, 36L),
    dsvert_cost_only=identity), "^No cost estimate is available yet for this model\\.$")
  expect_s3_class(stopped, "dsvert_cost_only")
  expect_identical(stopped$estimate, estimate)
})

test_that("complete estimates show time and traffic in plain units", {
  ledger <- list(family="test", owners=2L, n=60, p=2, backend="test", version="1",
    field_bits=128L, fraction=40L, complete=TRUE, certified=TRUE, memory_bytes=100,
    flat=list(list(primitive="test", width=1L, batch=1L, count=2L)))
  prices <- list(records=list(list(scope="strict-DSLite", mode="flattened", primitive="test",
    backend="test", version="1", owners=2L, field_bits=128L, fraction=40L,
    width=1L, batch=1L, status="completed", seconds=60, bytes=1e9)))
  expect_output(dsVertClient:::.vert_mpc_cost(ledger, prices), NA)
  expect_output(dsVertClient:::.vert_mpc_cost(ledger, prices, print=TRUE),
    "^Estimated time: 2\\.0 minutes; estimated data transfer: 2\\.00 GB\\.$")
})
