library(testthat)
source("R/mpc_cost.R")
test_that("gate needs complete certified prices or a measured lower bound", {
  expect_identical(.vert_mpc_gate(3600, 100e9, 2e9, TRUE, TRUE), "provisional-go")
  expect_identical(.vert_mpc_gate(1, 1, 1, TRUE, FALSE), "undecided")
  expect_identical(.vert_mpc_gate(1, 1, 1, FALSE, TRUE), "undecided")
  expect_identical(.vert_mpc_gate(NA, NA, NA, FALSE, FALSE, lower_seconds = 3601), "no-go")
  expect_identical(.vert_mpc_gate(NA, NA, NA, FALSE, FALSE, lower_bytes = 100e9 + 1), "no-go")
  expect_identical(.vert_mpc_gate(1, 1, 2e9+1, TRUE, TRUE), "undecided")
})
test_that("native, inclusive, stale and censored prices cannot masquerade as fit prices", {
  ledger <- .vert_mpc_workloads()[[1]]
  expect_true(is.na(ledger$field_bits))
  ledger$field_bits <- 256L # an explicitly sized synthetic graph
  ledger$flat <- list(list(primitive = "triple", width = 256L, batch = 64L, count = 10L))
  price <- list(primitive = "triple", width = 256L, batch = 64L, backend = "MASCOT",
    version = ledger$version, owners = 2L, field_bits = 256L, fraction = 40L,
    status = "completed", scope = "strict-DSLite", mode = "flattened", seconds = 2, bytes = 100)
  for (change in list(list(scope = "native-kernel-only"), list(mode = "inclusive"),
    list(version = "old"), list(status = "censored-time"), list(owners = 3L))) {
    wrong <- modifyList(price, change)
    result <- .vert_mpc_cost(ledger, list(records = list(wrong)), print = FALSE)
    expect_true(is.na(result$cold_seconds)); expect_identical(result$status, "undecided")
    expect_equal(result$known_component_seconds, 0)
  }
  result <- .vert_mpc_cost(ledger, list(records = list(price)), print = FALSE)
  expect_equal(result$known_component_seconds, 20)
  expect_equal(result$measured_lower_seconds, 0)
  expect_true(is.na(result$cold_seconds))
})
test_that("both owner rosters retain every pending workload and public grid shape", {
  for (n in c(1000L, 10000L, 100000L, 1000000L)) for (owners in 2:3) {
    workloads <- .vert_mpc_workloads(n = n, owners = owners)
    expect_length(workloads, 19L)
    for (w in workloads) {
      result <- .vert_mpc_cost(w, list(records = list()), print = FALSE)
      expected <- if(!is.null(w$derived_lower_bytes)&&w$derived_lower_bytes>100e9)"no-go" else "undecided"
      expect_identical(result$status, expected)
      expect_equal(result$n, n); expect_equal(result$owners, owners)
      expect_true(is.na(result$cold_dsi_bytes)); expect_true(is.na(result$reused_seconds))
    }
    cox <- workloads[[1]]
    expect_equal(cox$reductions$score_entries, 100*21*20)
    expect_equal(cox$reductions$final_second_moment_entries, 100*210)
  }
})

test_that("existing catalogue families are retained without invented MPC entry costs", {
  for (owners in 2:3) {
    workloads <- .vert_mpc_workloads(owners = owners, include_catalogue = TRUE)
    expect_length(workloads, 40L)
    existing <- Filter(function(w) w$backend == "existing-core", workloads)
    expect_length(existing, 21L)
    expect_true(all(vapply(existing, function(w) !"production entry" %in% w$missing, logical(1))))
  }
})

test_that("committed measurements retain trials and explicit missing engine prices", {
  prices <- jsonlite::fromJSON("inst/extdata/mpc-costs.json", simplifyVector = FALSE)
  expect_false(prices$milestone_3b_complete)
  expect_length(prices$records, 0L)
  expect_length(prices$native_kernel_prices, 96L)
  expect_length(prices$native_summaries, 16L)
  expect_true(all(vapply(prices$native_kernel_prices, function(x)
    x$scope == "native-kernel-only" && is.null(x$dsi_request_bytes) && is.null(x$relay_rounds), logical(1))))
  expect_true(all(vapply(prices$unavailable_prices, function(x)
    is.null(x$seconds) && is.null(x$bytes), logical(1))))
  grid <- jsonlite::fromJSON("inst/extdata/mpc-ledger.json", simplifyVector = FALSE)
  expect_length(grid, 320L)
  expect_true(all(vapply(grid, function(x) x$status %in% c("undecided","no-go"), logical(1))))
})

test_that("GEE uses the minimum-field floor without assuming whole-graph eligibility", {
  for(owners in 2:3) {
    workloads <- .vert_mpc_workloads(owners=owners,passes=1)
    gee <- Filter(function(w)grepl("^gee-",w$family),workloads)
    expect_length(gee,8L)
    for(w in gee) {
      result <- .vert_mpc_cost(w,list(records=list()),print=FALSE)
      expect_true(is.na(w$field_bits))
      expect_identical(result$status,if(w$assumptions$cluster_size==5L)"no-go" else "undecided")
      if(w$assumptions$cluster_size==5L)expect_gt(result$derived_lower_bytes,100e9) else expect_lt(result$derived_lower_bytes,100e9)
      expect_equal(result$measured_lower_bytes,0)
      expect_true(is.na(result$cold_dsi_bytes))
    }
  }
})

test_that("Breslow final-information floor survives a one-pass budget", {
  for(owners in 2:3) {
    w <- .vert_mpc_workloads(owners=owners,passes=1)
    expect_identical(.vert_mpc_cost(w[[1]],list(records=list()),print=FALSE)$status,"undecided")
    expect_identical(.vert_mpc_cost(w[[2]],list(records=list()),print=FALSE)$status,"undecided")
    expect_gt(1000*210*.vert_mascot_triple_byte_floor(owners,256L),100e9)
    for(i in 3L) {
      result <- .vert_mpc_cost(w[[i]],list(records=list()),print=FALSE)
      expect_identical(result$status,"no-go")
      expect_gt(result$derived_lower_bytes,100e9)
      expect_true(is.na(result$cold_dsi_bytes))
    }
  }
})
