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
    {
      expect_equal(cox$reductions$score_entries, 100*19)
      expect_equal(cox$reductions$score_aggregation_engine_products, 0)
      expect_equal(cox$reductions$final_first_moment_entries, 100*20)
      expect_equal(cox$reductions$final_second_moment_entries, 0)
    }
    expect_match(cox$assumptions$route, "piece-C")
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

test_that("native numerical fits retain certificates without completing the protected-fit gate", {
  prices <- jsonlite::fromJSON("inst/extdata/mpc-costs.json", simplifyVector = FALSE)
  expect_true(length(prices$native_fit_records)>0)
  for(r in prices$native_fit_records) {
    expect_false(r$full_protected_fit)
    expect_identical(r$scope,"native-numerical-fit-only")
    if(r$status=="completed") {
      expect_true(r$result$certificate$Complete && r$result$certificate$Pass)
      expect_gt(r$native_serialized_bytes,0)
      expect_true(all(unlist(r$result$reference_errors)<1e-8))
    } else {
      expect_null(r$native_serialized_bytes)
      expect_null(r$result)
    }
  }
  for(family in c("binomial","poisson")) for(owners in 2:3) {
    completed <- Filter(function(r)r$family==family && r$owners==owners && r$status=="completed",prices$native_fit_records)
    expect_true(length(completed)>0)
    guarded <- Filter(function(r)identical(r$preprocessing,"MASCOT-guard; chain-bulk"),completed)
    expect_true(length(guarded)>0)
    for(r in guarded) for(g in r$result$guards) {
      expect_true(g$pass)
      expect_equal(g$released_bits,1)
      expect_false(g$M_released)
    }
  }
  for(fixture in c("tied","stratified")) {
    completed <- Filter(function(r)r$family=="cox" && r$fixture==fixture &&
      r$owners==2 && r$status=="completed" && r$preprocessing=="MASCOT" &&
      r$workers==1,prices$native_fit_records)
    expect_true(length(completed)>0)
    for(r in completed) {
      expect_equal(r$rows,24)
      expect_equal(r$covariates,2)
      expect_match(r$input_sha256,"^[0-9a-f]{64}$")
      expect_true(r$result$preprocessing$dealer_entry_only)
    }
  }
  for(fixture in c("efron-pairs","exact-pairs","startstop")) {
    completed <- Filter(function(r)r$family=="cox" && r$fixture==fixture &&
      r$owners==2 && r$status=="completed" && r$preprocessing=="MASCOT",
      prices$native_fit_records)
    expect_true(length(completed)>0)
    for(r in completed)expect_equal(r$rows,if(fixture=="startstop")24 else 16)
  }
  three_cox <- Filter(function(r)r$family=="cox" && r$owners==3 &&
    r$status=="completed" && r$preprocessing=="MASCOT",prices$native_fit_records)
  expect_true(length(three_cox)>0)
  for(r in three_cox)expect_true(r$result$preprocessing$dealer_entry_only)
})

test_that("three-owner native batch prices require complete bounded trials", {
  prices <- jsonlite::fromJSON("inst/extdata/mpc-costs.json",simplifyVector=FALSE)
  for(primitive in c("truncpr","compare")) {
    complete <- Filter(function(r)r$owners==3 && r$primitive==primitive && r$status=="completed",prices$native_integer_records)
    expect_true(length(complete)>0)
    for(r in complete) {
      expect_lte(r$process_tree_wall_seconds,900)
      expect_identical(r$scope,"native-only")
      expect_equal(r$batch,1024)
      expect_equal(r$raw_bytes_per_unit*r$batch,r$raw_peer_bytes)
    }
  }
  for(r in prices$native_integer_records)if(r$status!="completed") {
    expect_null(r$raw_bytes_per_unit)
    expect_null(r$wall_seconds_per_unit)
  }
})

test_that("GEE sandwiches use piece C for both owner rosters", {
  for(owners in 2:3) {
    workloads <- .vert_mpc_workloads(owners=owners,passes=1)
    gee <- Filter(function(w)grepl("^gee-",w$family),workloads)
    expect_length(gee,8L)
    for(w in gee) {
      result <- .vert_mpc_cost(w,list(records=list()))
      expect_true(is.na(w$field_bits))
      expect_identical(result$status,"undecided")
      expect_equal(result$derived_lower_bytes,0)
      expect_true(is.na(result$cold_dsi_bytes))
      expect_equal(w$reductions$sandwich_engine_products,0)
      expect_equal(w$reductions$sandwich_share_values,w$assumptions$clusters*20)
      expect_equal(w$reductions$sandwich_pair_cross_sums, owners*(owners-1)*210)
      expect_match(w$assumptions$route,"piece-C")
    }
  }
})

test_that("Breslow final-information floor counts E*p, not released outer products", {
  for(owners in 2:3) {
    workloads <- .vert_mpc_workloads(owners=owners,passes=1)
    for(w in workloads[1:3]) {
      result <- .vert_mpc_cost(w,list(records=list()))
      expect_identical(result$status,"undecided")
      expect_true(is.na(result$cold_dsi_bytes))
      {
        expect_equal(w$reductions$reciprocals,0)
        expect_equal(w$reductions$score_entries,0)
        expect_equal(result$derived_lower_bytes,
          w$assumptions$events*20*.vert_mascot_triple_byte_floor(owners))
        expect_equal(w$reductions$final_mean_engine_products,w$assumptions$events*20)
      }
    }
  }
})
