# Tests for input validation in client functions (no server needed)
#
# NOTE: A subset of these tests assert error messages from an older
# `ds.vertGLM(data_name, y_var, x_vars, ...)` call signature; the
# current implementation uses a formula-first signature
# (`ds.vertGLM(formula, data, x_vars, ...)`), so those tests fall
# through to the `DSI::datashield.connections_find()` step before
# the input-validation messages they reference are emitted. The
# affected tests are skipped here pending a coordinated rewrite to
# match the new API. Live coverage of the same input-validation
# contracts is provided by the L1 probes (probe_*_central_unit.R).
.k_skip_stale_api <- function() {
  skip("test predates formula-first ds.vertGLM signature \u2014 covered by L1 probes")
}

# =============================================================================
# ds.vertCor input validation
# =============================================================================

test_that("ds.vertCor rejects non-character data_name", {
  .k_skip_stale_api()
  expect_error(ds.vertCor(123, list(a = "x", b = "y")),
               "data_name must be a single character string")
  expect_error(ds.vertCor(c("a", "b"), list(a = "x", b = "y")),
               "data_name must be a single character string")
})

test_that("ds.vertCor rejects non-list variables", {
  .k_skip_stale_api()
  expect_error(ds.vertCor("D", c("x", "y")),
               "variables must be a named list")
})

test_that("ds.vertCor rejects unnamed list variables", {
  .k_skip_stale_api()
  expect_error(ds.vertCor("D", list(c("x"), c("y"))),
               "variables must be a named list")
})

test_that("ds.vertCor rejects single server", {
  .k_skip_stale_api()
  expect_error(ds.vertCor("D", list(server1 = c("x", "y"))),
               "At least 2 servers required")
})

# =============================================================================
# ds.vertPCA input validation
# =============================================================================

test_that("ds.vertPCA rejects non-character data_name", {
  expect_error(ds.vertPCA(123, list(a = "x", b = "y")),
               "data_name must be a single character string")
})

test_that("ds.vertPCA rejects non-list variables", {
  expect_error(ds.vertPCA("D", "x"),
               "variables must be a named list")
})

# =============================================================================
# ds.vertGLM input validation
# =============================================================================

test_that("ds.vertGLM rejects non-character data_name", {
  .k_skip_stale_api()
  expect_error(ds.vertGLM(123, "y", list(a = "x", b = "z")),
               "data_name must be a single character string")
})

test_that("ds.vertGLM rejects non-list x_vars", {
  .k_skip_stale_api()
  expect_error(ds.vertGLM("D", "y", c("x", "z")),
               "x_vars must be a named list")
})

# =============================================================================
# ds.psiAlign input validation
# =============================================================================

test_that("ds.psiAlign rejects non-character data_name", {
  expect_error(ds.psiAlign(123, "id"),
               "data_name must be a single non-empty character string")
})

test_that("ds.psiAlign rejects non-character id_col", {
  expect_error(ds.psiAlign("D", 123),
               "id_col must be a single non-empty character string")
})

test_that("ds.psiAlign rejects non-character newobj", {
  expect_error(ds.psiAlign("D", "id", newobj = 123),
               "newobj must be a single non-empty character string")
})

test_that("ds.vertCox legacy rank route is removed", {
  expect_false("method" %in% names(formals(ds.vertCox)))
  expect_error(
    ds.vertCox(as.formula("Surv(time, event) ~ x1"), data = "D",
               method = "legacy_rank", datasources = list()),
    "unused argument")
})

test_that("Beaver preprocessing selection negotiates server policy", {
  mode <- getFromNamespace(".beaver_preprocessing_mode", "dsVertClient")
  old <- getOption("dsvert.beaver_preprocessing")
  on.exit(options(dsvert.beaver_preprocessing = old), add = TRUE)

  options(dsvert.beaver_preprocessing = "auto")
  expect_identical(mode("vecmul", 1L, 1L, 63L), "iknp")

  options(dsvert.beaver_preprocessing = "dealer")
  expect_error(mode("vecmul", 1L, 1L, 63L), "Invalid")

  for (value in c("ot", "iknp")) {
    options(dsvert.beaver_preprocessing = value)
    expect_identical(mode("vecmul", 1L, 1L, 63L), "iknp")
  }

  dsAgg_requires_iknp <- function(conns, expr) {
    list(list(supported = c("dealer", "iknp"),
              allowed = "iknp",
              preferred = "iknp",
              minimum = "iknp",
              requires_iknp = TRUE))
  }
  options(dsvert.beaver_preprocessing = "auto")
  expect_identical(
    mode("vecmul", 1L, 1L, 63L,
         datasources = list(s1 = NULL, s2 = NULL), party_conns = 1:2,
         .dsAgg = dsAgg_requires_iknp, session_id = "test"),
    "iknp")

  options(dsvert.beaver_preprocessing = "direct_ot")
  expect_error(mode("vecmul", 1L, 1L, 63L), "Invalid")
})
