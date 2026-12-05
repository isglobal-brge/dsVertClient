test_that("client DSI framing matches the server golden wire contract", {
  values <- c(
    "", "abc_DEF-09",
    paste0(strrep("A", 20), "\"", strrep("B", 20)),
    "{\"a\":\"b\\\\c\",\"n\":1}", "é")
  expected <- c(
    "DSV1R_", "DSV1R_abc_DEF-09",
    paste0("DSV1L_20-", strrep("A", 20), "2220-", strrep("B", 20)),
    "DSV1B_eyJhIjoiYlxcYyIsIm4iOjF9", "DSV1B_w6k")
  encoded <- vapply(
    values, .dsvert_dsi_text_encode, character(1L), USE.NAMES = FALSE)

  expect_identical(encoded, expected)
  expect_identical(vapply(
    encoded, .dsvert_dsi_text_decode, character(1L), USE.NAMES = FALSE),
    values)
})

test_that("DSV1 package generations fail closed in both directions and mixed", {
  raw <- "{\"version\":\"old-raw-client\"}"
  framed <- .dsvert_dsi_text_encode(raw)

  old_to_new <- tryCatch(
    .dsvert_dsi_text_decode(raw, "old client payload"),
    error = identity)
  new_to_old <- tryCatch(
    jsonlite::fromJSON(framed, simplifyVector = FALSE),
    error = identity)

  expect_s3_class(old_to_new, "error")
  expect_s3_class(new_to_old, "error")
  expect_identical(.dsvert_dsi_text_decode(framed), raw)

  first_data_free_phase <- c(
    current = TRUE,
    legacy = !inherits(new_to_old, "error"))
  protected_access_started <- FALSE
  if (all(first_data_free_phase)) protected_access_started <- TRUE
  expect_false(all(first_data_free_phase))
  expect_false(protected_access_started)
})

test_that("DSI JSON framing declares only the retained relay field", {
  expect_identical(names(.DSVERT_DSI_TEXT_REMOTE_FORMALS), "psiPaddedRelayExchangeDS")
  expect_identical(.DSVERT_DSI_TEXT_REMOTE_FORMALS[[1L]], "request_json")
  expect_false("exactGCExchangeDS" %in%
                 names(.DSVERT_DSI_TEXT_REMOTE_FORMALS))
  expect_false("psiPaddedFilterDS" %in%
                 names(.DSVERT_DSI_TEXT_REMOTE_FORMALS))

  skip_if_not_installed("dsVert")
  server <- asNamespace("dsVert")
  if (!all(vapply(names(.DSVERT_DSI_TEXT_REMOTE_FORMALS), exists,
                  logical(1L), envir = server, inherits = FALSE))) {
    skip("requires the paired current dsVert source namespace")
  }
  for (method in names(.DSVERT_DSI_TEXT_REMOTE_FORMALS)) {
    expect_true(exists(method, envir = server, inherits = FALSE),
                info = method)
    expect_setequal(
      intersect(names(formals(get(method, envir = server))),
                .DSVERT_DSI_TEXT_REMOTE_FORMALS[[method]]),
      .DSVERT_DSI_TEXT_REMOTE_FORMALS[[method]])
  }
})

test_that("rewriter frames only the explicit promoted arguments once", {
  for (method in names(.DSVERT_DSI_TEXT_REMOTE_FORMALS)) {
    payload <- as.character(jsonlite::toJSON(
      list(value = "quoted\\path"), auto_unbox = TRUE))
    arguments <- stats::setNames(
      rep(list(payload),
          length(.DSVERT_DSI_TEXT_REMOTE_FORMALS[[method]])),
      .DSVERT_DSI_TEXT_REMOTE_FORMALS[[method]])
    expression <- as.call(c(list(as.name(method)), arguments))
    framed <- .dsvert_dsi_text_frame_expressions(expression)
    for (argument in names(arguments)) {
      expect_true(.dsvert_dsi_text_is_framed(framed[[argument]]),
                  info = paste(method, argument))
      expect_identical(
        .dsvert_dsi_text_decode(framed[[argument]]), arguments[[argument]])
    }
    expect_error(
      .dsvert_dsi_text_frame_expressions(framed), "already framed")
  }

  exact <- call(
    "exactGCExchangeDS", session_id = "session", operation_id = "operation",
    delivery_payload = "safe_Base64url-")
  assign <- call("psiPaddedFilterDS", data = as.name("data"))
  expect_identical(.dsvert_dsi_text_frame_expressions(exact), exact)
  expect_identical(.dsvert_dsi_text_frame_expressions(assign), assign)
})

test_that("aggregate boundaries frame before validation and send", {
  raw <- call(
    "psiPaddedRelayExchangeDS",
    request_json = "{\"routes\":[{\"peer\":\"p1\"}]}",
    session_id = "session")
  seen <- list()
  aggregate <- function(conns, expr, ...) {
    seen[[length(seen) + 1L]] <<- expr
    stats::setNames(list(TRUE), names(conns))
  }
  result <- .dsvert_aggregate_strict(
    list(site = list()), raw, result_contract = "logical_true",
    .aggregate = aggregate)
  expect_identical(result, list(site = TRUE))
  expect_true(.dsvert_dsi_text_is_framed(seen[[1L]]$request_json))
  expect_identical(
    .dsvert_dsi_text_decode(seen[[1L]]$request_json), raw$request_json)

  expect_error(
    .dsvert_transport_aggregate(
      aggregate, list(site = list()), raw, async = FALSE),
    "Unframed promoted DSI call")


})
