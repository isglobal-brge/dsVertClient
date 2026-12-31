# Opal's parser refuses an empty string literal, most punctuation, non-ASCII
# and calls to unregistered functions such as character(0); DSLite takes
# several of them. Every expression the client builds must lex for Opal.

test_that("pieced model payloads end without an empty string literal", {
  sent <- list()
  local_mocked_bindings(
    .vert_request = function(conns, expr) {
      sent[[length(sent) + 1L]] <<- .vert_call_text(expr)
      stats::setNames(list(list(ready = TRUE)), names(conns))
    },
    .package = "dsVertClient")
  conns <- list(hospital1 = list())
  .vert_model_call(conns, "DA2", "model-test", "pass",
                   list(coefficients = as.list(seq_len(30000) / 7)))
  expect_gt(length(sent), 2L)
  for (text in sent) expect_null(.dsvert_opal_refusal(text), info = substr(text, 1L, 80L))
  final <- parse(text = sent[[length(sent)]])[[1L]]
  expect_identical(final, call("vertModelDS", data = "DA2", model = "model-test",
                               action = "pass", number = 0L))
  # A small payload still travels as value, and an empty relay tail is left
  # out (the server's value defaults to "").
  sent <- list()
  .vert_model_call(conns, "DA2", "model-test", "pass", list(kind = "score"))
  expect_identical(names(parse(text = sent[[1L]])[[1L]])[-1L],
                   c("data", "model", "action", "number", "value"))
  sent <- list()
  .vert_model_call(conns, "DA2", "model-test", "row-ack-last", value = "")
  expect_identical(parse(text = sent[[1L]])[[1L]],
                   call("vertModelDS", data = "DA2", model = "model-test",
                        action = "row-ack-last", number = 0L))
  expect_null(.dsvert_opal_refusal(sent[[1L]]))
})

test_that("pieced alignment requests end with a named run", {
  sent <- list()
  reply <- .vert_token(list(valid = TRUE))
  local_mocked_bindings(
    .vert_request = function(conns, expr) {
      sent[[length(sent) + 1L]] <<- .vert_call_text(expr)
      value <- if (identical(expr$mode, "put")) list(received = expr$number) else
        list(value = reply)
      stats::setNames(list(value), names(conns))
    },
    .package = "dsVertClient")
  conns <- list(hospital1 = list(), hospital2 = list())
  session <- "align-00112233445566778899aabbccddeeff"
  big <- list(Action = "prepare", Ticket = paste(rep("ab", 90000), collapse = ""))
  out <- .vert_exchange(conns, session, list(hospital1 = big,
                                            hospital2 = list(Action = "prepare", Ticket = "")))
  expect_identical(out, list(hospital1 = list(valid = TRUE), hospital2 = list(valid = TRUE)))
  for (text in sent) expect_null(.dsvert_opal_refusal(text), info = substr(text, 1L, 80L))
  calls <- lapply(sent, function(text) parse(text = text)[[1L]])
  modes <- vapply(calls, function(x) if (is.null(x$mode)) "value" else x$mode, character(1))
  expect_identical(modes, c("put", "put", "run", "value"))
  expect_identical(calls[[3L]], call("vertAlignDS", session = session, mode = "run"))
  expect_null(calls[[3L]]$value)
  expect_identical(.vert_untoken(calls[[4L]]$value), list(Action = "prepare", Ticket = ""))
})

test_that("aggregate literals lex for Opal and reach the server unchanged", {
  values <- list(
    edges = c(-Inf, 27, Inf),
    awkward = c(1/3, 5e-324, 1e300, -0.1, NaN, NA, 2^53 + 2),
    empty = "", spaced = "a b/c", accented = "edad \u00e1",
    zero = character(0), none = numeric(0), named = c(a = 1L, b = NA),
    nested = list(x = "", y = c(-Inf, 1)))
  expr <- as.call(c(list(as.name("dsvertHistogramDS"), data_name = "DA2",
                         variable = "bmi", flag = TRUE, count = -3L, top = Inf,
                         bottom = -Inf), values))
  encoded <- .dsvert_literal_expression(expr)
  expect_null(.dsvert_opal_refusal(encoded))
  received <- .dsvert_test_received_arguments(encoded)
  expect_identical(received[names(values)], values)
  # Opal-safe scalars stay as they are.
  expect_identical(as.list(encoded)[c("data_name", "variable", "flag", "count", "top", "bottom")],
                   as.list(expr)[c("data_name", "variable", "flag", "count", "top", "bottom")])
})

test_that("the installed server decodes infinite literals faithfully", {
  skip_if_not_installed("dsVert")
  decode <- function(value) eval(.dsvert_literal_expression(call("f", x = value))$x,
                                 asNamespace("dsVert"))
  if (inherits(try(decode(c(-Inf, Inf)), silent = TRUE), "try-error"))
    skip("the installed dsVert predates infinite literals")
  # The reproduction of the platform report: edges used to arrive as NA 27 NA.
  edges <- eval(as.list(.dsvert_literal_expression(call("f", edges = c(-Inf, 27, Inf))))$edges,
                asNamespace("dsVert"))
  expect_identical(edges, c(-Inf, 27, Inf))
  value <- c(-Inf, 1/3, NaN, NA, 5e-324, Inf)
  expect_identical(decode(value), value)
  expect_identical(decode(c(a = "", b = NA)), c(a = "", b = NA))
})
