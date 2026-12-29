test_that("privacy refusal names the connection and closes the attempted federation", {
  env <- new.env(parent = environment(.vert_start))
  calls <- character()
  env$.vert_request <- function(conns, expr) {
    action <- if (is.call(expr)) as.character(expr[[1L]]) else
      as.character(expr[[1L]][[1L]])
    calls <<- c(calls, action)
    if (action == "vertHelloDS") return(list(
      A = list(key = "key-A", hello = "hello-A"),
      B = list(key = "key-B", hello = "hello-B")))
    if (action == "vertBindDS") stop(paste0(
      'Public key key-B uses datashield.privacyControlLevel "permissive"; ',
      'this server requires "non-permissive". Ask the administrators to align privacy levels and start a fresh alignment'), call. = FALSE)
    if (action == "vertCloseDS") return(list())
    stop("Unexpected call after privacy refusal")
  }
  start <- .vert_start
  environment(start) <- env
  expect_error(start("D", "id", list(A = 1, B = 2)),
    "Connection 'B' .*datashield.privacyControlLevel.*non-permissive")
  expect_identical(calls, c("vertHelloDS", "vertBindDS", "vertCloseDS"))
})
