library(testthat)
source("R/model_relay.R")

test_that("inline and streamed envelopes preserve bytes and consuming action", {
  for (owners in 2:3) for (width in c(1L, 7L, 786432L)) for (size in c(0L, 1L, 9L, 1000L)) {
    payload <- substr(paste(rep("opaque-message-", 100), collapse = ""), 1, size)
    for (stream in c(FALSE, TRUE)) {
      middle <- floor(nchar(payload)/2)
      pieces <- c(substr(payload, 1, middle), substr(payload, middle + 1, nchar(payload)))
      got <- character(); numbers <- integer(); consumed <- 0L
      frame <- if (stream) list(blocks = length(pieces)) else list(message = payload)
      run <- .vert_relay_frame(frame, function(b) pieces[b], function(number, value) {
        numbers <<- c(numbers, number); got <<- c(got, value)
      }, function(tail) { consumed <<- consumed + 1L; got <<- c(got, tail); "accepted" },
      width = width, tail_size = 8L)
      expect_identical(paste(got, collapse = ""), payload)
      expect_identical(numbers, seq_len(run$put_calls))
      expect_identical(consumed, 1L); expect_identical(run$reply, "accepted")
      expect_equal(run$envelope_text_bytes, nchar(payload, type = "bytes"))
      expect_equal(run$relay_leg_bytes, 2 * nchar(payload, type = "bytes"))
      expect_equal(run$get_calls, if (stream) 2L else 0L)
    }
  }
})

test_that("incomplete frame and failed fragment never consume", {
  consume <- function(x) stop("unexpected consume")
  for (frame in list(list(), list(blocks = 0), list(blocks = 1.5), list(message = NA_character_)))
    expect_error(.vert_relay_frame(frame, identity, identity, consume, 10), "Invalid")
  expect_error(.vert_relay_frame(list(message = "0123456789"), identity,
    function(...) stop("fragment unavailable"), consume, width = 2, tail_size = 2), "fragment unavailable")
})
