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

test_that("merged chain and admission final actions preserve the shared framing contract", {
  env <- new.env(parent=globalenv())
  sys.source("R/chain_score.R",env)
  conns <- setNames(lapply(1:3,function(i)structure(list(),class="DSLiteConnection")),LETTERS[1:3])
  plan <- list(keys=list(A="key-a",B="key-b",C="key-c"))
  payload <- strrep("opaque-",230000L)
  for(prefix in c("chain-","achain-")) {
    calls <- list()
    env$.vert_model_call <- function(conns,data,model,action,value="",number=0L) {
      calls[[length(calls)+1L]] <<- list(action=action,value=value,number=number)
      setNames(list(list(accepted=TRUE)),names(conns))
    }
    link <- env$.vert_chain_link(conns,"D","model",plan,prefix,list(group=1L))
    result <- link$relay(list(messages=list("key-b"=list(message=payload))),"A","B","input","inputs")
    last <- calls[[length(calls)]]
    chunks <- vapply(head(calls,-1L),`[[`,character(1),"value")
    if(prefix=="chain-") {
      expect_identical(last$action,"chain-input-last")
      expect_identical(last$number,1L)
      tail <- last$value
      expect_lte(nchar(tail),786432L)
    } else {
      expect_identical(last$action,"achain-input")
      expect_identical(last$value$peer,"key-a")
      tail <- last$value$message
      expect_lte(nchar(tail),131072L)
    }
    expect_identical(paste0(c(chunks,tail),collapse=""),payload)
    expect_true(result$accepted)
    expect_equal(link$metrics$inputs,nchar(payload))
    expect_equal(link$metrics$relay_legs,2*nchar(payload))
  }
})
