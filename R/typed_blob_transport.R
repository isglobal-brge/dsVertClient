# Client pump for producer-minted, purpose-bound server blob tickets.

.dsvert_dsi_retry_deadline_seconds <- function() {
  value <- getOption(
    "dsvert.dsi.retry_deadline_seconds",
    getOption("dsvert.dsi.timeout_seconds", 300))
  value <- suppressWarnings(as.numeric(value))
  if (length(value) != 1L || is.na(value) || !is.finite(value) ||
      value <= 0 || value > 24 * 60 * 60) {
    stop("DSI retry deadline must be between zero and 24 hours",
         call. = FALSE)
  }
  value
}

.dsvert_monotonic_seconds <- function() {
  unname(proc.time()[["elapsed"]])
}

.dsvert_retry_sleep <- function(seconds) Sys.sleep(seconds)

.dsvert_retry_jitter <- function() stats::runif(1L, 0.75, 1.25)

.dsvert_retry_deadline_condition <- function(operation) {
  structure(
    list(
      message = paste0(
        "DataSHIELD transport remained unavailable until the retry ",
        "deadline during '", operation,
        "'; the idempotent request remains resumable."),
      call = NULL, code = "retry_deadline_exceeded",
      operation = operation),
    class = c(
      "dsvert_retry_deadline_exceeded", "retry_deadline_exceeded",
      "dsvert_transport_unavailable", "transport_unavailable",
      "error", "condition"))
}

# Retry only an unavailable/ambiguous response.  There is deliberately no
# attempt counter: availability is governed by a monotonic deadline, while the
# immutable request bytes and server-side idempotency key never change.
.dsvert_retry_idempotent <- function(
    attempt, classify, operation,
    timeout_seconds = .dsvert_dsi_retry_deadline_seconds(),
    .clock = .dsvert_monotonic_seconds, .sleep = .dsvert_retry_sleep,
    .jitter = .dsvert_retry_jitter) {
  if (!is.function(attempt) || !is.function(classify) ||
      !is.character(operation) || length(operation) != 1L ||
      is.na(operation) || !nzchar(operation) || !is.function(.clock) ||
      !is.function(.sleep) || !is.function(.jitter)) {
    stop("Invalid idempotent DSI retry contract", call. = FALSE)
  }
  timeout_seconds <- suppressWarnings(as.numeric(timeout_seconds))
  if (length(timeout_seconds) != 1L || is.na(timeout_seconds) ||
      !is.finite(timeout_seconds) || timeout_seconds <= 0 ||
      timeout_seconds > 24 * 60 * 60) {
    stop("Invalid idempotent DSI retry deadline", call. = FALSE)
  }
  started <- .clock()
  if (!is.numeric(started) || length(started) != 1L || is.na(started) ||
      !is.finite(started)) {
    stop("Monotonic DSI retry clock is unavailable", call. = FALSE)
  }
  deadline <- started + timeout_seconds
  unavailable <- 0L
  repeat {
    response <- attempt()
    classified <- classify(response)
    if (!is.list(classified) ||
        !is.character(classified$state) ||
        length(classified$state) != 1L || is.na(classified$state)) {
      stop("Invalid idempotent DSI retry classifier", call. = FALSE)
    }
    if (!identical(classified$state, "missing")) return(classified)
    unavailable <- unavailable + 1L
    now <- .clock()
    if (!is.numeric(now) || length(now) != 1L || is.na(now) ||
        !is.finite(now) || now < started) {
      stop("Monotonic DSI retry clock moved backwards", call. = FALSE)
    }
    if (now >= deadline) stop(.dsvert_retry_deadline_condition(operation))
    jitter <- .jitter()
    if (!is.numeric(jitter) || length(jitter) != 1L || is.na(jitter) ||
        !is.finite(jitter) || jitter < 0.5 || jitter > 1.5) {
      stop("Invalid data-independent DSI retry jitter", call. = FALSE)
    }
    exponent <- min(unavailable - 1L, 6L)
    delay <- min(1, 0.025 * 2^exponent) * jitter
    .sleep(min(delay, deadline - now))
  }
}

# Internal formal GLM/Cox relay. The signed lifecycle has already selected the
# artifact and roles; this wrapper may choose only the pinned finalizer key and
# the ephemeral session. It reuses the one generic ticket/frame pump below.

# Internal formal-GLM control relay. Rock has already selected the next
# lifecycle record and its direction; the client supplies only the fixed peer
# connection, its pinned transport key, and the ephemeral typed-blob session.

