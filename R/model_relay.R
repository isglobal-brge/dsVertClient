# Stream one opaque authenticated frame through the existing connector. get()
# consumes numbered source blocks; put() numbers destination fragments; the
# final action consumes the tail. Calls are not protocol dependency rounds.
.vert_relay_frame <- function(frame, get, put, consume, width, tail_size = 131072L) {
  if (!is.list(frame) || length(width) != 1L || !is.finite(width) || width < 1L ||
      width != floor(width) || length(tail_size) != 1L || !is.finite(tail_size) ||
      tail_size < 1L || tail_size != floor(tail_size)) stop("Invalid model relay frame", call. = FALSE)
  blocks <- frame$blocks
  if (!is.null(blocks) && (length(blocks) != 1L || !is.numeric(blocks) ||
      !is.finite(blocks) || blocks < 1L || blocks != floor(blocks)))
    stop("Invalid model relay block count", call. = FALSE)
  number <- 0L; tail <- ""; bytes <- 0; gets <- 0L
  send <- function(value, last) {
    if (!is.character(value) || length(value) != 1L || is.na(value) ||
        nchar(value, type = "chars") != nchar(value, type = "bytes"))
      stop("Invalid opaque model relay payload", call. = FALSE)
    size <- nchar(value, type = "bytes"); bytes <<- bytes + size; at <- 1
    while (size - at + 1 > if (last) tail_size else 0) {
      take <- min(width, size - at + 1 - if (last) tail_size else 0)
      number <<- number + 1L
      put(number, substr(value, at, at + take - 1))
      at <- at + take
    }
    if (last) tail <<- substr(value, at, size)
  }
  if (!is.null(blocks)) {
    for (b in seq_len(blocks)) {
      value <- get(b); gets <- gets + 1L
      send(value, b == blocks)
    }
  } else send(frame$message, TRUE)
  reply <- consume(tail)
  list(reply = reply, envelope_text_bytes = bytes, relay_leg_bytes = 2 * bytes,
       get_calls = gets, put_calls = number, consume_calls = 1L)
}
