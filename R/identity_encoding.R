.dsvert_normalize_identity_pk <- function(value) {
  if (!is.character(value) || length(value) != 1L || is.na(value))
    stop("Invalid peer identity", call. = FALSE)
  encoded <- chartr("-_", "+/", value)
  encoded <- paste0(encoded, strrep("=", (4L - nchar(encoded) %% 4L) %% 4L))
  bytes <- tryCatch(jsonlite::base64_dec(encoded), error = function(e) raw())
  if (length(bytes) != 32L) stop("Invalid peer identity", call. = FALSE)
  .dsvert_exact_gc_b64url_encode(bytes)
}

.dsvert_decode_public_key <- function(value, n = 32L, what = "public key") {
  encoded <- chartr("-_", "+/", value)
  encoded <- paste0(encoded, strrep("=", (4L - nchar(encoded) %% 4L) %% 4L))
  bytes <- tryCatch(jsonlite::base64_dec(encoded), error = function(e) raw())
  if (length(bytes) != n) stop("Invalid ", what, call. = FALSE)
  bytes
}
