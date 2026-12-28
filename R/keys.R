#' Read connected servers' public keys
#' @param datasources DataSHIELD connections.
#' @return Named public keys, with public storage information in an attribute.
#' @export
ds.vert.key <- function(datasources = NULL) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  out <- .dsvert_aggregate_strict(datasources, call("vertKeyDS"),
    operation = "read server public keys")
  keys <- vapply(out, function(x) x$key, character(1))
  attr(keys, "storage") <- lapply(out, function(x) x$storage)
  if (any(vapply(out, function(x) isTRUE(x$replaced), logical(1))))
    message("A copied key was replaced. Ask the other administrators to register the new public key.")
  keys
}
