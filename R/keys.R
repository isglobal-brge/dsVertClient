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

#' Show which connected servers recognise each other
#' @param datasources DataSHIELD connections.
#' @return A table of each server's registered keys, including unknown keys.
#' @export
ds.vert.trusted <- function(datasources = NULL) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  own <- ds.vert.key(datasources)
  lists <- .dsvert_aggregate_strict(datasources, call("vertTrustedDS"),
    operation = "read registered public keys")
  rows <- lapply(names(lists), function(site) {
    known <- as.character(lists[[site]])
    peers <- unique(c(unname(own), known))
    connection <- names(own)[match(peers, own)]
    connection[is.na(connection)] <- "unknown key"
    data.frame(server = site, connection = connection, key = peers,
      recognised = peers == own[[site]] | peers %in% known,
      stringsAsFactors = FALSE)
  })
  rownames_out <- do.call(rbind, rows)
  rownames(rownames_out) <- NULL
  rownames_out
}
