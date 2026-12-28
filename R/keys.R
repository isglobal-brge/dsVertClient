#' Read connected servers' public keys
#' @param datasources DataSHIELD connections.
#' @return Named public keys, with public storage information in an attribute.
#' @export
ds.vert.key <- function(datasources = NULL) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  out <- .vert_request(datasources, call("vertKeyDS"))
  keys <- vapply(out, function(x) x$key, character(1))
  attr(keys, "storage") <- lapply(out, function(x) x$storage)
  if (any(vapply(out, function(x) isTRUE(x$replaced), logical(1))))
    message("A lost or copied service key was replaced. Ask the other administrators to register the new public key and start fresh logins.")
  keys
}

#' Show which connected servers recognise each other
#' @param datasources DataSHIELD connections.
#' @return A table of each server's registered keys, including unknown keys.
#' @export
ds.vert.trusted <- function(datasources = NULL) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  own <- ds.vert.key(datasources)
  lists <- .vert_request(datasources, call("vertTrustedDS"))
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
