#' Read each server's disclosure settings
#' @param datasources Named DataSHIELD connections.
#' @return Named server security profiles.
#' @export
ds.vertSecurityStatus <- function(datasources = NULL) {
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  .dsvert_aggregate_strict(datasources, call(name = "dsvertSecurityProfileDS"),
    operation = "server disclosure settings")
}

#' @export
print.ds.vertSecurityStatus <- function(x, ...) {
  print(unclass(x), ...)
  invisible(x)
}
