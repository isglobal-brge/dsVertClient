#' @export
print.ds.vertFederation <- function(x, ...) {
  cat("Vertically aligned dsVert federation\n")
  cat("  Symbol:", x$symbol, "\n")
  cat("  Sites:", paste(x$sites, collapse = ", "), "\n")
  if (identical(x$version, 2L) && is.data.frame(x$public_schema)) {
    cat("  Public columns:", nrow(x$public_schema), "\n")
  }
  cat("  PSI attested:", isTRUE(x$attestation$alignment_attested), "\n")
  invisible(x)
}
