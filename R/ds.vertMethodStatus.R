#' Describe the supported model families
#' @param method Optional method name.
#' @return A data frame of methods and their computation and release contracts.
#' @export
ds.vertMethodStatus <- function(method = NULL) {
  methods <- c("ds.vertGLM", "ds.vertNB", "ds.vertOrdinal", "ds.vertMultinom",
    "ds.vertLASSO", "ds.vertLMM", "ds.vertGLMM", "ds.vertGEE", "ds.vertCox",
    "ds.vertIPW", "ds.vertMI")
  result <- data.frame(method = methods, computation = "secret shares",
    release = "custodian disclosure thresholds", stringsAsFactors = FALSE)
  if (!is.null(method)) result <- result[result$method %in% method, , drop = FALSE]
  result
}

#' @export
print.ds.vertMethodStatus <- function(x, ...) {
  print.data.frame(as.data.frame(x), ...)
  invisible(x)
}
