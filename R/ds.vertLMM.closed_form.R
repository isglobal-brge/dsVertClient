# Null-coalescing helper (base R has no %||%)
`%||%` <- function(a, b) if (is.null(a)) b else a
