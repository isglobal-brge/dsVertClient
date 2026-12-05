# Validate a public optimizer limit; stop when the aggregate convergence test passes.
.dsvert_iteration_limit <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != floor(value) || value < 0 ||
      value > .Machine$integer.max)
    stop("Iteration limit must be one non-negative integer", call. = FALSE)
  as.integer(value)
}
