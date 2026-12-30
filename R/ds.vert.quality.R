.dsvert_quality <- function(status = c("ok", "approximate", "degraded",
                                       "failed"),
                            warnings = character(0),
                            metrics = list()) {
  status <- match.arg(status)
  list(status = status,
       warnings = as.character(warnings),
       metrics = metrics)
}

