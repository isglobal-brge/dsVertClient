# A majorant changes only the search direction; it is never reported as
# observed information or a sampling covariance.
.dsvert_multinomial_step <- function(information, majorant, gradient) {
  solve_positive <- function(H) {
    if (!is.matrix(H) || nrow(H) != length(gradient) ||
        ncol(H) != length(gradient) || any(!is.finite(H))) return(NULL)
    factor <- tryCatch(chol((H+t(H))/2),error=function(e)NULL)
    if (is.null(factor)) return(NULL)
    drop(backsolve(factor,forwardsolve(t(factor),gradient)))
  }
  step <- solve_positive(information)
  method <- "empirical_information"
  if (is.null(step)) {
    step <- solve_positive(majorant)
    method <- "bohning_majorant_after_empirical_information_rejected"
  }
  if (is.null(step) || any(!is.finite(step)))
    stop("The multinomial information and majorant are singular",call.=FALSE)
  list(step=step,method=method)
}
