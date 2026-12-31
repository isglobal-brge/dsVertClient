# Benchmark signatures describe the formula sent to the servers. A client R
# environment is invocation state; it is not sent with the IPW formula text.
row3_request <- function(signature) {
  if(is.list(signature$request$ipw)&&inherits(signature$request$ipw$formula,'formula'))
    signature$request$ipw$formula<-paste(deparse(signature$request$ipw$formula),collapse=' ')
  signature
}
