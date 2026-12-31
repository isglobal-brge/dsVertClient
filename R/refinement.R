# A hard limit is independent of progress: even a decreasing bound can have a
# nonzero arithmetic floor. Never return an uncertified candidate at the limit.
.vert_refinement <- function(label, limit=12L) {
  count<-0L
  function() {
    count<<-count+1L
    if(count>limit)stop(label, " could not meet the numerical error bound after ",limit,
      " refinements. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
    invisible(count)
  }
}
