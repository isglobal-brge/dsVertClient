# Assemble the joined normal equations from independently authenticated pairs.
# No custodian receives another custodian's columns.
.dsvert_gaussian_gram_many <- function(data, response, mapping, conns, owner, ring, source_session_id) {
  features <- unlist(mapping, use.names = FALSE)
  columns <- c("(Intercept)", features); p <- length(columns)
  XtX <- matrix(NA_real_, p, p, dimnames = list(columns, columns))
  Xty <- stats::setNames(rep(NA_real_, p), columns)
  peers <- setdiff(names(conns), owner)
  n <- NULL; yty <- NULL
  for (peer in peers) {
    pair <- c(owner, peer)
    block <- .dsvert_lmm_gram_pair(data, response, mapping[pair], conns[pair], ring, source_session_id)
    if (!is.null(n) && (!identical(n, block$n) ||
        !isTRUE(all.equal(yty, block$yty, tolerance = 1e-8))))
      stop("Pairwise normal equations disagree on the common cohort", call. = FALSE)
    n <- block$n; yty <- block$yty
    index <- match(names(block$coefficients), columns)
    XtX[index, index] <- block$XtX; Xty[index] <- block$Xty
  }
  if (length(peers) > 1L) for (pair in utils::combn(peers, 2L, simplify = FALSE)) {
    if (!length(mapping[[pair[[1L]]]]) || !length(mapping[[pair[[2L]]]])) next
    pivot <- mapping[[pair[[1L]]]][[1L]]
    local_mapping <- mapping[pair]
    local_mapping[[1L]] <- setdiff(local_mapping[[1L]], pivot)
    block <- .dsvert_lmm_gram_pair(data, pivot, local_mapping, conns[pair], ring, source_session_id)
    if (!identical(n, block$n)) stop("Pairwise cohort sizes disagree", call. = FALSE)
    augmented <- rbind(cbind(block$XtX, block$Xty), c(block$Xty, block$yty))
    index <- match(c(names(block$coefficients), pivot), columns)
    XtX[index, index] <- augmented
  }
  if (anyNA(XtX) || anyNA(Xty)) stop("Incomplete joined normal equations", call. = FALSE)
  beta <- drop(solve(XtX, Xty))
  list(XtX = XtX, Xty = Xty, yty = yty, coefficients = beta, n = n,
    deviance = as.numeric(yty - 2 * sum(beta * Xty) + crossprod(beta, XtX %*% beta)))
}
