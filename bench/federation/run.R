#!/usr/bin/env Rscript
# One family/shape per process; invoke with timeout 1440.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 4L)
family <- args[[1L]]; n <- as.integer(args[[2L]]); p <- as.integer(args[[3L]])
out <- normalizePath(args[[4L]], mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(n >= 20L, p >= 2L)
library(DSI)
library(DSLite)
library(dsVertClient)
source("bench/federation/fixture.R")
metric <- function(...) invisible(NULL)
if (nzchar(Sys.getenv("DSVERT_BENCH_METRICS"))) {
  source("bench/federation/metrics.R")
  metric <- benchmark_metrics(Sys.getenv("DSVERT_BENCH_METRICS"))
}
set.seed(42001)
X <- matrix(rnorm(n * p, sd = .3), n, p,
            dimnames = list(NULL, paste0("x", seq_len(p))))
eta <- .1 + drop(X %*% rep(.2, p))
y <- switch(family, gaussian = eta + rnorm(n, sd = .5),
            binomial = rbinom(n, 1, plogis(eta)),
            poisson = rpois(n, exp(eta)))
joined <- data.frame(y, X)
reference <- glm(y ~ ., data = joined, family = family)
parts <- list(A = data.frame(id = seq_len(n), y, X[, seq_len(p %/% 2), drop = FALSE]),
              B = data.frame(id = seq_len(n), X[, seq.int(p %/% 2 + 1L, p), drop = FALSE]))
if (identical(Sys.getenv("DSVERT_SERVERS"), "3")) {
  stopifnot(p >= 3L)
  chunks <- split(seq_len(p), rep(1:3, length.out = p))
  parts <- lapply(chunks, function(ix) data.frame(id = seq_len(n), X[, ix, drop = FALSE]))
  names(parts) <- c("A", "B", "C"); parts$A$y <- y
}
fixture <- provision_federation(parts, file.path(out, "custodians"),
  Sys.getenv("DSVERT_MPC_BINARY"), worker = Sys.getenv("DSVERT_WORKER", "true") == "true")
conns <- fixture$conns
prefix <- file.path(out, paste(family, n, p, sep = "-"))
phases <- list(); fit <- NULL; status <- "ok"
t0 <- proc.time()[[3L]]
tryCatch({
  t <- proc.time()[[3L]]
  metric("phase", "alignment", "start")
  dsVertClient::ds.psiAlign("D", "id", "DA", datasources = conns)
  phases$alignment <- proc.time()[[3L]] - t
  metric("phase", "alignment", "end", phases$alignment)
  t <- proc.time()[[3L]]
  metric("phase", "fit", "start")
  fit <- dsVertClient::ds.vertGLM(reformulate(colnames(X), response = "y"), data = "DA", family = family,
    x_vars = lapply(parts, function(frame) intersect(names(frame), colnames(X))),
    y_server = "A", tol = 1e-6, lambda = 0, max_iter = 100L,
    verbose = TRUE, datasources = conns)
  phases$fit <- proc.time()[[3L]] - t
  metric("phase", "fit", "end", phases$fit)
}, error = function(e) status <<- conditionMessage(e))
elapsed <- proc.time()[[3L]] - t0
try(DSI::datashield.logout(conns), silent = TRUE)
comparison_error <- function(observed, expected) {
  # Three owners can produce a different canonical column order from joined R.
  # Matching lengths alone is insufficient to establish coefficient parity.
  if (is.null(names(observed)) || anyDuplicated(names(observed)) ||
      !setequal(names(observed), names(expected))) return(Inf)
  max(abs(observed[names(expected)] - expected))
}
row <- data.frame(family, n, p, servers = length(conns), elapsed, status,
  converged = if (is.null(fit)) FALSE else isTRUE(fit$converged),
  coefficient_error = if (is.null(fit)) NA_real_ else comparison_error(coef(fit), coef(reference)),
  se_error = if (is.null(fit)) NA_real_ else comparison_error(fit$std_errors, sqrt(diag(vcov(reference)))))
row <- validate_comparison(row, if(family=="binomial") 1e-4 else 1e-6, TRUE)
status <- row$status
write.csv(row, paste0(prefix, ".csv"), row.names = FALSE)
saveRDS(list(result = row, phases = phases), paste0(prefix, ".rds"))
capture.output(sessionInfo(), file = paste0(prefix, "-session.txt"))
print(row)
if (!identical(status, "ok")) quit(status = 1L)
