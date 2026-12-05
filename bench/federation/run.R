#!/usr/bin/env Rscript
# One family/shape per process; invoke with timeout 1500.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 4L)
family <- args[[1L]]; n <- as.integer(args[[2L]]); p <- as.integer(args[[3L]])
out <- normalizePath(args[[4L]], mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(n >= 20L, p >= 2L)
library(DSI)
library(DSLite)
library(dsVertClient)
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
config <- DSLite::defaultDSConfiguration(include = "dsVert")
server <- DSLite::newDSLiteServer(tables = parts, config = config, strict = TRUE)
assign("dsvert_benchmark_server", server, envir = .GlobalEnv)
builder <- DSI::newDSLoginBuilder()
for (site in names(parts)) builder$append(server = site,
  url = "dsvert_benchmark_server", table = site, driver = "DSLiteDriver")
conns <- DSI::datashield.login(builder$build(), assign = TRUE, symbol = "D")
on.exit <- NULL
prefix <- file.path(out, paste(family, n, p, sep = "-"))
phases <- list(); fit <- NULL; status <- "ok"
t0 <- proc.time()[[3L]]
tryCatch({
  t <- proc.time()[[3L]]
  dsVertClient::ds.psiAlign("D", "id", "DA", datasources = conns)
  phases$alignment <- proc.time()[[3L]] - t
  t <- proc.time()[[3L]]
  fit <- dsVertClient::ds.vertGLM(y ~ ., data = "DA", family = family,
    x_vars = list(A = colnames(X)[seq_len(p %/% 2)],
                  B = colnames(X)[seq.int(p %/% 2 + 1L, p)]),
    y_server = "A", tol = 1e-7, max_iter = 100L,
    verbose = TRUE, datasources = conns)
  phases$fit <- proc.time()[[3L]] - t
}, error = function(e) status <<- conditionMessage(e))
elapsed <- proc.time()[[3L]] - t0
try(DSI::datashield.logout(conns), silent = TRUE)
row <- data.frame(family, n, p, elapsed, status,
  converged = if (is.null(fit)) FALSE else isTRUE(fit$converged),
  coefficient_error = if (is.null(fit)) NA_real_ else max(abs(coef(fit) - coef(reference))),
  se_error = if (is.null(fit)) NA_real_ else max(abs(fit$standard_errors - sqrt(diag(vcov(reference))))))
write.csv(row, paste0(prefix, ".csv"), row.names = FALSE)
saveRDS(list(result = row, phases = phases), paste0(prefix, ".rds"))
capture.output(sessionInfo(), file = paste0(prefix, "-session.txt"))
print(row)
if (!identical(status, "ok")) quit(status = 1L)
