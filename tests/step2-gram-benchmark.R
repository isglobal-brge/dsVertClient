# Synthetic preparation benchmark. Protected fits are unavailable; never report
# local arithmetic or alignment as an end-to-end encrypted model measurement.
# Run from dsVertClient: Rscript tests/step2-gram-benchmark.R N P OUTPUT
# P excludes the intercept. Pin the entire process tree to one CPU externally.
source("tests/step1-fixture.R")
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
n <- as.integer(args[1]); p <- as.integer(args[2]); output <- args[3]
stopifnot(n %in% c(1000L, 10000L, 100000L), p %in% c(5L, 20L))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
set.seed(20261228 + n + p)
x <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", seq_len(p))))
x[, 2] <- .5 * x[, 1] + x[, 2]
y <- .4 + drop(x %*% rep(.3 / sqrt(p), p)) + rnorm(n)
data <- data.frame(id = seq_len(n), x, y = y)
left <- seq_len(p %/% 2L)
parts <- list(A = data[sample.int(n), c("id", colnames(x)[left], "y")],
              B = data[sample.int(n), c("id", colnames(x)[-left])])
fixture <- step1_fixture(parts, file.path(output, "services"))
fixture$metrics$bytes <- 0; fixture$metrics$calls <- 0
start <- proc.time()[3]
fed <- ds.vert.align("D", id = "id", datasources = fixture$conns)
alignment_seconds <- unname(proc.time()[3] - start)
alignment_bytes <- fixture$metrics$bytes; alignment_calls <- fixture$metrics$calls
stopifnot(fed$n == n)
frames <- lapply(fixture$server$getSessionIds(), function(s)
  get("D_aligned", envir = fixture$server$getSession(s)))
stopifnot(identical(frames[[1]]$id, frames[[2]]$id))
joined <- Reduce(function(a, b) merge(a, b, by = "id"), frames)
stopifnot(isTRUE(all.equal(as.matrix(joined[, names(data)]), as.matrix(data),
                           check.attributes = FALSE)))

# Exercise the actual front doors. A local exception is not a successful fit.
before <- c(fixture$metrics$bytes, fixture$metrics$calls)
refusals <- vapply(list(
  function() ds.vert.glm(y ~ x1, data = "D", family = "gaussian", datasources = fixture$conns),
  function() ds.vert.cor("D", datasources = fixture$conns),
  function() ds.vert.pca("D", datasources = fixture$conns),
  function() ds.vert.lasso_iter(y ~ x1, data = "D", datasources = fixture$conns)),
  function(f) tryCatch({ f(); FALSE }, error = function(e)
    grepl("new dsVert computation core", conditionMessage(e))), logical(1))
stopifnot(all(refusals), identical(before,
  c(fixture$metrics$bytes, fixture$metrics$calls)))
fixture$cleanup()

# From here on all inputs are synthetic rows already held by this test process.
# No server aggregate has been requested, reconstructed or released.
helper <- function(name) getFromNamespace(name, "dsVertClient")
start <- proc.time()[3]
values <- cbind(x, y = y)
center <- colMeans(values)
moments <- helper(".vert_moments")(n, n, center, crossprod(sweep(values, 2, center)))
moments_seconds <- unname(proc.time()[3] - start)
start <- proc.time()[3]
fit <- helper(".vert_gaussian")(moments, "y", colnames(x))
gaussian_seconds <- unname(proc.time()[3] - start)
reference <- glm(y ~ ., data = data[, -1], family = gaussian())
coefficient_error <- max(abs(fit$coefficients - coef(reference)))
se_error <- max(abs(fit$se - sqrt(diag(vcov(reference)))))
deviance_error <- abs(fit$deviance - deviance(reference))
subset <- helper(".vert_gaussian")(moments, "y", colnames(x)[left])
subset_reference <- glm(y ~ ., data = data[, c(colnames(x)[left], "y")])
subset_error <- max(abs(subset$coefficients - coef(subset_reference)))

start <- proc.time()[3]
correlation <- helper(".vert_cor")(moments, colnames(x))
pca <- helper(".vert_pca")(moments, colnames(x), scale. = TRUE)
multivariate_seconds <- unname(proc.time()[3] - start)
correlation_error <- max(abs(correlation - cor(x)))
pca_error <- max(abs(pca$sdev - prcomp(x, scale. = TRUE, retx = FALSE)$sdev))

start <- proc.time()[3]
ridge <- helper(".vert_penalized")(moments, "y", colnames(x), .05,
                                    alpha = 0, standardize = FALSE)[[1]]
lasso <- helper(".vert_penalized")(moments, "y", colnames(x), .05,
                                    alpha = 1, standardize = FALSE, tol = 1e-10)[[1]]
penalty_seconds <- unname(proc.time()[3] - start)
xc <- scale(x, center = TRUE, scale = FALSE); yc <- y - mean(y)
ridge_reference <- lm.fit(rbind(xc, sqrt(n * .05) * diag(p)), c(yc, rep(0, p)))
ridge_error <- max(abs(unname(ridge$coefficients[-1]) - ridge_reference$coefficients))
objective <- function(v) {
  beta <- v[seq_len(p)] - v[p + seq_len(p)]
  mean((yc - xc %*% beta)^2) / 2 + .05 * sum(v)
}
gradient <- function(v) {
  g <- drop(crossprod(xc, xc %*% (v[seq_len(p)] - v[p + seq_len(p)]) - yc)) / n
  c(g, -g) + .05
}
lasso_reference <- optim(rep(0, 2 * p), objective, gradient, method = "L-BFGS-B",
  lower = 0, control = list(factr = 1, pgtol = 1e-10, maxit = 10000))
stopifnot(lasso_reference$convergence == 0L)
lasso_error <- max(abs(unname(lasso$coefficients[-1]) -
  (lasso_reference$par[seq_len(p)] - lasso_reference$par[p + seq_len(p)])))
stopifnot(coefficient_error < 1e-8, se_error < 1e-8, deviance_error < 1e-6,
  subset_error < 1e-8, correlation_error < 1e-10, pca_error < 1e-10,
  ridge_error < 1e-8, lasso_error < 2e-6, lasso$kkt < 1e-9)

result <- data.frame(n, p, owners = 2L, alignment_seconds, alignment_bytes,
  alignment_calls, protected_fit_status = "not_implemented",
  protected_fit_seconds = NA_real_, protected_fit_bytes = NA_real_,
  protected_fit_calls = NA_integer_, refusal_calls = 0L,
  synthetic_moments_seconds = moments_seconds, synthetic_gaussian_seconds = gaussian_seconds,
  synthetic_multivariate_seconds = multivariate_seconds,
  synthetic_penalty_seconds = penalty_seconds, coefficient_error, se_error, deviance_error,
  subset_error, correlation_error, pca_error, ridge_error, lasso_error, lasso_kkt = lasso$kkt)
write.csv(result, file.path(output, "result.csv"), row.names = FALSE)
saveRDS(list(gaussian = fit, reference = list(coefficients = coef(reference),
  covariance = vcov(reference), deviance = deviance(reference)), ridge = ridge,
  lasso = lasso, protected_fit_status = "not_implemented"),
  file.path(output, "numerical-results.rds"))
print(result)
