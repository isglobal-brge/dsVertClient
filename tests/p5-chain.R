# Installed, strict-DSLite regression for shared relay/incident extraction.
args <- commandArgs(TRUE)
owners <- as.integer(args[1]); root <- args[2]
source("tests/step1-fixture.R")
set.seed(5310); n <- 60L
D <- data.frame(id = seq_len(n), x = rnorm(n), z = rnorm(n))
D$y <- rpois(n, exp(.1 + .2*D$x - .1*D$z))
parts <- list(A = D[c("id", "y", "x")], B = D[c("id", "z")])
if (owners == 3L) parts$C <- D["id"]
f <- step1_fixture(parts, root)
invisible(ds.vert.align("D", id = "id", datasources = f$conns))
start <- proc.time()
fit <- ds.vert.glm(y ~ x + z, "D", family = "poisson", datasources = f$conns)
ref <- glm(y ~ x + z, poisson(), D, control = glm.control(epsilon = 1e-15, maxit = 200))
X <- model.matrix(ref)
se <- sqrt(diag(solve(crossprod(X, X * fitted(ref)))))
errors <- c(coefficients = max(abs(coef(fit)-coef(ref))), se = max(abs(fit$se-se)),
            deviance = abs(fit$deviance-deviance(ref))/max(1,abs(deviance(ref))))
stopifnot(all(errors < 1e-8))
print(list(owners = owners, errors = errors, seconds = proc.time()-start,
           dsi_bytes = f$metrics$bytes, request_bytes = f$metrics$request_bytes,
           reply_bytes = f$metrics$reply_bytes, calls = f$metrics$calls))
f$cleanup()
