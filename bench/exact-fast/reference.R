# Synthetic plaintext oracles only. No MPC fit or parity claim is made here.
# Usage: Rscript reference.R N P FAMILY OUTPUT_DIRECTORY
# P includes the intercept; FAMILY can be 'all'. Run under an external timeout.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
n <- as.integer(args[[1L]])
p <- as.integer(args[[2L]])
stopifnot(n %in% c(1000L, 10000L, 100000L), p %in% c(5L, 20L))
families <- c("gaussian", "binomial", "poisson", "negative_binomial", "ordinal",
              "multinomial", "ridge", "lasso", "lmm", "glmm", "gee", "cox")
if (args[[3L]] != "all") families <- match.arg(args[[3L]], families)
dir.create(args[[4L]], showWarnings = FALSE, recursive = TRUE)
set.seed(20261205 + n + p)
x <- matrix(rnorm(n * (p - 1L)), n)
colnames(x) <- paste0("x", seq_len(p - 1L))
eta <- .2 + as.numeric(x %*% rep(.3 / sqrt(p - 1L), p - 1L))
group <- rep(seq_len(ceiling(n / 20)), each = 20)[seq_len(n)]
random_intercept <- rnorm(max(group), sd = .6)[group]
data <- as.data.frame(x)
data$gaussian <- eta + rnorm(n)
data$binomial <- rbinom(n, 1, plogis(eta))
data$poisson <- rpois(n, exp(eta))
data$negative_binomial <- rnbinom(n, mu = exp(eta), size = 2)
data$ordinal <- ordered(cut(eta + rlogis(n), c(-Inf, -.5, .5, Inf), labels = FALSE))
probabilities <- cbind(1, exp(eta), exp(-eta / 2))
probabilities <- probabilities / rowSums(probabilities)
uniform <- runif(n)
data$multinomial <- factor(1L + (uniform > probabilities[, 1]) +
                           (uniform > rowSums(probabilities[, 1:2])))
data$mixed_y <- eta + random_intercept + rnorm(n)
data$mixed_binary <- rbinom(n, 1, plogis(eta + random_intercept))
data$group <- factor(group)
event_time <- rexp(n, exp(eta) / 10)
censor_time <- rexp(n, .03)
data$time <- pmin(event_time, censor_time)
data$event <- as.integer(event_time <= censor_time)
formula_for <- function(response, random = FALSE) {
  as.formula(paste(response, "~", paste(colnames(x), collapse = "+"),
    if (random) "+ (1|group)" else ""))
}
fit_reference <- function(family) {
  switch(family,
    gaussian = lm(formula_for("gaussian"), data),
    binomial = glm(formula_for("binomial"), data, family = binomial()),
    poisson = glm(formula_for("poisson"), data, family = poisson()),
    negative_binomial = MASS::glm.nb(formula_for("negative_binomial"), data),
    ordinal = MASS::polr(formula_for("ordinal"), data, Hess = TRUE),
    multinomial = nnet::multinom(formula_for("multinomial"), data,
      trace = FALSE, Hess = TRUE, maxit = 200, reltol = 1e-10),
    ridge = glmnet::glmnet(x, data$gaussian, alpha = 0, lambda = .05,
      standardize = FALSE, thresh = 1e-12),
    lasso = glmnet::glmnet(x, data$gaussian, alpha = 1, lambda = .05,
      standardize = FALSE, thresh = 1e-12),
    lmm = lme4::lmer(formula_for("mixed_y", TRUE), data, REML = FALSE),
    glmm = lme4::glmer(formula_for("mixed_binary", TRUE), data,
      family = binomial(), nAGQ = 1,
      control = lme4::glmerControl(optimizer = "bobyqa")),
    gee = geepack::geeglm(formula_for("mixed_y"), data, id = group,
      family = gaussian(), corstr = "exchangeable"),
    cox = survival::coxph(formula_for("survival::Surv(time,event)"), data,
      ties = "breslow", singular.ok = FALSE))
}

rows <- list()
for (family in families) {
  prefix <- file.path(args[[4L]], paste(family, n, p, sep = "-"))
  warnings <- character()
  Rprof(paste0(prefix, ".Rprof"), interval = .01)
  timing <- system.time(fit <- tryCatch(withCallingHandlers(fit_reference(family),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) e))
  Rprof(NULL)
  if (inherits(fit, "error")) {
    rows[[length(rows) + 1L]] <- data.frame(family, n, p,
      seconds = timing[["elapsed"]], status = conditionMessage(fit), mpc_status = "not_implemented")
    next
  }
  beta <- if (family %in% c("lmm", "glmm")) lme4::fixef(fit) else coef(fit)
  if (family == "ordinal") beta <- c(beta, fit$zeta)
  covariance <- tryCatch(as.matrix(vcov(fit)), error = function(e) NULL)
  log_likelihood <- tryCatch(as.numeric(logLik(fit)), error = function(e) NA_real_)
  # Store only synthetic reference summaries. No model frames, residuals,
  # fitted vectors, random effects or source records enter these artifacts.
  saveRDS(list(family = family, n = n, p = p, coefficients = beta,
    covariance = covariance, logLik = log_likelihood,
    warnings = warnings, mpc_status = "not_implemented"), paste0(prefix, ".rds"))
  rows[[length(rows) + 1L]] <- data.frame(family, n, p,
    seconds = timing[["elapsed"]], status = if (length(warnings)) "reference_warning" else "reference_ok",
    mpc_status = "not_implemented")
  capture.output(summaryRprof(paste0(prefix, ".Rprof")), file = paste0(prefix, "-profile.txt"))
}
write.csv(do.call(rbind, rows), file.path(args[[4L]], paste0("reference-", n, "-", p, ".csv")),
          row.names = FALSE)
capture.output(sessionInfo(), file = file.path(args[[4L]], "session-info.txt"))
