#' @title Federated multiple imputation with Rubin pooling
#' @description Fit a GLM on vertically partitioned DataSHIELD data with
#'   multiple imputation of missing values. Imputations stay on the
#'   server holding the missing variable (via
#'   its local imputation routine); the client only ever sees the
#'   \eqn{M} pooled coefficient vectors and covariance matrices and
#'   applies Rubin's rules client-side.
#'
#'   Protocol for each of \eqn{m = 1..M}:
#'     1. On every server holding a column with missingness, call
#'        \code{vertImputedDS} with seed \eqn{s_m}. The server
#'        draws a local imputation using a Bayesian-ridge model
#'        conditional on the other complete-case columns available on
#'        that server. Each round assigns a separate working data frame
#'        with the original column names and unchanged row alignment.
#'     2. Run \code{\link{ds.vert.glm}} on the imputed data, collect
#'        \code{beta_m} and \code{Cov(beta_m)}.
#'     3. Client accumulates \eqn{(\beta_m, \mathrm{Cov}_m)}.
#'
#'   Rubin's pooling rules are applied client-side:
#'     \deqn{\bar\beta = \frac{1}{M}\sum_m \beta_m}
#'     \deqn{W = \frac{1}{M}\sum_m \mathrm{Cov}_m}
#'     \deqn{B = \frac{1}{M-1} \sum_m (\beta_m-\bar\beta)(\beta_m-\bar\beta)^T}
#'     \deqn{T = W + (1 + 1/M) B}
#'
#' @param formula Model formula.
#' @param data Aligned data-frame name.
#' @param impute_columns Character vector of column names with
#'   missingness that should be imputed (on whichever server holds
#'   them). Per-server column presence is auto-detected.
#' @param m Number of imputations (default 20).
#' @param control Controls for the protected GLM fits.
#' @param family GLM family.
#' @param datasources DataSHIELD connection object.
#' @param intercept_only Allow local posterior predictive draws, or refuse when no local predictor is available.
#' @param seed RNG seed (default 1L). Each round and variable receives a distinct deterministic seed.
#' @return A \code{ds.vertMI} object with fields \code{coefficients},
#'   \code{covariance} (Rubin total variance T), \code{std_errors},
#'   \code{within}, \code{between}, \code{fmi} (fraction of missing
#'   information), \code{m}, \code{family}, \code{fits} (list of the M
#'   inner \code{ds.glm} fits).
#' @export
ds.vert.mi <- function(formula, data = NULL, impute_columns = NULL,
                       m = 20L, family = "gaussian", control = list(),
                       datasources = NULL, seed = 1L,
                       intercept_only = c("aggregate", "error")) {
  intercept_only <- match.arg(intercept_only)
  if (is.null(datasources)) datasources <- DSI::datashield.connections_find()
  server_names <- names(datasources)
  if (is.null(impute_columns) || length(impute_columns) == 0L) {
    stop("impute_columns required: name at least one column with missingness",
         call. = FALSE)
  }
  if(length(m)!=1L||!is.numeric(m)||!is.finite(m)||m!=floor(m)||m<2L)
    stop("m must be an integer >= 2",call.=FALSE)
  if(length(seed)!=1L||!is.numeric(seed)||!is.finite(seed)||seed!=floor(seed)||
     seed<0||seed+m*length(impute_columns)+length(impute_columns)>.Machine$integer.max)
    stop("Supply a nonnegative seed whose imputation sequence fits an R integer",call.=FALSE)
  if(is.character(formula))formula<-stats::as.formula(formula,env=baseenv())
  m <- as.integer(m)
  if (m < 2L) stop("m must be >= 2", call. = FALSE)

  # Schema discovery rejects ambiguous names before changing server data.
  schema<-.vert_model_call(datasources,data,"imputation-schema","schema")
  if(!is.character(impute_columns)||anyNA(impute_columns)||anyDuplicated(impute_columns))
    stop("Select distinct columns to impute",call.=FALSE)
  for(v in impute_columns) {
    holders<-vapply(schema,function(s)v%in%s$columns,logical(1))
    if(sum(holders)!=1L)stop("Imputation column ",v," is missing or ambiguous",call.=FALSE)
  }
  fits<-vector("list",m);imputation_log<-list()
  run<-function(mi) {
    working_name<-paste0("dsvert_mi_",paste(format(openssl::rand_bytes(12)),collapse=""))
    on.exit(suppressWarnings(try(DSI::datashield.rm(datasources,working_name),silent=TRUE)))
    request<-list(columns=as.list(impute_columns),predictors=as.list(all.vars(formula)),
      seed=as.integer(seed+mi*length(impute_columns)),
      allow_intercept_only=identical(intercept_only,"aggregate"))
    failures<-list()
    tryCatch(DSI::datashield.assign.expr(datasources,symbol=working_name,
      expr=.vert_call_text(call("vertImputedDS",data=data,value=.vert_token(request))),async=FALSE,
      errors.print=FALSE,error=function(site,message)failures[[site]]<<-message),
      error=function(e){if(!length(failures))stop(e)})
    if(length(failures))stop(paste(paste0(names(failures),": ",unlist(failures)),collapse="\n"),call.=FALSE)
    summaries<-.vert_model_call(datasources,working_name,"imputation-info","imputation")
    for(srv in server_names)for(v in names(summaries[[srv]])) {
      info<-summaries[[srv]][[v]]
      imputation_log[[length(imputation_log)+1L]]<<-data.frame(round=mi,variable=v,server=srv,
        n_imputed=info$n_imputed,n_observed=info$n_observed,method=info$method,
        n_predictors=info$n_predictors,intercept_only=info$intercept_only,stringsAsFactors=FALSE)
    }
    ds.vert.glm(formula,data=working_name,family=family,control=control,datasources=datasources)
  }
  for(mi in seq_len(m)) {
    message("Imputation ",mi," of ",m,".")
    fits[[mi]]<-run(mi)
    if(!isTRUE(fits[[mi]]$converged))stop("An imputed model did not converge",call.=FALSE)
  }

  # Rubin pooling.
  betas <- do.call(cbind, lapply(fits, function(f) as.numeric(f$coefficients)))
  covs <- lapply(fits, function(f) {
    if (is.null(f$covariance)) {
      stop("Inner ds.vert.glm did not return covariance.", call. = FALSE)
    }
    as.matrix(f$covariance)
  })
  beta_bar <- rowMeans(betas)
  W <- Reduce(`+`, covs) / m
  dev <- sweep(betas, 1L, beta_bar)
  B <- (dev %*% t(dev)) / max(m - 1L, 1L)
  Tmat <- W + (1 + 1 / m) * B
  se <- sqrt(pmax(diag(Tmat), 0))
  nm <- names(fits[[1]]$coefficients)
  names(beta_bar) <- names(se) <- nm
  dimnames(W) <- dimnames(B) <- dimnames(Tmat) <- list(nm, nm)
  target_order <- c("(Intercept)", attr(stats::terms(formula), "term.labels"))
  target_order <- target_order[target_order %in% nm]
  ord <- match(c(target_order, setdiff(nm, target_order)), nm)
  if (length(ord) == length(nm) && all(!is.na(ord))) {
    beta_bar <- beta_bar[ord]
    se <- se[ord]
    W <- W[ord, ord, drop = FALSE]
    B <- B[ord, ord, drop = FALSE]
    Tmat <- Tmat[ord, ord, drop = FALSE]
    nm <- nm[ord]
  }
  # Fraction of missing information (per-coefficient).
  lambda_hat <- (1 + 1 / m) * diag(B) / pmax(diag(Tmat), 1e-30)
  r <- (1 + 1 / m) * diag(B) / pmax(diag(W), 1e-30)
  df <- (m - 1) * (1 + 1 / r)^2
  fmi <- (r + 2 / (df + 3)) / (r + 1)
  names(lambda_hat) <- names(fmi) <- nm
  imputation_log <- if (length(imputation_log)) {
    do.call(rbind, imputation_log)
  } else {
    data.frame()
  }
  quality_warnings <- character(0)
  quality_status <- "ok"
  if (nrow(imputation_log) > 0L) {
    if (all((imputation_log$n_imputed %||% 0L) == 0L, na.rm = TRUE)) {
      quality_warnings <- c(quality_warnings,
        "No missing cells were imputed. If missingness existed before alignment, align the original data before ds.vert.mi().")
      quality_status <- "degraded"
    }
    if (any(imputation_log$intercept_only %in% TRUE)) {
      quality_warnings <- c(quality_warnings,
        "At least one variable used a local intercept-only predictive distribution; predictors held elsewhere were not used.")
    }

  }

  out <- list(
    coefficients = beta_bar,
    covariance   = Tmat,
    within       = W,
    between      = B,
    std_errors   = se,
    lambda_hat   = lambda_hat,
    fmi          = fmi,
    m            = m,
    family       = family,
    n_obs        = fits[[1]]$nobs,
    imputation_log = imputation_log,
    quality      = list(status = quality_status,
                        warnings = quality_warnings),
    fits         = fits,
    traffic      = Reduce(function(x,y)Map(`+`,x,y),lapply(fits,`[[`,"traffic")),
    call         = match.call())
  class(out) <- c("ds.vertMI", "list")
  out
}

#' @export
print.ds.vertMI <- function(x, ...) {
  cat("dsVert multiple-imputation GLM (Rubin-pooled)\n")
  cat(sprintf("  M = %d imputations   family = %s   N = %d\n",
              x$m, x$family, x$n_obs))
  if (!is.null(x$quality$status)) {
    cat(sprintf("  Quality: %s\n", x$quality$status))
    if (length(x$quality$warnings)) {
      for (w in x$quality$warnings) cat("  - ", w, "\n", sep = "")
    }
  }
  z <- x$coefficients / x$std_errors
  p <- 2 * stats::pnorm(-abs(z))
  df <- data.frame(
    Estimate = x$coefficients,
    SE       = x$std_errors,
    z        = z,
    p        = p,
    FMI      = x$fmi,
    check.names = FALSE)
  print(round(df, 5L))
  invisible(x)
}
