# Public-shape accounting foundation. No registered model invokes the unfinished
# MPC engine. A flattened graph must count preprocessing once and online-only
# work separately; inclusive primitive prices are for display, never summed here.
.vert_mpc_gate <- function(seconds, bytes, memory, complete, certified,
                            lower_seconds = 0, lower_bytes = 0,
                            stream_proven_impossible = FALSE) {
  if (isTRUE(lower_seconds > 3600) || isTRUE(lower_bytes > 100e9) ||
      isTRUE(stream_proven_impossible)) return("no-go")
  if (isTRUE(complete) && isTRUE(certified) && all(is.finite(c(seconds, bytes, memory))) &&
      seconds <= 3600 && bytes <= 100e9 && memory <= 2e9) return("provisional-go")
  "undecided"
}

.vert_mpc_cost <- function(ledger, prices, print = FALSE) {
  required <- c("family", "owners", "n", "p", "backend", "version", "field_bits", "fraction")
  if (!all(required %in% names(ledger)) || !ledger$owners %in% 2:10 ||
      any(!is.finite(c(ledger$n, ledger$p))) || ledger$n < 1 || ledger$p < 1)
    stop("Invalid public MPC cost shape", call. = FALSE)
  seconds <- bytes <- lower_seconds <- lower_bytes <- 0
  missing <- character()
  if (!length(ledger$flat)) missing <- "flattened operation graph"
  for (resource in ledger$flat) {
    if (length(resource$count) != 1L || !is.finite(resource$count) || resource$count < 0 ||
        resource$count != floor(resource$count)) stop("Invalid MPC resource count", call. = FALSE)
    if (resource$count == 0) next
    found <- Filter(function(price) {
      identical(price$scope, "strict-DSLite") && identical(price$mode, "flattened") &&
        identical(price$primitive, resource$primitive) &&
        identical(price$backend, ledger$backend) && identical(price$version, ledger$version) &&
        isTRUE(price$owners == ledger$owners) && isTRUE(price$field_bits == ledger$field_bits) &&
        isTRUE(price$fraction == ledger$fraction) && isTRUE(price$width == resource$width) &&
        isTRUE(price$batch == resource$batch) && identical(price$status, "completed")
    }, prices$records)
    valid <- Filter(function(price) length(price$seconds) == 1L && length(price$bytes) == 1L &&
                      all(is.finite(c(price$seconds, price$bytes))) &&
                      price$seconds >= 0 && price$bytes >= 0, found)
    if (length(valid) != 1L) {
      missing <- c(missing, resource$primitive)
      next
    }
    price <- valid[[1]]
    seconds <- seconds + resource$count * price$seconds
    bytes <- bytes + resource$count * price$bytes
    # A pass budget is an upper schedule, not a measured lower bound.
    lower <- if (is.null(resource$lower_count)) 0 else resource$lower_count
    if (length(lower) != 1L || !is.finite(lower) || lower < 0 || lower > resource$count)
      stop("Invalid MPC lower-bound count", call. = FALSE)
    lower_seconds <- lower_seconds + lower * price$seconds
    lower_bytes <- lower_bytes + lower * price$bytes
  }
  missing <- unique(c(missing, ledger$missing))
  complete <- isTRUE(ledger$complete) && !length(missing)
  memory <- if (is.null(ledger$memory_bytes)) NA_real_ else ledger$memory_bytes
  derived_lower <- if(is.null(ledger$derived_lower_bytes))0 else ledger$derived_lower_bytes
  if(length(derived_lower)!=1L||!is.finite(derived_lower)||derived_lower<0)
    stop("Invalid derived traffic lower bound",call.=FALSE)
  status <- .vert_mpc_gate(if (complete) seconds else NA_real_, if (complete) bytes else NA_real_,
    memory, complete, isTRUE(ledger$certified), lower_seconds, max(lower_bytes,derived_lower),
    isTRUE(ledger$stream_proven_impossible))
  result <- list(family = ledger$family, owners = ledger$owners, n = ledger$n, p = ledger$p,
    status = status, cold_seconds = if (complete) seconds else NA_real_,
    cold_dsi_bytes = if (complete) bytes else NA_real_, memory_bytes = memory,
    reused_seconds = NA_real_, reused_dsi_bytes = NA_real_,
    known_component_seconds = seconds, known_component_bytes = bytes,
    measured_lower_seconds = lower_seconds, measured_lower_bytes = lower_bytes,
    derived_lower_bytes=derived_lower, lower_bound_basis=ledger$lower_bound_basis,
    missing = missing, reductions = ledger$reductions, assumptions = ledger$assumptions)
  if (isTRUE(print)) {
    if (complete) {
      cat(sprintf("Estimated time: %.1f minutes; estimated data transfer: %.2f GB.\n",
        seconds / 60, bytes / 1e9))
    } else {
      cat("No cost estimate is available yet for this model.\n")
    }
  }
  result
}

# MASCOT section 7.1, tau=4, lambda=128: the OT matrices and field
# correlations alone. Both relay legs carry base64 envelopes, so 8/3 times
# these bytes is a conservative DSI lower bound. Headers, MAC checks, input
# shares, additional encodings and every other part of the fit are omitted.
# This is a derived bound on this implementation, not a measured fit price.
.vert_mascot_triple_byte_floor <- function(owners, field_bits=128L) {
  stopifnot(length(field_bits)==1L,is.finite(field_bits),field_bits>=128L,
    field_bits==floor(field_bits))
  owners*(owners-1)*(4*128*field_bits+(4+5)*field_bits^2)/8*8/3
}

# Called after admission, before the final plan starts model uploads. The
# unfinished engine is never selected here. Unknown prices remain unknown.
.vert_mpc_preflight <- function(plan, owners, fraction, cached=FALSE) {
  version <- as.character(utils::packageVersion("dsVertClient"))
  ledger <- list(family=plan$family, owners=owners, n=plan$n, p=plan$parameters,
    backend="existing-core", version=version, field_bits=256L, fraction=fraction,
    flat=list(), complete=FALSE, certified=FALSE, memory_bytes=NA_real_,
    reductions=list(), assumptions=list(mode=plan$mode,cached_initial_moments=cached,
      rows="aligned rows; private ineligible rows still travel"),
    missing=c("current-version complete-fit unit prices", "complete operation graph and numerical certificate",
      "owner preflight memory bound", "cold and reused session accounting"))
  file <- system.file("extdata", "mpc-costs.json", package="dsVertClient")
  prices <- if(nzchar(file))jsonlite::fromJSON(file,simplifyVector=FALSE) else list(records=list())
  cost_only <- isTRUE(getOption("dsvert.cost.only", FALSE))
  result <- .vert_mpc_cost(ledger, prices,
    print = cost_only || isTRUE(getOption("dsvert.cost.show", FALSE)))
  if(cost_only) {
    condition <- structure(list(message="Stopped after the public cost preflight, before model uploads",
      call=NULL, estimate=result), class=c("dsvert_cost_only","error","condition"))
    stop(condition)
  }
  result
}

# These are public draft-2 reduction counts, not a completed operation graph.
# No private admission counts are queried, and no price is invented for entry.
.vert_mpc_workloads <- function(n = 100000L, p = 20L, owners = 2L, passes = 20L,
                                 include_catalogue = FALSE) {
  stopifnot(n >= 1, p >= 1, owners %in% 2:10, passes >= 1)
  base <- function(name, reductions = list(), assumptions = list(), extra = character()) {
    list(family = name, n = n, p = p, owners = owners, backend = "MASCOT",
      version = "range-sized-partial", field_bits = NA_integer_, fraction = 40L,
      flat = list(), complete = FALSE, certified = FALSE, memory_bytes = NA_real_,
      reductions = c(reductions,list(guard_fourth_moment_entries=choose(p+3,4))),
      assumptions = c(list(pass_budget = passes, shape_band="5% rounded up after admission",
        guard_matrix="remains inside engine", guard_timing="before first outcome-dependent coefficients and final model; repeat if weight band requires"), assumptions),
      missing = c("production entry", "complete-graph field size and edaBit unit prices",
        "complete signed arithmetic and reciprocal prices",
        "complete numerical certificate", "alignment/admission/uploads/guard/release costs", extra))
  }
  h <- p*(p+1)/2
  floor_for <- function(w, products, component, step) {
    w$derived_lower_bytes <- products*.vert_mascot_triple_byte_floor(owners)
    w$lower_bound_basis <- list(status="derived",component=component,
      products=products,bytes_per_product=.vert_mascot_triple_byte_floor(owners),
      workload="exact public synthetic shape; not inferred from a private rounded band",
      source=paste0("MASCOT CCS 2016 section 7.1; draft-2 step ",step),
      profile="padded KOS, tau=4, minimum field=128, OT=128, two base64 relay legs",
      field_bits=128L,field_scope="lower bound only; actual complete-graph field is unknown")
    w
  }
  # Addendum A3: risk totals only during score passes; E*p protected
  # first-moment products once at the final coefficients. All released outer
  # products are on the chain. Counts describe the unregistered candidate,
  # not a complete fit or an approved degree-two release.
  out <- lapply(c(100L, 1000L, 10000L), function(e) base(paste0("cox-breslow-E", e),
    if (e <= n && owners == 2L) list(score_entries = e*max(0, passes-1),
      score_aggregation_engine_products = 0, final_first_moment_entries = e*p,
      final_mean_engine_products = e*p, final_second_moment_entries = 0,
      reciprocals = e*max(0, passes-1), final_logs = e) else list(),
    list(events = e, free_first_pass = TRUE, feasible_shape = e <= n,
      first_pass_condition = "beta=0; weights and offsets at the time owner",
      route = if(owners==2L) "unregistered two-owner chain candidate" else "mixed-key chain unspecified"),
    c("degree-two release profile and check-lane composition", "field-to-integer chain exit",
      if(owners!=2L) "three-owner mixed-key product route",
      if (e > n) "requested event count exceeds rows; supply a feasible public shape")))
  for(i in seq_along(out)) if(isTRUE(out[[i]]$assumptions$feasible_shape) && owners==2L) {
    out[[i]] <- floor_for(out[[i]],out[[i]]$assumptions$events*p,
      "final protected first moments times reciprocals only", "cost addendum A3")
    out[[i]]$lower_bound_basis$source <- "MASCOT CCS 2016 section 7.1; cost addendum A3"
  }
  out[[length(out)+1L]] <- base("cox-efron-D30000",
    if (n >= 30000L) list(reciprocals = 30000*passes) else list(),
    list(deaths = 30000L, feasible_shape = n >= 30000L),
    c("event/tie shape and final death moments", if (n < 30000L) "requested death count exceeds rows; supply a feasible public shape"))
  out[[length(out)+1L]] <- base("cox-exact", extra = "actual risk-set/tie recurrence sizes and derivatives")
  for (size in c(5L, 100L)) {
    clusters <- ceiling(n/size)
    for (correlation in c("independence", "exchangeable", "ar1", "unstructured")) {
      out[[length(out)+1L]] <- base(paste0("gee-", correlation, "-size", size),
        if (owners==2L) list(sandwich_engine_products = 0,
          sandwich_ciphertext_products = ceiling(clusters/8192)*h) else list(),
        list(cluster_size = size, clusters = clusters, structure = "public cluster/wave layout",
          illustrative_slots = 8192L, actual_slots = "selected by the eventual degree-two profile",
          route = if(owners==2L) "unregistered cluster chain candidate" else "mixed-key chain unspecified"),
        c("full nonlinear estimating-equation graph", "degree-two release profile and check-lane composition",
          if(owners!=2L) "three-owner mixed-key product route",
          if(correlation %in% c("ar1","unstructured")) "private-structure alternative requires its separate Waksman graph"))
    }
    out[[length(out)+1L]] <- base(paste0("glmer-size", size),
      assumptions = list(group_size = size, groups = clusters, inner_steps = 20L, outer_steps = 20L),
      extra = c("group-release approval or secret-mode graph", "exp/log bounds"))
    out[[length(out)+1L]] <- base(paste0("glmmPQL-size", size),
      assumptions = list(group_size = size, groups = clusters, inner_steps = 20L, outer_steps = 20L),
      extra = "PQL group block/solve/log graph and sensitivity bounds")
  }
  for (classes in 3:4) out[[length(out)+1L]] <- base(paste0("multinom-", classes),
    assumptions = list(classes = classes), extra = if (classes == 3L) "certified two-dimensional basis" else "class graph")
  if (include_catalogue) for (family in c("gaussian", "poisson", "binomial", "negative-binomial",
    "ordinal", "ipw", "gaussian-lasso", "binomial-lasso", "poisson-lasso", "lasso-cv",
    "discrete-time-survival", "lmer", "gaussian-gee-independence", "gaussian-gee-exchangeable",
    "chisq", "fisher", "mantel-haenszel", "epi2x2", "standardisation", "inference", "predict")) {
    w <- base(family)
    w$backend <- "existing-core"
    w$version <- "snapshot-unpriced"
    w$missing <- c("complete cold fit on this snapshot at requested shape",
      "complete numerical certificate and guard where applicable", "complete process-tree memory/traffic accounting")
    out[[length(out)+1L]] <- w
  }
  out
}
