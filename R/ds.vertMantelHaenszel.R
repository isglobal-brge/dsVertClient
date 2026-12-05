.dsvert_mh_cell_roles <- function() {
  c(
    "exposed_event", "exposed_nonevent",
    "unexposed_event", "unexposed_nonevent")
}

.dsvert_mh_validate_counts <- function(x, whole_number, what) {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x < 0)) {
    stop(what, " must contain finite non-negative counts", call. = FALSE)
  }
  if (isTRUE(whole_number) &&
      any(abs(x - round(x)) > sqrt(.Machine$double.eps))) {
    stop(what, " must contain whole-number aggregate counts", call. = FALSE)
  }
  invisible(x)
}

.dsvert_mh_dimension_index <- function(value, labels, what) {
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    if (is.null(labels) || !value %in% labels) {
      stop("Unknown ", what, " level: '", value, "'", call. = FALSE)
    }
    return(match(value, labels))
  }
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value != floor(value) || !value %in% 1:2) {
    stop(what, " must identify one row/column by name or index",
         call. = FALSE)
  }
  as.integer(value)
}

.dsvert_mh_cell_map <- function(table, cell_map = NULL) {
  roles <- .dsvert_mh_cell_roles()
  if (!is.matrix(table) || ncol(table) != 4L) {
    stop("A strata-by-cells input must have exactly four columns",
         call. = FALSE)
  }
  labels <- colnames(table)
  if (is.null(cell_map)) {
    if (is.null(labels) || anyNA(labels) || any(!nzchar(labels)) ||
        anyDuplicated(labels) || !setequal(labels, roles)) {
      stop(
        "cell_map is required unless columns use the four canonical cell names",
        call. = FALSE)
    }
    indices <- match(roles, labels)
  } else {
    if (!is.atomic(cell_map) || length(cell_map) != 4L ||
        is.null(names(cell_map)) || anyNA(names(cell_map)) ||
        anyDuplicated(names(cell_map)) || !setequal(names(cell_map), roles)) {
      stop("cell_map must name each canonical 2-by-2 cell exactly once",
           call. = FALSE)
    }
    cell_map <- cell_map[roles]
    if (is.character(cell_map)) {
      if (is.null(labels) || anyNA(cell_map) || any(!nzchar(cell_map)) ||
          anyDuplicated(cell_map) || any(!cell_map %in% labels)) {
        stop("character cell_map values must be distinct table column names",
             call. = FALSE)
      }
      indices <- match(cell_map, labels)
    } else if (is.numeric(cell_map)) {
      if (anyNA(cell_map) || any(!is.finite(cell_map)) ||
          any(cell_map != floor(cell_map)) ||
          any(!cell_map %in% seq_len(ncol(table))) ||
          anyDuplicated(cell_map)) {
        stop("numeric cell_map values must be distinct column indices",
             call. = FALSE)
      }
      indices <- as.integer(cell_map)
    } else {
      stop("cell_map values must be all column names or all column indices",
           call. = FALSE)
    }
  }
  names(indices) <- roles
  indices
}

.dsvert_mh_strata_labels <- function(labels, strata) {
  if (is.null(labels)) return(paste0("stratum_", seq_len(strata)))
  if (!is.character(labels) || length(labels) != strata || anyNA(labels) ||
      any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("stratum labels must be unique non-empty public names",
         call. = FALSE)
  }
  labels
}

.dsvert_mh_matrix_cells <- function(table, cell_map = NULL,
                                    whole_number = FALSE) {
  table <- as.matrix(table)
  .dsvert_mh_validate_counts(
    table, whole_number, "The strata-by-cells table")
  indices <- .dsvert_mh_cell_map(table, cell_map)
  strata <- .dsvert_mh_strata_labels(rownames(table), nrow(table))
  cells <- table[, indices, drop = FALSE]
  storage.mode(cells) <- "double"
  colnames(cells) <- .dsvert_mh_cell_roles()
  rownames(cells) <- strata
  list(
    cells = cells,
    strata = strata,
    cell_map = stats::setNames(
      if (is.null(colnames(table))) indices else colnames(table)[indices],
      .dsvert_mh_cell_roles()),
    cell_indices = indices,
    layout = "rows=strata; columns=publicly mapped 2-by-2 cells")
}

.dsvert_mh_array_cells <- function(table, exposed, event,
                                   whole_number = TRUE) {
  if (!is.array(table) || length(dim(table)) != 3L ||
      !identical(as.integer(dim(table)[1:2]), c(2L, 2L)) ||
      dim(table)[3L] < 1L) {
    stop("x must be a 2-by-2-by-K array or a K-by-4 matrix",
         call. = FALSE)
  }
  .dsvert_mh_validate_counts(table, whole_number, "x")
  labels <- dimnames(table)
  row_labels <- if (is.null(labels)) NULL else labels[[1L]]
  col_labels <- if (is.null(labels)) NULL else labels[[2L]]
  stratum_labels <- if (is.null(labels)) NULL else labels[[3L]]
  exposed_index <- .dsvert_mh_dimension_index(
    exposed, row_labels, "exposed")
  event_index <- .dsvert_mh_dimension_index(event, col_labels, "event")
  unexposed_index <- setdiff(1:2, exposed_index)
  nonevent_index <- setdiff(1:2, event_index)
  strata <- .dsvert_mh_strata_labels(stratum_labels, dim(table)[3L])
  cells <- cbind(
    exposed_event = as.numeric(table[exposed_index, event_index, ]),
    exposed_nonevent = as.numeric(
      table[exposed_index, nonevent_index, ]),
    unexposed_event = as.numeric(
      table[unexposed_index, event_index, ]),
    unexposed_nonevent = as.numeric(
      table[unexposed_index, nonevent_index, ]))
  rownames(cells) <- strata
  list(
    cells = cells,
    strata = strata,
    cell_map = stats::setNames(.dsvert_mh_cell_roles(),
                               .dsvert_mh_cell_roles()),
    cell_indices = NULL,
    layout = "dimensions=exposure,outcome,stratum",
    exposed = list(
      index = exposed_index,
      level = if (is.null(row_labels)) exposed_index else
        row_labels[[exposed_index]]),
    event = list(
      index = event_index,
      level = if (is.null(col_labels)) event_index else
        col_labels[[event_index]]))
}

.dsvert_mh_point <- function(cells) {
  roles <- .dsvert_mh_cell_roles()
  if (!is.matrix(cells) || nrow(cells) < 1L || ncol(cells) != 4L ||
      is.null(colnames(cells)) || !identical(colnames(cells), roles)) {
    stop("The oriented Mantel-Haenszel cells are invalid", call. = FALSE)
  }
  .dsvert_mh_validate_counts(cells, FALSE, "The oriented cells")
  a <- cells[, "exposed_event"]
  b <- cells[, "exposed_nonevent"]
  c0 <- cells[, "unexposed_event"]
  d <- cells[, "unexposed_nonevent"]
  totals <- a + b + c0 + d
  if (any(!is.finite(totals))) {
    stop("The stratum totals are not numerically representable",
         call. = FALSE)
  }
  diagonal_terms <- ifelse(totals > 0, (a / totals) * d, 0)
  off_diagonal_terms <- ifelse(totals > 0, (b / totals) * c0, 0)
  diagonal <- sum(diagonal_terms)
  off_diagonal <- sum(off_diagonal_terms)
  if (!is.finite(diagonal) || !is.finite(off_diagonal)) {
    stop("The Mantel-Haenszel sums are not numerically representable",
         call. = FALSE)
  }
  if (off_diagonal > 0) {
    estimate <- diagonal / off_diagonal
    estimate_type <- if (estimate == 0) "zero" else "finite"
  } else if (diagonal > 0) {
    estimate <- Inf
    estimate_type <- "infinite"
  } else {
    estimate <- NA_real_
    estimate_type <- "non_estimable"
  }
  list(
    estimate = estimate,
    estimate_type = estimate_type,
    diagonal_sum = diagonal,
    off_diagonal_sum = off_diagonal,
    diagonal_terms = diagonal_terms,
    off_diagonal_terms = off_diagonal_terms,
    stratum_totals = totals)
}

.dsvert_mh_oriented_array <- function(cells) {
  strata <- rownames(cells)
  out <- array(
    0, dim = c(2L, 2L, nrow(cells)),
    dimnames = list(
      exposure = c("exposed", "unexposed"),
      outcome = c("event", "no_event"),
      stratum = strata))
  out[1L, 1L, ] <- cells[, "exposed_event"]
  out[1L, 2L, ] <- cells[, "exposed_nonevent"]
  out[2L, 1L, ] <- cells[, "unexposed_event"]
  out[2L, 2L, ] <- cells[, "unexposed_nonevent"]
  out
}

.dsvert_mh_classical_inference <- function(cells, level, correct) {
  unavailable <- function(status, reason) {
    list(
      status = status,
      reason = reason,
      statistic = NA_real_, degrees_of_freedom = NA_real_,
      p_value = NA_real_, confidence_interval = c(
        lower = NA_real_, upper = NA_real_),
      level = level, continuity_correction = correct,
      reference = "stats::mantelhaen.test(exact = FALSE)")
  }
  if (nrow(cells) < 2L) {
    return(unavailable(
      "not_available_single_stratum",
      "Classical Mantel-Haenszel inference requires at least two strata."))
  }
  totals <- rowSums(cells)
  if (any(totals <= 1)) {
    return(unavailable(
      "not_available_small_stratum",
      "Every stratum must contain at least two observations."))
  }
  warnings <- character(0)
  fit <- tryCatch(
    withCallingHandlers(
      stats::mantelhaen.test(
        .dsvert_mh_oriented_array(cells), correct = correct,
        exact = FALSE, conf.level = level),
      warning = function(condition) {
        warnings <<- c(warnings, conditionMessage(condition))
        invokeRestart("muffleWarning")
      }),
    error = function(condition) condition)
  if (inherits(fit, "error")) {
    return(unavailable(
      "not_available_degenerate_table", conditionMessage(fit)))
  }
  interval <- unname(fit$conf.int[1:2])
  names(interval) <- c("lower", "upper")
  list(
    status = if (length(warnings)) "available_with_warning" else "available",
    reason = if (length(warnings)) paste(unique(warnings), collapse = "; ")
      else "",
    statistic = unname(fit$statistic),
    degrees_of_freedom = unname(fit$parameter),
    p_value = unname(fit$p.value),
    confidence_interval = interval,
    level = level,
    continuity_correction = correct,
    reference = "stats::mantelhaen.test(exact = FALSE)")
}

#' Common Mantel-Haenszel odds ratio from authorised stratified tables
#'
#' Purely post-processes an already disclosure-authorised set of stratified
#' 2-by-2 aggregate tables. A three-dimensional input uses dimensions
#' exposure by outcome by stratum. A matrix uses rows as strata and four
#' columns mapped to the canonical cell roles. Bare arrays and matrices cannot
#' carry independently verifiable DataSHIELD provenance; supplying them is an
#' explicit caller attestation that the aggregates were authorised upstream.
#'
#' @param x A 2-by-2-by-K count array, a K-by-4 count matrix, or a checked
#'   object containing one of these in `observed`. A single 2-by-2 matrix is
#'   accepted as one descriptive stratum.
#' @param exposed,event For array inputs, the exposed row and event column by
#'   name or index. Ignored for a K-by-4 input.
#' @param cell_map For a K-by-4 matrix, a named character or numeric vector
#'   mapping `exposed_event`, `exposed_nonevent`, `unexposed_event`, and
#'   `unexposed_nonevent` to distinct columns. It may be omitted only when the
#'   four columns already use those exact canonical names.
#' @param level Confidence level for the asymptotic classical interval.
#' @param correct Logical; use the continuity correction in the classical
#'   Mantel-Haenszel test.
#'
#' @return A `ds.vertMantelHaenszel` object containing the descriptive common
#'   odds ratio and its explicit finite/zero/infinite/non-estimable type. When
#'   the authorised aggregate satisfies the classical test requirements, the
#'   result also contains the `stats::mantelhaen.test(exact = FALSE)` statistic,
#'   p-value and asymptotic confidence interval. No server call is made.
#'
#' @details Classical inference is conditional on the caller-provided table,
#'   independent observational units, a scientifically valid common-odds-ratio
#'   model and valid public strata. It is not a privacy guarantee and cannot
#'   repair selection, sparse-stratum, heterogeneity or provenance problems.
#' @export
ds.vertMantelHaenszel <- function(
    x, exposed = 2L, event = 2L, cell_map = NULL, level = 0.95,
    correct = TRUE) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      !is.finite(level) || level <= 0 || level >= 1) {
    stop("level must be one finite number in (0, 1)", call. = FALSE)
  }
  if (!is.logical(correct) || length(correct) != 1L || is.na(correct)) {
    stop("correct must be TRUE or FALSE", call. = FALSE)
  }
  is_checked_object <- is.list(x) && !is.null(x$observed)
  disclosure_guard <- if (is_checked_object) x$disclosure_guard else NULL
  if (!is.null(disclosure_guard$passed) &&
      identical(disclosure_guard$passed, FALSE)) {
    stop("The input tables did not pass their disclosure guard",
         call. = FALSE)
  }
  table <- if (is_checked_object) x$observed else x
  if (is.matrix(table) && identical(dim(table), c(2L, 2L))) {
    if (!is.null(cell_map)) {
      stop("cell_map is not used for a single 2-by-2 matrix",
           call. = FALSE)
    }
    table_names <- dimnames(table)
    if (is.null(table_names)) table_names <- list(NULL, NULL)
    single <- array(
      table, dim = c(2L, 2L, 1L),
      dimnames = list(
        table_names[[1L]], table_names[[2L]], "stratum_1"))
    prepared <- .dsvert_mh_array_cells(single, exposed, event, TRUE)
  } else if (is.array(table) && length(dim(table)) == 3L) {
    if (!is.null(cell_map)) {
      stop("cell_map is used only for a K-by-4 matrix", call. = FALSE)
    }
    prepared <- .dsvert_mh_array_cells(table, exposed, event, TRUE)
  } else if (is.matrix(table)) {
    prepared <- .dsvert_mh_matrix_cells(table, cell_map, TRUE)
  } else {
    stop("x must be a 2-by-2-by-K array or a K-by-4 matrix",
         call. = FALSE)
  }
  point <- .dsvert_mh_point(prepared$cells)
  classical <- .dsvert_mh_classical_inference(
    prepared$cells, level, correct)
  estimate_ci <- classical$confidence_interval
  result <- list(
    status = if (point$estimate_type == "non_estimable") {
      "non_estimable"
    } else if (point$estimate_type %in% c("zero", "infinite")) {
      "boundary"
    } else {
      "ok"
    },
    common_odds_ratio = list(
      estimate = point$estimate,
      estimate_type = point$estimate_type,
      lower = estimate_ci[["lower"]],
      upper = estimate_ci[["upper"]]),
    mantel_haenszel_test = classical,
    oriented_tables = .dsvert_mh_oriented_array(prepared$cells),
    orientation = prepared[intersect(
      c("layout", "cell_map", "strata", "exposed", "event"),
      names(prepared))],
    stratum_components = data.frame(
      stratum = prepared$strata,
      total = point$stratum_totals,
      diagonal_over_total = point$diagonal_terms,
      off_diagonal_over_total = point$off_diagonal_terms,
      stringsAsFactors = FALSE),
    input_provenance = if (is_checked_object) {
      "disclosure_checked_authorized_aggregate"
    } else {
      "caller_attested_authorized_aggregate"
    },
    disclosure_guard = disclosure_guard,
    inferential_scope = paste(
      "Classical sampling inference is conditional on the already-authorized",
      "aggregate and the stated model assumptions"),
    additional_server_calls = 0L,
    method_status = "promoted")
  class(result) <- c("ds.vertMantelHaenszel", "list")
  result
}

#' @export
print.ds.vertMantelHaenszel <- function(x, ...) {
  cat("dsVert Mantel-Haenszel post-processing:", x$status, "\n")
  cat("common odds ratio:",
      format(x$common_odds_ratio$estimate),
      "(", x$common_odds_ratio$estimate_type, ")\n")
  if (grepl("^available", x$mantel_haenszel_test$status)) {
    cat("classical p-value:",
        format(x$mantel_haenszel_test$p_value), "\n")
  } else {
    cat("classical inference:", x$mantel_haenszel_test$status, "\n")
  }
  invisible(x)
}
