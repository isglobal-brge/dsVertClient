# Client defaults mirror dsBase for early feedback, not server authorization.
.dsvert_client_disclosure_settings <- function() {
  defaults <- c(nfilter.glm = 0.33, nfilter.tab = 3, nfilter.subset = 3)
  value <- lapply(names(defaults), function(name) {
    x <- getOption(name, getOption(paste0("default.", name), defaults[[name]]))
    # DataSHIELD profiles can supply numeric settings as strings, as in
    # dsBase's listDisclosureSettingsDS/as.numeric callers.
    if ((!is.numeric(x) && !is.character(x)) || length(x) != 1L) {
      stop("Invalid disclosure setting: ", name, call. = FALSE)
    }
    x <- suppressWarnings(as.numeric(x))
    if (!is.finite(x) ||
        (name == "nfilter.glm" && (x <= 0 || x >= 1)) ||
        (name == "nfilter.tab" && (x < 0 || x != floor(x))) ||
        (name == "nfilter.subset" && (x < 1 || x != floor(x)))) {
      stop("Invalid disclosure setting: ", name, call. = FALSE)
    }
    as.numeric(x)
  })
  stats::setNames(value, names(defaults))
}

#' Disclosure guard for low-dimensional aggregate matrix releases
#'
#' @param n_obs Number of observations contributing to the aggregate.
#' @param p Number of released variables.
#' @param what Human-readable aggregate name for error messages.
#' @return A list with the guard settings used.
#' @keywords internal
#' @noRd
.dsvert_guard_matrix_release <- function(n_obs, p, what = "aggregate matrix") {
  # An advisory client check only. Each custodian must independently enforce
  # its own settings on the final aligned design before any source sharing.
  settings <- .dsvert_client_disclosure_settings()
  if (!is.numeric(n_obs) || length(n_obs) != 1L || !is.finite(n_obs) ||
      n_obs < 0 || n_obs != floor(n_obs) || !is.numeric(p) ||
      length(p) != 1L || !is.finite(p) || p < 1 || p != floor(p)) {
    stop("Invalid model dimensions", call. = FALSE)
  }
  if (n_obs < settings$nfilter.subset) {
    stop("FAILED: disclosure risk, as the length of the subset to be created is less than nfilter.subset",
      call. = FALSE)
  }
  if (p > settings$nfilter.glm * n_obs) {
    stop("ERROR: Model has too many parameters, there is a possible risk of disclosure - please simplify model",
      call. = FALSE)
  }
  invisible(settings)
}

#' Disclosure guard for aggregate contingency-table releases
#'
#' @param counts Observed count matrix.
#' @param row_margins Optional row sums. If \code{NULL}, computed from
#'   \code{counts}.
#' @param col_margins Optional column sums. If \code{NULL}, computed from
#'   \code{counts}.
#' @param n Optional total count. If \code{NULL}, computed from counts.
#' @param what Human-readable aggregate name for error messages.
#' @return A list with guard metadata.
#' @keywords internal
#' @noRd
.dsvert_table_privacy_settings <- function() {
  list(min_cell_count = .dsvert_client_disclosure_settings()$nfilter.tab)
}

#' @keywords internal
#' @noRd
.dsvert_guard_table_release <- function(counts,
                                        row_margins = NULL,
                                        col_margins = NULL,
                                        n = NULL,
                                        what = "contingency table") {
  counts <- as.matrix(counts)
  storage.mode(counts) <- "numeric"
  if (any(!is.finite(counts)) || any(counts < 0)) {
    stop("invalid counts for ", what, " disclosure guard", call. = FALSE)
  }
  row_m <- if (is.null(row_margins)) rowSums(counts) else as.numeric(row_margins)
  col_m <- if (is.null(col_margins)) colSums(counts) else as.numeric(col_margins)
  total <- if (is.null(n)) sum(counts) else as.numeric(n)
  if (any(!is.finite(row_m)) || any(row_m < 0) ||
      any(!is.finite(col_m)) || any(col_m < 0) ||
      !is.finite(total) || total < 0) {
    stop("invalid margins for ", what, " disclosure guard", call. = FALSE)
  }

  settings <- .dsvert_table_privacy_settings()
  privacy_min <- settings$min_cell_count
  min_positive <- function(x) {
    x <- x[x > 0]
    if (length(x) == 0L) Inf else min(x)
  }
  guard <- list(
    min_cell_count = as.integer(privacy_min),
    min_positive_cell = min_positive(counts),
    min_positive_row_margin = min_positive(row_m),
    min_positive_col_margin = min_positive(col_m),
    n = total)

  if (privacy_min > 0L) {
    small_cell <- any(counts > 0 & counts < privacy_min)
    small_margin <- any(row_m > 0 & row_m < privacy_min) ||
      any(col_m > 0 & col_m < privacy_min) ||
      (total > 0 && total < privacy_min)
    if (small_cell || small_margin) {
      stop("ERROR: table has a category less than filter threshold for table cell size",
        call. = FALSE)
    }
  }
  guard
}
