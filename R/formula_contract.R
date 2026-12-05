# Parse the deliberately narrow formula contract supported by the current
# vertical MPC design. Transformations and interactions require an explicit,
# disclosure-reviewed design-matrix protocol; treating their term labels as
# column names silently changes the requested model.
.dsvert_formula_identifier <- function(value) {
  is.character(value) && length(value) == 1L && !is.na(value) &&
    grepl("^[A-Za-z][A-Za-z0-9_.]{0,127}$", value)
}

.dsvert_formula_reference <- function(expression, qualified, what) {
  if (is.symbol(expression)) {
    column <- as.character(expression)
    if (.dsvert_formula_identifier(column)) {
      return(list(
        reference = column, server = NULL, column = column,
        qualified = FALSE))
    }
  }
  if (isTRUE(qualified) && is.call(expression) &&
      length(expression) == 3L && identical(expression[[1L]], quote(`$`)) &&
      is.symbol(expression[[2L]]) && is.symbol(expression[[3L]])) {
    server <- as.character(expression[[2L]])
    column <- as.character(expression[[3L]])
    if (.dsvert_formula_identifier(server) &&
        .dsvert_formula_identifier(column)) {
      return(list(
        reference = paste0(server, "$", column), server = server,
        column = column, qualified = TRUE))
    }
  }
  stop(
    what, " must be a plain column", if (isTRUE(qualified)) {
      " or an exact server$column reference"
    } else {
      ""
    },
    call. = FALSE)
}

.dsvert_plain_formula <- function(formula, qualified = FALSE) {
  if (!is.logical(qualified) || length(qualified) != 1L || is.na(qualified)) {
    stop("qualified must be one non-missing logical value", call. = FALSE)
  }
  if (is.character(formula)) {
    if (length(formula) != 1L || is.na(formula) || !nzchar(formula) ||
        nchar(formula, type = "bytes") > 10000L) {
      stop("formula must be one non-empty formula string", call. = FALSE)
    }
    formula <- tryCatch(
      stats::as.formula(formula, env = baseenv()),
      error = function(e) stop("Invalid formula syntax", call. = FALSE)
    )
  }
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("formula must be a two-sided formula", call. = FALSE)
  }
  response <- tryCatch(
    .dsvert_formula_reference(
      formula[[2L]], qualified = qualified, what = "The response"),
    error = function(error) stop(
      "The response must be one pre-existing numeric column; transformed ",
      "or multivariate responses are not supported", call. = FALSE))
  if ("." %in% all.names(formula[[3L]], functions = FALSE)) {
    stop(
      "Only additive pre-existing numeric columns are supported in formula; ",
      "the data-dependent '.' expansion is not available across servers.",
      call. = FALSE
    )
  }
  valid_qualified_ast <- function(expression) {
    if (!is.call(expression)) return(TRUE)
    if (identical(expression[[1L]], quote(`$`))) {
      return(!is.null(tryCatch(
        .dsvert_formula_reference(
          expression, qualified = TRUE, what = "A formula term"),
        error = function(error) NULL)))
    }
    arguments <- as.list(expression)[-1L]
    all(vapply(arguments, valid_qualified_ast, logical(1L)))
  }
  if (isTRUE(qualified) && !valid_qualified_ast(formula[[3L]])) {
    stop(
      "Only additive pre-existing numeric columns are supported in formula. ",
      "A qualified column must be written exactly as server$column.",
      call. = FALSE)
  }

  parsed_terms <- tryCatch(
    stats::terms(formula),
    error = function(e) stop("Invalid formula syntax", call. = FALSE)
  )
  labels <- attr(parsed_terms, "term.labels")
  orders <- attr(parsed_terms, "order")

  parse_reference <- function(label) {
    expr <- tryCatch(parse(text = label, keep.source = FALSE),
                     error = function(e) NULL)
    if (length(expr) != 1L) return(NULL)
    tryCatch(
      .dsvert_formula_reference(
        expr[[1L]], qualified = qualified, what = "A predictor"),
      error = function(error) NULL)
  }
  predictors <- lapply(labels, parse_reference)
  if (any(vapply(predictors, is.null, logical(1L))) ||
      any(orders != 1L)) {
    stop(
      "Only additive pre-existing numeric columns are supported in formula. ",
      "Pre-encode factors/transformations locally and precompute within-site ",
      "terms; cross-site interactions require a dedicated MPC protocol.",
      call. = FALSE
    )
  }

  list(
    formula = formula,
    response = response$reference,
    predictors = vapply(predictors, `[[`, character(1L), "reference"),
    intercept = identical(as.integer(attr(parsed_terms, "intercept")), 1L),
    references = c(list(response), predictors)
  )
}
