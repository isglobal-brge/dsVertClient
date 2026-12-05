.collect_character_literals <- function(node) {
  if (missing(node)) return(character())
  values <- if (is.character(node)) node else character()
  if (is.call(node) || is.expression(node) || is.pairlist(node) ||
      is.list(node)) {
    values <- c(values, unlist(
      lapply(as.list(node), .collect_character_literals),
      use.names = FALSE
    ))
  }
  values
}

.collect_remote_constructions <- function(node, result = NULL) {
  if (is.null(result)) {
    result <- list(literal = character(), as_name = character(),
                   dynamic = character())
  }
  if (missing(node)) return(result)

  if (is.call(node)) {
    head <- as.character(node[[1L]])
    head <- head[[length(head)]]
    if (identical(head, "call")) {
      args <- as.list(node)[-1L]
      name_index <- which(names(args) == "name")
      if (length(name_index)) {
        value <- args[[name_index[[1L]]]]
        if (is.character(value) && length(value) == 1L) {
          result$literal <- c(result$literal, value)
        } else if (is.symbol(value)) {
          result$dynamic <- c(result$dynamic, as.character(value))
        } else {
          result$dynamic <- c(
            result$dynamic, paste(deparse(value), collapse = " "))
        }
      }
    }
    if (identical(head, "as.name") && length(node) == 2L &&
        is.character(node[[2L]]) && length(node[[2L]]) == 1L &&
        grepl("^[A-Za-z][A-Za-z0-9.]*DS$", node[[2L]])) {
      result$as_name <- c(result$as_name, node[[2L]])
    }
  }

  if (is.call(node) || is.expression(node) || is.pairlist(node) ||
      is.list(node)) {
    for (child in as.list(node)) {
      result <- .collect_remote_constructions(child, result)
    }
  }
  result
}

.companion_description <- function() {
  configured_root <- Sys.getenv("DSVERT_SERVER_SOURCE", unset = "")
  configured <- if (nzchar(configured_root)) {
    file.path(normalizePath(configured_root, mustWork = FALSE), "DESCRIPTION")
  } else {
    ""
  }
  if (file.exists(configured)) return(configured)

  source_tree <- testthat::test_path("..", "..", "..", "dsVert",
                                     "DESCRIPTION")
  if (file.exists(source_tree)) return(source_tree)

  installed <- system.file("DESCRIPTION", package = "dsVert")
  if (nzchar(installed) && file.exists(installed)) return(installed)
  testthat::skip("the companion dsVert DESCRIPTION is unavailable")
}

.client_source_nodes <- function() {
  r_dir <- testthat::test_path("..", "..", "R")
  sources <- if (dir.exists(r_dir)) {
    list.files(r_dir, pattern = "[.]R$", full.names = TRUE)
  } else {
    character()
  }
  if (length(sources)) return(lapply(sources, parse))

  namespace <- asNamespace("dsVertClient")
  function_names <- lsf.str(envir = namespace, all = TRUE)
  lapply(function_names, function(name) {
    fun <- get(name, envir = namespace, inherits = FALSE)
    list(formals(fun), body(fun))
  })
}

.client_server_method_literals <- function() {
  unique(unlist(lapply(.client_source_nodes(), .collect_character_literals),
                use.names = FALSE))
}

.client_remote_constructions <- function() {
  parts <- lapply(.client_source_nodes(), .collect_remote_constructions)
  list(
    literal = sort(unique(unlist(lapply(parts, `[[`, "literal"),
                                 use.names = FALSE))),
    as_name = sort(unique(unlist(lapply(parts, `[[`, "as_name"),
                                 use.names = FALSE))),
    dynamic = sort(unique(unlist(lapply(parts, `[[`, "dynamic"),
                                 use.names = FALSE)))
  )
}


test_that("the client constructs only registered literal remote endpoints", {
  desc <- read.dcf(.companion_description())
  allowed <- trimws(strsplit(paste(desc[1L, c("AggregateMethods", "AssignMethods")], collapse = ","), ",", fixed = TRUE)[[1L]])
  calls <- .client_remote_constructions()
  endpoints <- unique(c(calls$literal, calls$as_name))
  endpoints <- endpoints[grepl("DS$", endpoints)]
  expect_true(all(endpoints %in% allowed), info = paste(setdiff(endpoints, allowed), collapse = ", "))
})

test_that("retired redundant triple-consume endpoints have no client caller", {
  literals <- .client_server_method_literals()

  expect_false(any(c(
    "k2BeaverVecmulConsumeTripleDS",
    "k2StoreGradTripleDS"
  ) %in% literals))
})
