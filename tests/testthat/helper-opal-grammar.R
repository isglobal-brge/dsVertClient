# The DataSHIELD expression lexer Opal 6.3 uses (obiba/datashield4j 3.0.0,
# ds4j-r/src/main/jjtree/datashield-v2.jjt) transcribed to one regular
# expression, and Opal's lookup of every called function among the profile's
# registered methods. .dsvert_opal_refusal() returns NULL for text Opal takes,
# otherwise what it would refuse. A quoted string needs one or more of
# [0-9A-Za-z_.+;:,$-]; DSLite also lexes "" and "/".
.DSVERT_OPAL_METHODS <- c(
  "dsvertContingencyDS", "vertKeyDS", "vertTrustedDS", "vertHelloDS",
  "vertBindDS", "vertConfirmDS", "vertCloseDS", "vertAlignDS",
  "vertStatusDS", "vertModelDS", "dsvertColNamesDS", "dsvertLocalMomentsDS",
  "dsvertHistogramDS", "dsvertLiteralDS", "vertAlignedDS", "vertImputedDS")

.DSVERT_OPAL_TOKEN <- paste0(
  "\\G(?:[ \t\r\n]+",
  "|(?:[0-9]+L?(?:\\.[0-9]+L?)?|\\.[0-9]+L?)(?:[eE][-+]?[0-9]+)?",
  "|[A-Za-z]+[0-9A-Za-z_$.]*",
  "|'[0-9A-Za-z_.+;:,$-]+'|\"[0-9A-Za-z_.+;:,$-]+\"",
  "|%\\*%|%in%|[-!=/:*^,+()~;])")

.dsvert_opal_refusal <- function(text, methods = .DSVERT_OPAL_METHODS) {
  if (is.language(text)) {
    # DSOpal sends a call as paste(deparse(expr), collapse = "\n").
    text <- paste(deparse(text), collapse = "\n")
  }
  if (!is.character(text) || length(text) != 1L || is.na(text) || !nzchar(text))
    return("not one expression")
  match <- gregexpr(.DSVERT_OPAL_TOKEN, text, perl = TRUE)[[1L]]
  sizes <- attr(match, "match.length")
  if (match[[1L]] != 1L) {
    return(sprintf("lexical error at 1: %s", substr(text, 1L, 20L)))
  }
  ends <- match + sizes - 1L
  covered <- max(ends)
  if (covered < nchar(text)) {
    return(sprintf("lexical error at %d: %s", covered + 1L,
                   substr(text, covered + 1L, covered + 20L)))
  }
  tokens <- substring(text, match, ends)
  tokens <- tokens[!grepl("^[ \t\r\n]+$", tokens)]
  called <- tokens[c(tokens[-1L] == "(", FALSE) &
                     grepl("^[A-Za-z]", tokens)]
  unknown <- setdiff(called, methods)
  if (length(unknown)) {
    return(paste("no such DataSHIELD method:", paste(unknown, collapse = ", ")))
  }
  NULL
}

# The server's public literal decoder, for tests that do not load dsVert.
.dsvert_test_literal_value <- function(payload) {
  decode <- function(record) {
    if (record$type == "NULL") return(NULL)
    if (record$type == "list") {
      value <- lapply(record$values, decode)
    } else {
      value <- vector(record$type, length(record$values))
      for (i in seq_along(record$values)) {
        item <- record$values[[i]]
        value[i] <- if (is.null(item)) NA else
          if (record$type == "double" && is.character(item))
            c("Inf" = Inf, "-Inf" = -Inf, "NaN" = NaN)[[item]] else item
      }
      if (record$type == "integer") storage.mode(value) <- "integer"
    }
    if (!is.null(record$names)) names(value) <- unlist(record$names)
    value
  }
  text <- .dsvert_dsi_text_decode(payload, maximum_bytes = 512L * 1024L)
  decode(jsonlite::fromJSON(text, simplifyVector = FALSE))
}

# Arguments as the server receives them: an encoded literal is decoded and
# a negative number (a call to unary minus) evaluated.
.dsvert_test_received_arguments <- function(expr) {
  if (is.character(expr)) expr <- parse(text = expr)[[1L]]
  args <- as.list(expr)[-1L]
  lapply(args, function(arg) {
    if (is.call(arg) && identical(arg[[1L]], as.name("dsvertLiteralDS"))) {
      return(.dsvert_test_literal_value(arg$payload))
    }
    eval(arg, baseenv())
  })
}
