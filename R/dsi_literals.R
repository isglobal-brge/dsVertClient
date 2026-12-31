# DataSHIELD expressions must contain quoted/scalar literals. In particular,
# strict DSLite does not admit an arbitrary c() or list() call inside an
# aggregate expression. Encode public vector/list arguments explicitly.
#
# Opal's parser (datashield4j 3.0.0) lexes a quoted string only if it is one
# or more of the characters below; DSLite also takes "" and "/". Any other
# string, the empty one included, travels as an encoded literal.
.dsvert_opal_safe_string <- function(value) {
  grepl("\\A[A-Za-z0-9_.+;:,$-]+\\z", value, perl = TRUE, useBytes = TRUE)
}

.dsvert_literal_record <- function(value) {
  type <- typeof(value)
  if (!type %in% c("NULL", "logical", "integer", "double", "character", "list"))
    stop("Unsupported public argument type", call. = FALSE)
  values <- if (type == "list") lapply(value, .dsvert_literal_record) else unname(as.list(value))
  # JSON has no infinite or NaN number: they travel as these exact strings,
  # which the server reads back only for a double record. NA stays null.
  if (type == "double") {
    special <- which(is.infinite(value) | is.nan(value))
    values[special] <- as.list(ifelse(is.nan(value[special]), "NaN",
      ifelse(value[special] > 0, "Inf", "-Inf")))
  }
  list(type = type, values = values,
    names = if (is.null(names(value))) NULL else unname(as.list(names(value))))
}

# Seventeen significant digits carry every double exactly.
.dsvert_literal_payload <- function(value) {
  .dsvert_dsi_text_encode(as.character(jsonlite::toJSON(.dsvert_literal_record(value),
    auto_unbox = TRUE, null = "null", na = "null", digits = I(17))))
}

.dsvert_literal_expression <- function(value, assignment = FALSE) {
  if (is.null(value)) return(NULL)
  if (is.call(value)) {
    if (length(value) >= 2L) for (i in seq.int(2L, length(value))) {
      value[i] <- list(.dsvert_literal_expression(value[[i]], assignment = assignment))
    }
    return(value)
  }
  if (is.list(value) || (is.atomic(value) &&
      (length(value) != 1L || !is.null(names(value)))) ||
      (is.character(value) && length(value) == 1L && !is.na(value) &&
       !.dsvert_opal_safe_string(value))) {
    return(call(name = if (assignment) "dsvertLiteralAssignDS" else "dsvertLiteralDS",
      payload = .dsvert_literal_payload(value)))
  }
  value
}
