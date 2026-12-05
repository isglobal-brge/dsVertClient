# DataSHIELD expressions must contain quoted/scalar literals. In particular,
# strict DSLite does not admit an arbitrary c() or list() call inside an
# aggregate expression. Encode public vector/list arguments explicitly.
.dsvert_literal_record <- function(value) {
  type <- typeof(value)
  if (!type %in% c("NULL", "logical", "integer", "double", "character", "list"))
    stop("Unsupported public argument type", call. = FALSE)
  list(type = type,
    values = if (type == "list") lapply(value, .dsvert_literal_record) else unname(as.list(value)),
    names = if (is.null(names(value))) NULL else unname(as.list(names(value))))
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
      (length(value) != 1L || !is.null(names(value))))) {
    encoded <- as.character(jsonlite::toJSON(.dsvert_literal_record(value),
      auto_unbox = TRUE, null = "null", na = "null", digits = NA))
    return(call(name = if (assignment) "dsvertLiteralAssignDS" else "dsvertLiteralDS", payload = .dsvert_dsi_text_encode(encoded)))
  }
  value
}
