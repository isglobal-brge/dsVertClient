#' @keywords internal
.mpc_session_id <- function() {
  hex <- sample(c(0:9, letters[1:6]), 32, replace = TRUE)
  hex[13] <- "4"; hex[17] <- sample(c("8","9","a","b"), 1)
  paste0(paste(hex[1:8], collapse = ""),  "-",
         paste(hex[9:12], collapse = ""), "-",
         paste(hex[13:16], collapse = ""), "-",
         paste(hex[17:20], collapse = ""), "-",
         paste(hex[21:32], collapse = ""))
}
