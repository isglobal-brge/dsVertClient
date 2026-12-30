#' Internal Ring127 Chebyshev-Horner + Beaver-vecmul helpers reusable
#' across joint-Newton orchestrations (Multinom, Ordinal). Mirror of
#' \code{.exp127_round} / \code{.run_beaver_vecmul_ring127} from
#' \code{ds.vertCox.R} but parameterised on \code{input_key} /
#' \code{output_key} so callers can maintain K-1 parallel share slots.
#'
#' @keywords internal
#' @noRd

# Standard base64 -> base64url (Opal/Rock DSL parser chokes on `=`, `+`, `/`
# inside double-quoted string literals -- documented in
# dsVert/R/mpcUtils.R:175 alongside the inverse `.base64url_to_base64`
# helper). Mirror of the local closure used inside ds.vertCox.R line 231;
# extracted here so joint-Newton orchestrations share the canonical form.
.to_b64url <- function(x) {
  if (is.null(x) || !nzchar(x)) return(x)
  chartr("+/", "-_", sub("=+$", "", x, perl = TRUE))
}

