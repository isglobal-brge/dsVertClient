test_that("share information matches canonical GLM algebra and restores working state", {
  X <- cbind(1, c(-.4, -.1, .2, .5), c(.3, -.2, .1, -.4))
  beta <- c(.2, -.3); intercept <- .1
  y <- c(0, 1, 0, 1); prior <- c(1, 2, 1, 3)
  for (family in c("gaussian", "binomial", "poisson")) {
    for (weighted in c(FALSE, TRUE)) {
      state <- new.env(parent = emptyenv())
      state$k2_y_share_fp <- y
      state$secure_mu_share <- as.numeric(X %*% c(intercept, beta))
      state$k2_weights_share_fp <- prior
      mu <- switch(family, gaussian = state$secure_mu_share,
        binomial = plogis(state$secure_mu_share), poisson = exp(state$secure_mu_share))
      local_mocked_bindings(
        .nb_fullreg_nd_affine_key = function(a_key = NULL, b_key = NULL,
            sign_a = 0L, sign_b = 0L, output_key, public_const = NULL, ...) {
          a <- if (is.null(a_key)) rep(0, nrow(X)) else state[[a_key]]
          b <- if (is.null(b_key)) rep(0, nrow(X)) else state[[b_key]]
          state[[output_key]] <- sign_a * a + sign_b * b +
            if (is.null(public_const)) 0 else public_const
        },
        .ring127_vecmul = function(x_key, y_key, output_key, ...) {
          state[[output_key]] <- state[[x_key]] * state[[y_key]]
        },
        .glm_share_link = function(...) state$secure_mu_share <- mu,
        .nb_fullreg_nd_gradient_from_residual = function(residual_key, ...) {
          expect_equal(state$k2_y_share_fp, rep(0, nrow(X)))
          state$secure_mu_share <- state[[residual_key]]
          drop(crossprod(X, state[[residual_key]]))
        })
      aggregate <- function(conns, expr) {
        if (is.call(expr) && identical(as.character(expr[[1L]]), "k2BeaverExtractColumnDS"))
          state[[expr$output_key]] <- X[, expr$col_index + 1L]
        invisible(NULL)
      }
      got <- .dsvert_glm_information(family, beta, intercept, 1L,
        nrow(X), ncol(X) - 1L, weighted, list(A = 1, B = 2),
        c("A", "B"), c("A", "B"), "A", "B", list(), "unit",
        aggregate, function(...) stop("No raw row transfer expected"))
      w <- switch(family, gaussian = rep(1, nrow(X)), binomial = mu * (1 - mu), poisson = mu)
      if (weighted) w <- w * prior
      expect_equal(got, unname(crossprod(X, w * X)), tolerance = 1e-12)
      expect_equal(state$k2_y_share_fp, y)
      expect_equal(state$secure_mu_share, mu)
    }
  }
})
