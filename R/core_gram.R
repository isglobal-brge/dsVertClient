# Aggregate-only numerical layer for the next core. These functions accept
# already released moments, never rows or connections. They do not authorize a
# release. The protected federation producer performs admission and supplies
# these moments only after complete cross-sum verification.

.vert_moments <- function(n, mass, center, scatter) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 ||
      n != floor(n) || !is.numeric(mass) || length(mass) != 1L ||
      !is.finite(mass) || mass <= 0 || !is.numeric(center) ||
      !length(center) || any(!is.finite(center)) || is.null(names(center)) ||
      anyNA(names(center)) || any(!nzchar(names(center))) ||
      anyDuplicated(names(center)) || !is.matrix(scatter) ||
      !is.numeric(scatter) || any(!is.finite(scatter)) ||
      !identical(dim(scatter), rep(length(center), 2L)) ||
      !identical(dimnames(scatter), list(names(center), names(center)))) {
    stop("Invalid aggregate moments", call. = FALSE)
  }
  # Test symmetry/PSD after diagonal scaling so units do not hide a bad block.
  if (any(diag(scatter) < 0)) stop("Negative aggregate variance", call. = FALSE)
  scale <- sqrt(diag(scatter))
  zero <- scale == 0
  if (any(scatter[zero, , drop = FALSE] != 0) ||
      any(scatter[, zero, drop = FALSE] != 0)) {
    stop("Inconsistent constant-column moments", call. = FALSE)
  }
  scale[zero] <- 1
  normalized <- scatter / outer(scale, scale)
  tolerance <- 100 * .Machine$double.eps * length(center)
  if (max(abs(normalized - t(normalized))) > tolerance) {
    stop("Asymmetric aggregate moments", call. = FALSE)
  }
  scatter <- scatter / 2 + t(scatter) / 2
  normalized <- (normalized + t(normalized)) / 2
  if (min(eigen(normalized, symmetric = TRUE, only.values = TRUE)$values) <
      -tolerance) stop("Indefinite aggregate moments", call. = FALSE)
  structure(list(n = n, mass = mass, center = center, scatter = scatter),
            class = "vert_moments")
}

.vert_columns <- function(moments, variables) {
  if (!inherits(moments, "vert_moments") || !is.character(variables) ||
      anyNA(variables) || anyDuplicated(variables) ||
      any(!variables %in% names(moments$center))) {
    stop("Select distinct columns from the released moments", call. = FALSE)
  }
  match(variables, names(moments$center))
}

.vert_equations <- function(moments, response, predictors, intercept) {
  if (length(response) != 1L || response %in% predictors ||
      !is.logical(intercept) || length(intercept) != 1L || is.na(intercept)) {
    stop("Invalid aggregate regression specification", call. = FALSE)
  }
  .vert_columns(moments, c(response, predictors))
  g <- moments$scatter[predictors, predictors, drop = FALSE]
  z <- moments$scatter[predictors, response]
  if (!intercept) {
    g <- g + moments$mass * outer(moments$center[predictors],
                                  moments$center[predictors])
    z <- z + moments$mass * moments$center[predictors] * moments$center[response]
  }
  list(g = g, z = z)
}

.vert_inverse <- function(g) {
  if (!length(g)) return(g)
  scale <- sqrt(diag(g))
  if (any(!is.finite(g)) || any(!is.finite(scale)) || any(scale <= 0)) {
    stop("The selected aggregate design is singular", call. = FALSE)
  }
  normalized <- g / outer(scale, scale)
  factor <- tryCatch(chol(normalized), error = function(e) NULL)
  if (is.null(factor) || rcond(normalized) <= nrow(g) * .Machine$double.eps) {
    stop("The selected aggregate design is singular", call. = FALSE)
  }
  inverse <- chol2inv(factor) / outer(scale, scale)
  if (any(!is.finite(inverse))) {
    stop("The aggregate covariance exceeds numerical precision", call. = FALSE)
  }
  dimnames(inverse) <- dimnames(g)
  inverse
}

.vert_rss <- function(moments, response, predictors, slopes, intercept) {
  # Centered moments avoid subtracting the squared response mean from y'y.
  syy <- moments$scatter[response, response]
  linear <- 2 * sum(slopes * moments$scatter[predictors, response])
  quadratic <- drop(crossprod(slopes,
    moments$scatter[predictors, predictors, drop = FALSE] %*% slopes))
  shift <- moments$center[response] - intercept -
    sum(moments$center[predictors] * slopes)
  rss <- syy - linear + quadratic + moments$mass * shift^2
  tolerance <- 100 * .Machine$double.eps *
    (abs(syy) + abs(linear) + abs(quadratic) + moments$mass * shift^2)
  if (!is.finite(rss) || rss < -tolerance) {
    stop("Inconsistent residual sum of squares", call. = FALSE)
  }
  max(0, rss)
}

.vert_gaussian <- function(moments, response, predictors, intercept = TRUE) {
  equations <- .vert_equations(moments, response, predictors, intercept)
  inverse <- .vert_inverse(equations$g)
  slopes <- drop(inverse %*% equations$z)
  names(slopes) <- predictors
  constant <- if (intercept) unname(moments$center[response] -
    sum(moments$center[predictors] * slopes)) else 0
  coefficients <- if (intercept) c("(Intercept)" = constant, slopes) else slopes
  rank <- length(coefficients)
  if (rank == 0L || moments$n <= rank) {
    stop("Residual degrees of freedom must be positive", call. = FALSE)
  }
  deviance <- .vert_rss(moments, response, predictors, slopes, constant)
  dispersion <- deviance / (moments$n - rank)
  covariance <- inverse
  if (intercept) {
    means <- moments$center[predictors]
    off <- -drop(inverse %*% means)
    covariance <- rbind(c(1 / moments$mass + sum(means * (inverse %*% means)), off),
                        cbind(off, inverse))
  }
  dimnames(covariance) <- list(names(coefficients), names(coefficients))
  covariance <- covariance * dispersion
  null <- moments$scatter[response, response] +
    if (intercept) 0 else moments$mass * moments$center[response]^2
  list(coefficients = coefficients, covariance = covariance,
       se = sqrt(diag(covariance)), deviance = deviance,
       null.deviance = unname(null), dispersion = dispersion,
       df.residual = moments$n - rank, rank = rank, nobs = moments$n)
}

.vert_cor <- function(moments, variables = names(moments$center)) {
  .vert_columns(moments, variables)
  scatter <- moments$scatter[variables, variables, drop = FALSE]
  scale <- sqrt(diag(scatter))
  if (any(scale == 0)) warning("The standard deviation is zero", call. = FALSE)
  out <- scatter / outer(scale, scale)
  out[!is.finite(out)] <- NA_real_
  out
}

.vert_pca <- function(moments, variables = names(moments$center),
                      center = TRUE, scale. = FALSE) {
  .vert_columns(moments, variables)
  if (!length(variables) || !is.logical(center) || length(center) != 1L ||
      is.na(center) || !is.logical(scale.) || length(scale.) != 1L ||
      is.na(scale.) || moments$n < 2 || moments$mass != moments$n) {
    stop("PCA requires unweighted moments and logical center/scale", call. = FALSE)
  }
  scatter <- moments$scatter[variables, variables, drop = FALSE]
  means <- moments$center[variables]
  if (!center) scatter <- scatter + moments$mass * outer(means, means)
  scale <- if (scale.) sqrt(diag(scatter) / (moments$n - 1)) else
    stats::setNames(rep(1, length(variables)), variables)
  if (any(scale == 0)) stop("Cannot scale a constant column", call. = FALSE)
  covariance <- scatter / outer(scale, scale) / (moments$n - 1)
  eig <- eigen(covariance, symmetric = TRUE)
  tolerance <- 100 * .Machine$double.eps * length(variables) * max(abs(eig$values))
  if (min(eig$values) < -tolerance) stop("Indefinite PCA moments", call. = FALSE)
  # prcomp returns at most min(n, p) components, including centered zero modes.
  keep <- seq_len(min(moments$n, length(variables)))
  rotation <- eig$vectors[, keep, drop = FALSE]
  dimnames(rotation) <- list(variables, paste0("PC", keep))
  structure(list(sdev = sqrt(pmax(0, eig$values[keep])), rotation = rotation,
                 center = if (center) means else FALSE,
                 scale = if (scale.) scale else FALSE), class = "prcomp")
}

.vert_penalized <- function(moments, response, predictors, lambda,
                            alpha = 1, intercept = TRUE, standardize = TRUE,
                            tol = 1e-9, maxit = 10000L) {
  equations <- .vert_equations(moments, response, predictors, intercept)
  if (!is.numeric(lambda) || !length(lambda) || any(!is.finite(lambda)) ||
      any(lambda < 0) || !is.numeric(alpha) || length(alpha) != 1L || !alpha %in% c(0, 1) ||
      !is.logical(standardize) || length(standardize) != 1L || is.na(standardize) ||
      !is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 ||
      !is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
      maxit < 1 || maxit != floor(maxit)) {
    stop("Invalid aggregate penalty specification", call. = FALSE)
  }
  # Objective: RSS/(2*mass) + lambda * (alpha*|theta|_1 +
  # (1-alpha)*|theta|_2^2/2). With standardize=TRUE theta is in scaled units.
  scale <- if (standardize) sqrt(diag(equations$g) / moments$mass) else
    rep(1, length(predictors))
  scale[scale == 0] <- 1
  g <- equations$g / outer(scale, scale) / moments$mass
  z <- equations$z / scale / moments$mass
  theta <- rep(0, length(predictors))
  results <- vector("list", length(lambda))
  for (k in seq_along(lambda)) {
    lam <- lambda[k]
    if (alpha == 0 || lam == 0) {
      h <- g
      diag(h) <- diag(h) + lam * (1 - alpha)
      theta <- drop(.vert_inverse(h) %*% z)
      iterations <- 1L
    } else {
      for (iterations in seq_len(maxit)) {
        for (j in seq_along(theta)) {
          partial <- z[j] - sum(g[j, ] * theta) + g[j, j] * theta[j]
          theta[j] <- if (g[j, j] == 0) 0 else
            sign(partial) * max(0, abs(partial) - lam) / g[j, j]
        }
        gradient <- drop(g %*% theta) - z
        residual <- ifelse(theta == 0, pmax(0, abs(gradient) - lam),
                           abs(gradient + lam * sign(theta)))
        if (!length(residual) || max(residual) <= tol * max(1, abs(z))) break
      }
    }
    gradient <- drop(g %*% theta) - z + lam * (1 - alpha) * theta
    residual <- ifelse(theta == 0, pmax(0, abs(gradient) - lam * alpha),
                       abs(gradient + lam * alpha * sign(theta)))
    kkt <- max(c(0, residual))
    if (!is.finite(kkt) || kkt > tol * max(1, abs(z))) {
      stop("The aggregate penalty solver did not converge", call. = FALSE)
    }
    slopes <- stats::setNames(theta / scale, predictors)
    constant <- if (intercept) unname(moments$center[response] -
      sum(moments$center[predictors] * slopes)) else 0
    coefficients <- if (intercept) c("(Intercept)" = constant, slopes) else slopes
    deviance <- .vert_rss(moments, response, predictors, slopes, constant)
    results[[k]] <- list(coefficients = coefficients, deviance = deviance,
      objective = deviance / (2 * moments$mass) +
        lam * (alpha * sum(abs(theta)) + (1 - alpha) * sum(theta^2) / 2),
      lambda = lam, alpha = alpha, iterations = iterations, kkt = kkt)
  }
  results
}
