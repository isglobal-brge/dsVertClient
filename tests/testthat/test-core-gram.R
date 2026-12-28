# Only synthetic, plaintext moments are constructed here. This is a numerical
# oracle test, not a protected federation fit or a disclosure-control test.
gram_fixture <- function(x, weights = rep(1, nrow(x))) {
  x <- as.matrix(x)
  keep <- stats::complete.cases(x, weights)
  x <- x[keep, , drop = FALSE]
  weights <- weights[keep]
  center <- colSums(x * weights) / sum(weights)
  centered <- sweep(x, 2, center)
  .vert_moments(sum(weights > 0), sum(weights), center,
                crossprod(centered * sqrt(weights)))
}

test_that("Gaussian moments agree with R for weights, offsets and model columns", {
  set.seed(2802)
  data <- data.frame(x = rnorm(150), z = rnorm(150),
                     group = factor(rep(letters[1:3], 50)))
  data$y <- 3 + data$x * .7 - data$z * .2 + rnorm(150)
  data$offset <- rnorm(150, sd = .1)
  data$w <- runif(150, .4, 2)
  data$w[1:3] <- 0
  data$x[4:6] <- NA_real_
  data <- data[complete.cases(data), ]
  for (intercept in c(TRUE, FALSE)) {
    formula <- if (intercept) y ~ x * group + z else y ~ 0 + x * group + z
    design <- model.matrix(formula, data)
    predictors <- setdiff(colnames(design), "(Intercept)")
    moments <- gram_fixture(cbind(design[, predictors, drop = FALSE],
                                   y = data$y - data$offset), data$w)
    got <- .vert_gaussian(moments, "y", predictors, intercept)
    expected <- glm(formula, data, family = gaussian(), weights = w, offset = offset)
    expect_equal(got$coefficients, coef(expected), tolerance = 1e-9)
    # summary.glm warns about the deliberately included zero weights.
    expect_equal(got$covariance, suppressWarnings(vcov(expected)), tolerance = 1e-9)
    expect_equal(got$deviance, deviance(expected), tolerance = 1e-9)
    expect_equal(got$null.deviance, expected$null.deviance, tolerance = 1e-9)
    expect_equal(got$df.residual, expected$df.residual)
  }
})

test_that("the same moments support a subset fit and an intercept-only fit", {
  set.seed(282)
  data <- data.frame(x = rnorm(90), z = rnorm(90), y = rnorm(90))
  moments <- gram_fixture(data)
  original <- serialize(moments, NULL)
  .vert_gaussian(moments, "y", c("x", "z"))
  for (predictors in list("z", character())) {
    got <- .vert_gaussian(moments, "y", predictors)
    expected <- lm(reformulate(if (length(predictors)) predictors else "1", "y"), data)
    expect_equal(got$coefficients, coef(expected), tolerance = 1e-10)
    expect_equal(got$se, sqrt(diag(vcov(expected))), tolerance = 1e-10)
  }
  expect_identical(serialize(moments, NULL), original)
})

test_that("centering and diagonal scaling preserve badly scaled Gaussian fits", {
  set.seed(2803)
  z <- matrix(rnorm(500 * 3), 500)
  x <- sweep(z, 2, c(1e-4, 1, 1e4), "*")
  x <- sweep(x, 2, c(.3, 1e4, 1e7), "+")
  colnames(x) <- paste0("x", 1:3)
  y <- 1e6 + drop(z %*% c(.3, -.7, .2)) + rnorm(500, sd = .3)
  moments <- gram_fixture(cbind(x, y = y))
  got <- .vert_gaussian(moments, "y", colnames(x))
  ref <- lm.fit(cbind(1, z), y)
  expect_equal(unname(got$coefficients[-1] * c(1e-4, 1, 1e4)),
               unname(ref$coefficients[-1]), tolerance = 2e-8)
  expect_equal(got$deviance, sum(ref$residuals^2), tolerance = 1e-8)
})

test_that("correlation and PCA reuse moments and agree with R", {
  set.seed(2804)
  x <- matrix(rnorm(100 * 5), 100, dimnames = list(NULL, letters[1:5]))
  x[, 2] <- x[, 2] + x[, 1]
  x <- sweep(x, 2, 1:5, "+")
  moments <- gram_fixture(x)
  expect_equal(.vert_cor(moments), cor(x), tolerance = 1e-12)
  for (center in c(TRUE, FALSE)) for (scale in c(TRUE, FALSE)) {
    got <- .vert_pca(moments, center = center, scale. = scale)
    ref <- prcomp(x, center = center, scale. = scale, retx = FALSE)
    expect_equal(got$sdev, ref$sdev, tolerance = 1e-12)
    expect_equal(got$center, ref$center)
    expect_equal(got$scale, ref$scale)
    for (j in seq_len(ncol(x))) {
      expect_equal(tcrossprod(got$rotation[, j]), tcrossprod(ref$rotation[, j]),
                   tolerance = 1e-10)
    }
    expect_null(got$x)
  }
})

test_that("ridge agrees with an independent augmented least-squares fit", {
  set.seed(2805)
  x <- matrix(rnorm(300 * 5), 300, dimnames = list(NULL, letters[1:5]))
  y <- 2 + x[, 1] + x[, 2] * .4 + rnorm(300)
  weights <- runif(300, .5, 2)
  moments <- gram_fixture(cbind(x, y = y), weights)
  for (intercept in c(TRUE, FALSE)) for (standardize in c(TRUE, FALSE)) {
    paths <- .vert_penalized(moments, "y", colnames(x), c(.1, .01, 0),
      alpha = 0, intercept = intercept, standardize = standardize)
    mx <- if (intercept) moments$center[colnames(x)] else rep(0, ncol(x))
    my <- if (intercept) moments$center["y"] else 0
    xc <- sweep(x, 2, mx)
    scales <- if (standardize) sqrt(colSums(weights * xc^2) / sum(weights)) else
      rep(1, ncol(x))
    xs <- sweep(xc, 2, scales, "/")
    for (fit in paths) {
      ref <- lm.fit(rbind(sqrt(weights) * xs,
                          sqrt(sum(weights) * fit$lambda) * diag(ncol(x))),
                    c(sqrt(weights) * (y - my), rep(0, ncol(x))))
      slopes <- ref$coefficients / scales
      beta <- if (intercept) c(my - sum(mx * slopes), slopes) else slopes
      expect_equal(unname(fit$coefficients), unname(beta), tolerance = 1e-9)
      residual <- y - if (intercept) beta[1] + drop(x %*% beta[-1]) else drop(x %*% beta)
      expect_equal(fit$deviance, sum(weights * residual^2), tolerance = 1e-9)
      expect_lt(fit$kkt, 1e-9)
    }
  }
})

test_that("Gaussian lasso agrees with a separate bounded optimizer on rows", {
  set.seed(2806)
  x <- matrix(rnorm(250 * 5), 250, dimnames = list(NULL, letters[1:5]))
  x[, 2] <- .6 * x[, 1] + .8 * x[, 2]
  y <- .5 + x[, 1] - .4 * x[, 3] + rnorm(250, sd = .3)
  moments <- gram_fixture(cbind(x, y = y))
  xc <- scale(x, center = TRUE, scale = FALSE)
  yc <- y - mean(y)
  for (standardize in c(TRUE, FALSE)) {
    scales <- if (standardize) sqrt(colMeans(xc^2)) else rep(1, ncol(x))
    xs <- sweep(xc, 2, scales, "/")
    paths <- .vert_penalized(moments, "y", colnames(x), c(.2, .07, .01),
                             standardize = standardize, tol = 1e-11)
    for (fit in paths) {
      objective <- function(v) {
        beta <- v[1:5] - v[6:10]
        mean((yc - xs %*% beta)^2) / 2 + fit$lambda * sum(v)
      }
      gradient <- function(v) {
        g <- drop(crossprod(xs, xs %*% (v[1:5] - v[6:10]) - yc)) / nrow(xs)
        c(g, -g) + fit$lambda
      }
      ref <- optim(rep(0, 10), objective, gradient, method = "L-BFGS-B",
                   lower = 0, control = list(factr = 1, pgtol = 1e-10, maxit = 10000))
      expect_equal(ref$convergence, 0L)
      slopes <- (ref$par[1:5] - ref$par[6:10]) / scales
      expect_equal(unname(fit$coefficients[-1]), unname(slopes), tolerance = 2e-6)
      expect_equal(fit$objective, ref$value, tolerance = 1e-10)
      expect_lt(fit$kkt, 1e-10)
    }
  }
})

test_that("Gaussian moment solving agrees with R across 1000 seeds", {
  errors <- c(coefficient = 0, se = 0, deviance = 0)
  for (seed in seq_len(1000)) {
    set.seed(seed)
    x <- matrix(rnorm(100 * 5), 100, dimnames = list(NULL, paste0("x", 1:5)))
    x[, 2] <- x[, 2] + .7 * x[, 1]
    y <- 2 + x[, 1] + rnorm(100)
    moments <- gram_fixture(cbind(x, y = y))
    got <- .vert_gaussian(moments, "y", colnames(x))
    ref <- lm(y ~ ., data.frame(x, y = y))
    errors <- pmax(errors, c(max(abs(got$coefficients - coef(ref))),
      max(abs(got$se - sqrt(diag(vcov(ref))))), abs(got$deviance - deviance(ref))))
  }
  expect_lt(errors[["coefficient"]], 1e-10)
  expect_lt(errors[["se"]], 1e-10)
  expect_lt(errors[["deviance"]], 1e-9)
})

test_that("invalid aggregate moments and nonconverged fits are refused", {
  set.seed(2807)
  x <- rnorm(100)
  moments <- gram_fixture(cbind(x = x, z = x, y = x + rnorm(100), constant = 1))
  expect_error(.vert_gaussian(moments, "y", c("x", "z")), "singular")
  expect_error(.vert_gaussian(moments, "y", "y"), "specification")
  expect_error(.vert_gaussian(moments, "y", "missing"), "columns")
  expect_error(.vert_moments(10, 10, c(x = 0, y = 0),
    matrix(c(1, 2, 2, 1), 2, dimnames = list(c("x", "y"), c("x", "y")))),
    "Indefinite")
  expect_error(.vert_pca(moments, scale. = TRUE), "constant")
  expect_warning(cor <- .vert_cor(moments), "zero")
  expect_true(all(is.na(cor["constant", ])))
  expect_error(.vert_penalized(moments, "y", "x", NA_real_), "penalty")
  other <- gram_fixture(cbind(x = x, z = x + rnorm(100), y = x + rnorm(100)))
  expect_error(.vert_penalized(other, "y", c("x", "z"), .01, maxit = 1),
               "did not converge")
})
