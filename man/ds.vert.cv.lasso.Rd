\name{ds.vert.cv.lasso}
\alias{ds.vert.cv.lasso}
\title{Cross-validated binomial and Poisson lasso}
\usage{
ds.vert.cv.lasso(formula, data = NULL, family = stats::binomial(), foldid,
  nfolds = 10L, lambda = NULL, nlambda = 100L, lambda.min.ratio = NULL,
  standardize = TRUE, weights = NULL, subset = NULL, na.action = NULL,
  offset = NULL, control = list(), datasources = NULL)
}
\arguments{
\item{formula, data, family, lambda, nlambda, lambda.min.ratio, standardize, weights, offset, control, datasources, na.action}{As in \code{ds.vert.lasso}.}
\item{foldid}{Name of the fold variable, values 1 to \code{nfolds}, held by one owner.}
\item{nfolds}{Number of folds, at least three.}
\item{subset}{One server expression, or \code{NULL}.}
}
\description{K-fold cross-validation as \code{cv.glmnet(x, y, family, foldid =
foldid)} with the deviance measure and grouped folds. The full-data fit fixes
the lambda sequence. Each fold's complement is fitted on its own path (or on
the supplied \code{lambda}), its solutions are interpolated at the full-data
lambdas as \code{predict.glmnet} does, and the held-out deviance is a protected
sum at those coefficients. Every training and held-out fold passes the
disclosure rules as a subset does.}
\details{cv.glmnet clips held-out binomial probabilities to [1e-5, 1 - 1e-5];
the protected deviance is unclipped. The two agree whenever every held-out
linear predictor lies within 11.5 in magnitude; \code{unclipped} is TRUE (with a
warning) when the released predictor bands cannot exclude a larger one.}
\value{A list shaped like \code{cv.glmnet}: \code{lambda}, \code{cvm},
\code{cvsd}, \code{cvup}, \code{cvlo}, \code{nzero}, \code{name},
\code{glmnet.fit}, \code{lambda.min}, \code{lambda.1se} and \code{index}, plus
the fold deviances, weights and row counts. \code{coef(cv, s = "lambda.min")}
gives the full-data coefficients at the chosen lambda.}
