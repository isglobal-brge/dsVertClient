\name{ds.vert.polr}
\alias{ds.vert.polr}
\title{Proportional-odds ordinal regression}
\usage{
ds.vert.polr(formula, data = NULL, weights = NULL, subset = NULL,
  na.action = NULL, offset = NULL, method = "logistic", Hess = TRUE,
  control = list(), datasources = NULL, ...)
}
\arguments{
\item{formula}{A model formula or string with a factor response of at least three levels.}
\item{data}{The aligned server table name.}
\item{weights,offset}{Optional server expressions for prior weights and offset.}
\item{subset}{A server expression or named list of local subset expressions.}
\item{na.action}{Missing-value action, currently na.omit or na.exclude.}
\item{method}{The proportional-odds logistic link.}
\item{Hess}{Accepted for polr compatibility. Information is always computed for the numerical certificate.}
\item{control}{Optimizer controls, including maxit.}
\item{datasources}{DataSHIELD connections.}
\item{...}{Reserved for additional model arguments.}
}
\description{Fits slopes and all ordered cutpoints jointly on two aligned owners
using admitted, protected likelihood and score totals.}
\value{An object inheriting from polr, with coefficients, zeta, covariance,
standard errors, deviance, log-likelihood and AIC. The Hessian uses natural
cutpoint coordinates; the vcov method returns the corresponding covariance.
Observation-level predictions, residuals and model frames are not returned.}
\details{Numerical error fields cover protected quantization, analytic link
approximation and optimizer residual, but not all local floating-point arithmetic.}
