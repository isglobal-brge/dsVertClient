\name{ds.vert.glm.nb}
\alias{ds.vert.glm.nb}
\title{Negative-binomial regression with estimated dispersion}
\usage{
ds.vert.glm.nb(formula, data = NULL, weights = NULL, subset = NULL,
  na.action = NULL, offset = NULL, control = list(), init.theta = NULL,
  datasources = NULL, ...)
}
\arguments{
\item{formula}{A model formula or string, with a count response.}
\item{data}{The aligned server table name.}
\item{weights,offset}{Optional server expressions for prior weights and offset.}
\item{subset}{A server expression or named list of local subset expressions.}
\item{na.action}{Missing-value action, currently na.omit or na.exclude.}
\item{control}{Optimizer controls, including maxit.}
\item{init.theta}{Optional positive initial dispersion.}
\item{datasources}{DataSHIELD connections.}
\item{...}{Reserved for additional model arguments.}
}
\description{Fits a log-link negative-binomial model on two aligned owners using
protected likelihood and score totals. Joint admission applies to the whole model.}
\value{An object inheriting from negbin and glm, with coefficients, covariance,
theta, SE.theta, deviance, log-likelihood, AIC and traffic measurements.
No observation-level model frame, residuals or fitted values are returned.}
\details{Coefficient covariance uses expected information; SE.theta uses
conditional observed information. Numerical error fields cover protected
quantization, the analytic link approximation and optimizer residual, but not
all local floating-point arithmetic.}
