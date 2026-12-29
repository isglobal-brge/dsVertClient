\name{ds.vert.lmer}
\alias{ds.vert.lmer}
\title{Gaussian mixed model from protected grouped moments}
\usage{ds.vert.lmer(formula, data = NULL, REML = TRUE, control = list(), datasources = NULL)}
\arguments{\item{formula}{Mixed-model formula with one grouping term and numeric random slopes.}\item{data}{Aligned table name.}\item{REML}{Fit restricted maximum likelihood.}\item{control}{Numerical controls \code{tol} and \code{maxit}.}\item{datasources}{DataSHIELD connections.}}
\description{Fits the Gaussian likelihood from protected global and grouped moments. Group indicators and random-slope products remain at their owner. Complete aligned cohorts are required. Groups must meet the local subset and tabulation thresholds. More than two owners currently require each random design column to be local. Nested, crossed and factor random designs require further producer integration.}
\value{Fixed coefficients and covariance, residual and random-effect covariance, likelihood, convergence information and protected traffic.}
