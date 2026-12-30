\name{ds.vert.geeglm}
\alias{ds.vert.geeglm}
\title{Gaussian GEE from protected cluster moments}
\usage{
ds.vert.geeglm(formula, family = stats::gaussian(), data = NULL, id,
  corstr = c("independence", "exchangeable"), datasources = NULL)
}
\arguments{
\item{formula}{Model formula with numeric design columns at either owner.}
\item{family}{\code{gaussian()} with the identity link.}
\item{data}{The aligned server table name.}
\item{id}{Name of the cluster variable, held by one owner.}
\item{corstr}{Working correlation: independence or exchangeable.}
\item{datasources}{DataSHIELD connections (two owners).}
}
\description{Fits \code{geepack::geeglm(formula, gaussian, id = id, corstr = corstr)}
with robust (sandwich) standard errors. Released aggregates are the design
Gram, the cluster sums of the design and the response, and the per-cluster
scores at the final coefficients (the response carries the local partial
predictors as offsets, so no residual is formed outside its owner). geepack's
moment estimators follow exactly: scale \code{sum(r^2)/N} and exchangeable
correlation \code{sum_c sum_{i!=j} r_i r_j / (phi sum_c n_c (n_c - 1))}.}
\details{Every cluster must reach nfilter.subset and nfilter.tab, and the
released cluster moments count as parameters for nfilter.glm, so clusters must
be large enough. The cohort is the complete aligned cohort (no missing values
or subsets). The numerical scope covers the quantization of released
moments; the GEE iteration itself is not certified.}
\value{A geeglm-shaped object with coefficients, robust covariance and standard
errors, \code{geese$alpha}, \code{geese$gamma} (scale) and cluster sizes.}
