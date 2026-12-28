\name{protected-models}
\alias{ds.vert.ridge}
\alias{ds.vert.glm}
\alias{ds.vert.cor}
\alias{ds.vert.pca}
\alias{ds.vert.lasso}
\title{Models using protected cross sums}
\usage{
ds.vert.glm(formula, data = NULL, family = stats::gaussian(),
  weights = NULL, subset = NULL, na.action = NULL, offset = NULL,
  control = list(), datasources = NULL, ...)
ds.vert.cor(data, variables = NULL, use = "everything", method = "pearson",
  datasources = NULL)
ds.vert.pca(data, variables = NULL, center = TRUE, scale. = FALSE,
  datasources = NULL)
ds.vert.ridge(formula, data = NULL, lambda, standardize = TRUE,
  datasources = NULL, ...)
ds.vert.lasso(formula, data = NULL, lambda, standardize = TRUE,
  datasources = NULL, ...)
}
\arguments{
\item{formula}{A formula, formula string, or previously fitted protected Gaussian model.}
\item{data}{An aligned table name.}
\item{lambda}{Nonnegative penalty values.}
\item{family}{A family object or family name.}
\item{weights,offset}{Local server expressions supplied as strings.}
\item{subset,na.action}{Reserved for joint cohort admission. The staged producer requires complete aligned observations.}
\item{control}{Optimizer control values.}
\item{variables}{Columns to include in correlation or PCA.}
\item{use,method}{This stage supports complete-data Pearson correlation.}
\item{center,scale.}{PCA centering and scaling.}
\item{standardize}{Apply the penalty in standardized predictor units.}
\item{datasources}{DataSHIELD connections.}
\item{...}{Arguments to the Gaussian model producer.}
}
\description{Fits models from authorized aggregate moments. Gaussian models
support factors, local transformations, cross-owner interactions, positive
weights and offsets. The Gaussian ridge objective
is RSS/(2*n) + lambda*sum(theta^2)/2, with an unpenalized intercept. The lasso
counterpart uses lambda*sum(abs(theta)). A supplied protected Gaussian fit
reuses its released moments without new protected computation.}
\value{GLM returns a model summary with coefficients, covariance, deviance,
convergence information and measured relay traffic. Correlation returns a
matrix; PCA returns loadings and component deviations; ridge and lasso return
coefficient matrices and penalty paths.}
\details{The current producer is the staged complete-aligned-cohort path in
draft 3, step 17. Its candidate cryptographic profile requires outside review
before use with real data. No individual residuals, fitted values or PCA scores
are returned. Poisson and binary logistic models use score-only BFGS and
information at the final coefficients, with resident local design columns,
positive weights and offsets. Logistic currently requires binary responses
and integer weights; cross-owner design interactions and grouped binomial
responses are unfinished. Its link approximation uses analytic Chebyshev
remainder bounds and directed MPFR coefficient-residual bounds. The reported
numerical bounds cover protected accumulation, link approximation and
optimizer residuals as applicable; they do not yet certify all local
floating-point arithmetic.}
