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
  datasources = NULL, subset = NULL)
ds.vert.pca(data, variables = NULL, center = TRUE, scale. = FALSE,
  datasources = NULL, subset = NULL, na.action = NULL)
ds.vert.ridge(formula, data = NULL, lambda, standardize = TRUE,
  datasources = NULL, ...)
ds.vert.lasso(formula, data = NULL, lambda = NULL, family = stats::gaussian(),
  standardize = TRUE, weights = NULL, subset = NULL, na.action = NULL,
  offset = NULL, control = list(), datasources = NULL, nlambda = 100L,
  lambda.min.ratio = NULL, ...)
}
\arguments{
\item{formula}{A formula, formula string, or previously fitted protected Gaussian model.}
\item{data}{An aligned table name.}
\item{lambda}{Nonnegative penalty values. For the binomial and Poisson lasso,
\code{NULL} computes glmnet's default path: \code{nlambda} values from the
lambda that zeroes every slope down to \code{lambda.min.ratio} times it (1e-4, or
1e-2 when there are fewer rows than predictors), stopped by glmnet's
deviance-saturation rules.}
\item{nlambda, lambda.min.ratio}{Length and end of the default path, as in glmnet.}
\item{family}{A family object or family name.}
\item{weights,offset}{Local server expressions supplied as strings.}
\item{subset}{A local logical expression, a conjunction of local expressions across owners, or a list of expressions named by server.}
\item{na.action}{The named R action \code{na.omit} or \code{na.exclude}; NULL uses the client R option. Other joint missingness actions remain unfinished.}
\item{control}{Optimizer control values.}
\item{variables}{Columns to include in correlation or PCA.}
\item{use,method}{Pearson correlation with complete data, or joint complete cases through \code{use="complete.obs"}. Pairwise admission remains unfinished.}
\item{center,scale.}{PCA centering and scaling.}
\item{standardize}{Apply the penalty in standardized predictor units.}
\item{datasources}{DataSHIELD connections.}
\item{...}{Arguments to the Gaussian model producer.}
}
\description{Fits models from authorized aggregate moments. Gaussian models
support factors, local transformations, cross-owner interactions, positive
weights and offsets, with private complete-case and subset masks. The Gaussian ridge objective
is RSS/(2*n) + lambda*sum(theta^2)/2, with an unpenalized intercept. The lasso
counterpart uses lambda*sum(abs(theta)). A supplied protected Gaussian fit
reuses its released moments without new protected computation. The binomial
(logit) and Poisson (log) lasso minimize glmnet's objective,
-loglik/sum(w) + lambda*sum(sd_j*abs(beta_j)) with an unpenalized intercept and
weighted population standard deviations sd_j, by proximal Newton steps on
protected scores and information; each lambda is returned only after a certified
KKT residual bounds its coefficients within 1e-8. Results carry glmnet's a0, beta,
df, lambda, dev.ratio and nulldev.}
\value{GLM returns a model summary with coefficients, covariance, deviance,
convergence information and measured relay traffic. Correlation returns a
matrix; PCA returns loadings and component deviations; ridge and lasso return
coefficient matrices and penalty paths.}
\details{Cost preflight is silent by default. Set \code{options(dsvert.cost.show=TRUE)}
to display estimated time and data transfer before a fit, or a short message when
no estimate is available. The estimate remains in the moments' \code{cost.estimate}
attribute regardless of this option. Set \code{options(dsvert.cost.only=TRUE)} to
display the preflight and stop after admission, before model uploads; the
\code{dsvert_cost_only} condition carries the estimate. These options also apply
to other models using the same protected-moment preflight.

Joint admission implements draft 3 steps 12--16 before model shares; the complete-cohort step-17 path is retained. The candidate cryptographic profile requires outside review
before use with real data. No individual residuals, fitted values or PCA scores
are returned. Poisson and binary logistic models use score-only BFGS and
information at the final coefficients, with resident local design columns,
nonnegative weights and offsets. Logistic currently requires binary responses
and integer weights; cross-owner design interactions and grouped binomial
responses are unfinished. Its link approximation uses analytic Chebyshev
remainder bounds and directed MPFR coefficient-residual bounds. The reported
numerical bounds cover protected accumulation, link approximation and
optimizer residuals as applicable; they do not yet certify all local
floating-point arithmetic. A numeric expression that might become binary only after the other owner's private mask remains refused pending the specified joint category operation. Filtered weighted Gaussian fits leave standard AIC unavailable because the current counts cannot distinguish R's zero-weight behavior; \code{cohort.aic} separately describes admitted positive-weight rows. These limitations are not complete R compatibility.}
