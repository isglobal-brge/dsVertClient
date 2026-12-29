\name{ds.vert.mi}
\alias{ds.vert.mi}
\title{Local multiple imputation with protected model fitting}
\usage{ds.vert.mi(formula, data = NULL, impute_columns = NULL,
 m = 20L, family = "gaussian", control = list(), datasources = NULL,
 seed = 1L, intercept_only = c("aggregate", "error"))}
\arguments{
\item{formula}{Analysis formula.}
\item{data}{Aligned source table name.}
\item{impute_columns}{Distinct, unambiguous columns to impute.}
\item{m}{Number of imputations, at least two.}
\item{family}{Family supported by \code{ds.vert.glm}.}
\item{control}{Controls passed to the protected GLM.}
\item{datasources}{DataSHIELD connections.}
\item{seed}{Nonnegative seed for reproducible local draws.}
\item{intercept_only}{Use local posterior predictive draws or refuse when no complete local numeric predictor is available.}}
\description{Restores the existing local imputation algorithm with analysis fits on the protected cross-sum core. Each owner's complete numeric predictors condition its draws; predictors held elsewhere do not enter that imputation model. Numeric, binary and multilevel categorical targets retain the existing algorithms. Temporary imputed tables are removed after each fit.}
\value{Rubin-pooled coefficients, total, within- and between-imputation covariance, standard errors, missing-information summaries, individual fits and measured protected traffic.}
\details{This is the package's local imputation procedure, not a pooled-data MICE implementation. Gaussian analyses support complete imputed cohorts with more than two owners. Iterative analyses require their supported owner roster. All owners must permit creating analysis data.}
