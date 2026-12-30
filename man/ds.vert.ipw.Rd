\name{ds.vert.ipw}
\alias{ds.vert.ipw}
\title{Inverse-probability-weighted regression}
\usage{
ds.vert.ipw(outcome, treatment, data = NULL, family = stats::gaussian(),
  estimand = "ATE", stabilize = FALSE, subset = NULL, na.action = NULL,
  control = list(), datasources = NULL)
}
\arguments{
\item{outcome}{Outcome model formula or string.}
\item{treatment}{Propensity model formula with the binary treatment as response.}
\item{data}{The aligned server table name.}
\item{family}{Outcome family: gaussian, binomial (logit) or poisson (log).}
\item{estimand}{"ATE" (weights 1/e and 1/(1-e)), "ATT" (1 and e/(1-e)) or "ATC" ((1-e)/e and 1).}
\item{stabilize}{Multiply ATE weights by the treated or control share.}
\item{subset}{A server expression or named list of local subset expressions, for both models.}
\item{na.action}{Missing-value action, currently na.omit or na.exclude.}
\item{control}{Outcome optimizer controls; \code{propensity_goal} sets the initial
propensity coefficient certificate (default 1e-11).}
\item{datasources}{DataSHIELD connections (two owners).}
}
\description{Fits the propensity model by protected logistic regression, forms the
weights inside the servers from its public coefficients and fits the weighted
outcome model as \code{glm(outcome, family, weights = w)} on the pooled rows.
Both models use one admitted cohort: rows complete for every variable of both
formulas and inside \code{subset}. Row-level propensities and weights never
leave the servers.}
\value{An object of class \code{dsvert_ipw} with the \code{propensity} and
\code{outcome} fits (glm-shaped), the estimand and the outcome coefficients.
\code{coef}, \code{vcov}, \code{summary} and \code{nobs} use the outcome fit.}
\details{Outcome standard errors are those of the weighted glm (model-based, as R
reports them); they do not include the propensity estimation step. The propagated
propensity error is part of the outcome error bounds. A binomial outcome returns
no AIC, because R rounds non-integer binomial weights in its AIC. The numerical
scope excludes some local floating-point arithmetic.}
