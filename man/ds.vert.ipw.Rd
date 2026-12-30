\name{ds.vert.ipw}
\alias{ds.vert.ipw}
\title{Inverse-probability-weighted regression}
\usage{
ds.vert.ipw(outcome, treatment, data = NULL, family = stats::gaussian(),
  estimand = "ATE", stabilize = FALSE, weights = NULL, robust = FALSE,
  subset = NULL, na.action = NULL, control = list(), datasources = NULL,
  stacked = FALSE)
}
\arguments{
\item{outcome}{Outcome model formula or string.}
\item{treatment}{Propensity model formula with the binary treatment as response.}
\item{data}{The aligned server table name.}
\item{family}{Outcome family: gaussian, binomial (logit) or poisson (log).}
\item{estimand}{"ATE" (weights 1/e and 1/(1-e)), "ATT" (1 and e/(1-e)) or "ATC" ((1-e)/e and 1).}
\item{stabilize}{Multiply ATE weights by the treated or control share.}
\item{weights}{Optional positive integer weights (one variable at one owner): the
propensity model is \code{glm(treatment, binomial, weights = weights)} and the
outcome uses \code{weights * ipw}, as sampling weights in WeightIt.}
\item{robust}{Also compute the HC0 sandwich covariance of the outcome, as
\code{sandwich::sandwich} on the weighted glm (the weights taken as given). For a
Gaussian or Poisson outcome its meat is the released Gram of the columns
\code{w r x_j}, each built from one local expression per owner at the public
propensity and outcome coefficients. For a binary outcome the meat is one
protected pass of the outer products of the design rows weighted by
\eqn{w^2 (y - \mu)^2}{w^2 (y - mu)^2}, and the standard errors are
certified within 1e-8 (\code{robust.se.error}). \code{vcov(fit, type = "robust")}
returns it.}
\item{subset}{A server expression or named list of local subset expressions, for both models.}
\item{na.action}{Missing-value action, currently na.omit or na.exclude.}
\item{control}{Outcome optimizer controls; \code{propensity_goal} sets the initial
propensity coefficient certificate (default 1e-11).}
\item{datasources}{DataSHIELD connections (two owners).}
\item{stacked}{Standard errors that also account for the propensity fit: the
outcome block of the M-estimation sandwich of the stacked propensity and
weighted outcome scores, certified within 1e-8 (\code{stacked.se},
\code{stacked.se.error}, \code{vcov(fit, type = "stacked")}). Binary outcome
and unstabilized ATE weights; the propensity and outcome fits are then
certified more tightly (3e-13 and 1e-12).}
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
reports them); they do not include the propensity estimation step, which
\code{stacked = TRUE} adds for a binary outcome. The propagated
propensity error is part of the outcome error bounds. A binomial outcome returns
no AIC, because R rounds non-integer binomial weights in its AIC. The numerical
scope excludes some local floating-point arithmetic.}
