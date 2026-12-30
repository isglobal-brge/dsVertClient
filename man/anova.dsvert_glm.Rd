\name{anova.dsvert_glm}
\alias{anova.dsvert_glm}
\alias{ds.vert.anova}
\alias{ds.vert.confint}
\alias{ds.vert.wald}
\alias{ds.vert.contrast}
\title{Inference on released protected fits}
\usage{
\method{anova}{dsvert_glm}(object, ..., dispersion = NULL, test = NULL)
ds.vert.anova(object, ..., dispersion = NULL, test = NULL)
ds.vert.confint(fit, parm = NULL, level = 0.95)
ds.vert.wald(fit, parm, null = 0)
ds.vert.contrast(fit, K, m = NULL)
}
\arguments{
\item{object, ..., fit}{Protected fits from \code{ds.vert.glm} and related functions;
nested fits for \code{anova} must share the family, the response and the
admitted rows.}
\item{dispersion, test}{As in \code{anova.glm}: chi-squared tests for families with
known dispersion and F tests otherwise by default.}
\item{parm, level}{Coefficients and confidence level.}
\item{null}{Hypothesised coefficient values (recycled).}
\item{K, m}{Contrast matrix with one column per coefficient, and the hypothesised
values of \code{K beta} (zero by default).}
}
\description{These functions use only what the fits already released
(coefficients, covariance, deviance and degrees of freedom): no server call
is made. \code{anova} gives the analysis-of-deviance table of
\code{anova(glm1, glm2, ...)}; \code{ds.vert.confint} the Wald intervals of
\code{confint.default}; \code{ds.vert.wald} a Wald chi-squared test of
coefficients against given values; \code{ds.vert.contrast} linear contrasts
with z tests and their joint Wald test. \code{ds.vert.lr(reduced, full)} is the
chi-squared analysis of deviance of two nested fits.}
