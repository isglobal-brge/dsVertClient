\name{ds.vert.survglm}
\alias{ds.vert.survglm}
\title{Discrete-time survival regression}
\usage{
ds.vert.survglm(formula, data = NULL, breaks, weights = NULL, subset = NULL,
  na.action = NULL, offset = NULL, control = list(), datasources = NULL,
  link = c("logit", "cloglog"))
}
\arguments{
\item{formula}{\code{Surv(time, event) ~ terms}, as a formula or string. Without an
intercept every period has its own coefficient.}
\item{data}{The aligned server table name.}
\item{breaks}{Positive increasing cut points, as \code{cut} in
\code{survival::survSplit}: period j is (breaks[j-1], breaks[j]] and the last
period is open.}
\item{weights,offset}{Optional server expressions for person weights and offset.}
\item{subset}{A server expression or named list of local subset expressions.}
\item{na.action}{Missing-value action, currently na.omit or na.exclude.}
\item{control}{Optimizer controls, including maxit.}
\item{datasources}{DataSHIELD connections (two or three owners).}
\item{link}{\code{"logit"} (default) or \code{"cloglog"}, the complementary
log-log link of \code{binomial(link = "cloglog")} (two owners).}
}
\description{Fits the logistic model that
\code{glm(event ~ factor(period) + terms, family = binomial)} fits on the rows of
\code{survival::survSplit(..., cut = breaks)}, without forming those rows. Each
person contributes one protected logistic term per period at risk; period effects
are public shifts, and the at-risk and event indicators stay with the owner of the
time and event, which must be one owner.}
\value{A glm-shaped object with coefficients ((Intercept) and period contrasts, or
one coefficient per period, then the slopes), covariance, deviance, null deviance,
AIC, residual degrees of freedom counted in person-periods, the weighted events
and people at risk per period, and traffic measurements.}
\details{Trailing periods without people at risk are dropped. Every admitted period
needs both events and survivors, otherwise its effect has no finite estimate and
the fit is refused; choose other breaks. Joint admission checks the people at
risk, events and survivors of every period against nfilter.tab. The numerical
scope excludes some local floating-point arithmetic.}
