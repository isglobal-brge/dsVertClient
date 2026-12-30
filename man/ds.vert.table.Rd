\name{ds.vert.table}
\alias{ds.vert.table}
\alias{ds.vert.chisq.test}
\alias{ds.vert.fisher.test}
\alias{ds.vert.mantelhaen.test}
\alias{ds.vert.epi2x2}
\alias{ds.vert.standardize}
\title{Contingency tables and their tests across owners}
\usage{
ds.vert.table(x, y = NULL, z = NULL, data = NULL, subset = NULL,
  na.action = NULL, datasources = NULL)
ds.vert.chisq.test(x, y, data = NULL, correct = TRUE, subset = NULL,
  na.action = NULL, datasources = NULL)
ds.vert.fisher.test(x, y, data = NULL, alternative = "two.sided",
  conf.int = TRUE, conf.level = 0.95, simulate.p.value = FALSE, B = 2000,
  subset = NULL, na.action = NULL, datasources = NULL)
ds.vert.mantelhaen.test(x, y = NULL, z = NULL, data = NULL,
  alternative = "two.sided", correct = TRUE, exact = FALSE, conf.level = 0.95,
  subset = NULL, na.action = NULL, datasources = NULL, ...)
ds.vert.epi2x2(x, y = NULL, data = NULL, exposed = 2L, event = 2L,
  level = 0.95, zero_correction = c("none", "if_zero", "always"),
  subset = NULL, na.action = NULL, datasources = NULL)
ds.vert.standardize(event, stratum, data = NULL, standard,
  method = c("direct", "indirect"), subset = NULL, na.action = NULL,
  datasources = NULL, ...)
}
\arguments{
\item{x, y, z}{Variable names, optionally \code{server$variable}. For
\code{ds.vert.mantelhaen.test} and \code{ds.vert.epi2x2} a released table may
be given as \code{x} instead.}
\item{data}{The aligned server table name.}
\item{subset, na.action}{Row selection and missing-value action.}
\item{correct, alternative, conf.int, conf.level, simulate.p.value, B, exact}{As in
the R functions.}
\item{exposed, level, zero_correction}{As for the released-table 2 by 2 measures.}
\item{event}{For \code{ds.vert.epi2x2}, the outcome level counted as the event, as
for the released-table 2 by 2 measures; for \code{ds.vert.standardize}, the
binary event variable.}
\item{stratum, standard, method}{The stratum variable, and the standard population
(direct) or standard rates (indirect) named by stratum.}
\item{datasources}{DataSHIELD connections (two owners).}
\item{...}{Passed to the released-table calculation.}
}
\description{Counts the joint cohort by masked joint counts: every count is
checked by both owners before release, so a table with a cell between zero
and nfilter.tab, or a cohort below nfilter.subset, is refused and no such cell
is released. The tests then run on the released table exactly as
\code{chisq.test}, \code{fisher.test} and \code{mantelhaen.test} would on the
pooled rows; levels absent from the cohort are dropped.}
\value{An R \code{table}, or the \code{htest} of the corresponding R function
with the table and traffic as attributes; 2 by 2 measures and standardisation
return their released-table results.}
