\encoding{UTF-8}
\name{sim_binary}
\docType{data}
\alias{sim_binary}
\title{Simulated panel with a binary outcome}
\description{
A simulated balanced panel of 200 units and 40 periods with a 0/1 outcome and
a known truth, used to illustrate \code{fect(..., binary = TRUE)}, the probit
model with interactive fixed effects. Eighty units are treated in four cohorts
of 20, from periods 26, 29, 32 and 35, so each has at least 25 untreated
periods; ten units of the first cohort leave treatment from period 36; the
rest are never treated. The outcome follows a
probit model with unit effects, period effects, one latent factor and two
covariates (coefficients -1 and 1 on the latent index). Treated units have
lower base rates and load more heavily on a factor that trends upward, so
models without the factor are biased. The factor also moves around its
trend, which lets the loadings be estimated, and few units have the same
outcome in every untreated period. On the latent index the effect is
\eqn{0.2 + 0.1 \min(k, 5)}, where \eqn{k = 0, 1, \ldots} counts periods since
adoption. The code that generates the data is in the package source,
\code{data-raw/sim_binary.R}.
}
\usage{data(sim_binary)}
\format{A data frame with 8,000 rows and 7 columns:
\describe{
  \item{id}{unit identifier}
  \item{time}{period (1 to 40)}
  \item{Y}{binary outcome}
  \item{D}{treatment indicator}
  \item{X1}{time-varying covariate}
  \item{X2}{time-varying covariate}
  \item{eff}{true effect of \code{D} on the probability that \code{Y = 1}
    (0 in untreated cells); its mean over treated cells is the true ATT}
}
}
\keyword{datasets}
