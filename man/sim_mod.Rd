\encoding{UTF-8}
\name{sim_mod}
\docType{data}
\alias{sim_mod}
\title{Simulated panel for moderated difference-in-differences}
\description{
A simulated balanced panel of 300 units and 12 periods with a known truth, used
to illustrate \code{\link{fect_moderate}}, \code{\link{fect_pb}} and
\code{\link{fect_cm}}. Two thirds of the units are treated (half from period 7,
half from period 9); the rest are never treated. A pre-treatment covariate
\code{H} raises the chance of the binary moderator \code{M}
(\eqn{P(M = 1 \mid H) = 0.3 + 0.4 H}); the continuous moderator \code{Mc} is
drawn independently. Untreated outcomes have unit effects, period effects,
extra period effects for units with \code{M = 1} (period effects linear in
\code{Mc} for \code{Y_c}), AR(1) errors, and a linear trend that only units
that will be treated have, so parallel trends fail within each moderator group.
In \code{Y}, \code{Y_nc} and \code{Y_c} that trend is the same across groups
(parallel bias holds); in \code{Y_fail} it is steeper for \code{M = 1}
(parallel bias fails). For \code{Y} and \code{Y_fail} the causal moderation
contrast is 1 and the effect modification contrast is about 1.2. The code that
generates the data is in the package source, \code{data-raw/sim_mod.R}.
}
\usage{data(sim_mod)}
\format{A data frame with 3,600 rows and 12 columns:
\describe{
  \item{id}{unit identifier}
  \item{time}{period (1 to 12)}
  \item{Y}{outcome; effect \eqn{1 + M + 0.5H}; parallel bias holds}
  \item{Y_fail}{outcome; effect \eqn{1 + M + 0.5H}; parallel bias fails}
  \item{Y_nc}{outcome; effect 2 when \code{M = 1} and 0 when \code{M = 0}}
  \item{Y_c}{outcome; effect \eqn{1 + 0.5 Mc}}
  \item{D}{treatment indicator}
  \item{M}{binary moderator, fixed within units}
  \item{Mc}{continuous moderator, fixed within units}
  \item{H}{binary pre-treatment covariate, fixed within units}
  \item{tau}{true effect for \code{Y} and \code{Y_fail}}
  \item{tau_c}{true effect for \code{Y_c}}
}
}
\keyword{datasets}
