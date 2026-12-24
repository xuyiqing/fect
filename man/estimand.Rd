\name{estimand}
\alias{estimand}
\title{Post-hoc Estimand Dispatcher}
\description{
  Computes a post-hoc estimand from a \code{fect} fit, with bootstrap or
  jackknife uncertainty. The \code{type} argument selects from a closed
  enum of mathematically-defined estimands; the \code{by} argument
  selects the grouping axis. The accessor \code{\link{imputed_outcomes}}
  is the underlying long-form data source for any estimand the
  dispatcher does not ship natively.
}

\usage{
estimand(
  fit,
  type   = c("att", "att.cumu", "aptt", "log.att"),
  by     = c("event.time", "cohort", "calendar.time", "overall"),
  test        = c("none", "placebo", "carryover"),
  cells       = NULL,
  weights     = NULL,
  window      = NULL,
  direction   = c("on", "off"),
  vartype     = c("bootstrap", "jackknife", "parametric", "none"),
  conf.level  = 0.95,
  ci.method   = NULL,
  onset       = c("observed", "any")
)
}

\arguments{
  \item{fit}{A \code{fect} object.}

  \item{type}{Estimand type. \code{"att"} returns per-cell mean
    treatment effect aggregated per group (weighted by \code{fit$W.agg}
    for a weighted fit); \code{"att.cumu"} returns
    cumulative ATT through each event time, the running sum of the
    per-period ATTs (replaces \code{\link{effect}});
    \code{"aptt"} returns the average proportional treatment effect on
    the treated (Chen and Roth 2024 QJE; a ratio of weighted means for a
    weighted fit); \code{"log.att"} returns the mean log-scale treatment
    effect (a weighted mean for a weighted fit). SEs and CIs need the replicate
    draws saved with \code{keep.sims = TRUE} at fit time, except for
    \code{"att"} with \code{by = "event.time"} and default arguments and
    \code{"att.cumu"} with \code{by = "overall"}, which use the
    pre-aggregated draws that every \code{se = TRUE} fit keeps. Without
    them, the other calls stop.}

  \item{by}{Grouping axis. \code{"event.time"} (default; one row per
    event time) or \code{"overall"} (one row) for \code{"att"} and
    \code{"att.cumu"}; \code{"aptt"} and \code{"log.att"} take only
    \code{"event.time"}. \code{"att"} also takes \code{"calendar.time"}
    (one row per period) and \code{"cohort"} (one row per first treated
    period); see the section on these two tables. Any other value stops
    with a message that names the values that work.}

  \item{test}{Selects which subset of cells to aggregate over.
    \code{"none"} (default) uses the standard treated post-treatment
    cells. \code{"placebo"} restricts aggregation to the
    pre-treatment cells in \code{fit$placebo.period} that were
    masked-and-imputed during the placebo fit; e.g.\
    \code{estimand(fit, "aptt", "event.time", test = "placebo")}
    returns a per-event-time placebo APTT series. Requires
    \code{placeboTest = TRUE} at fit time and forces
    \code{direction = "on"}. \code{"carryover"} is the analogous
    extension for early post-reversal cells in
    \code{fit$carryover.period}; requires \code{carryoverTest = TRUE}
    at fit time, a panel with reversals, and forces
    \code{direction = "off"}. Both are incompatible with
    \code{type = "att.cumu"}.}

  \item{cells}{Optional filter on which treated cells to include.
    Accepts \code{NULL} (default), a logical vector, or a one-sided
    formula. See \code{\link{imputed_outcomes}}. It is used by
    \code{type = "att"} with \code{by = "overall"},
    \code{"calendar.time"} or \code{"cohort"}; other calls stop when it is
    given. For \code{"att.cumu"}, which sums the per-period ATTs over
    a range of event times, choose the range with \code{window}.}

  \item{weights}{Must be \code{NULL} (the default). \code{estimand()}
    aggregates with the fit's own weights: those given in \code{W} or
    \code{W.agg} at fit time (stored in \code{fit$W.agg}), in the estimate
    and in every replicate; a fit made without them, or with \code{W.est}
    only, gets equal weights. Other values stop. For other weights,
    aggregate the rows of \code{imputed_outcomes(fit)}, which reports each
    treated cell's effect (\code{eff}) and weight (\code{W.agg}).}

  \item{window}{Optional event-time window \code{c(L, R)}; convenience
    sugar for \code{cells = ~ event.time >= L & event.time <= R}. It
    works with \code{by = "overall"} and, for \code{"att"},
    \code{"calendar.time"} and \code{"cohort"}; the event-time series stop
    when it is given. For \code{"att"} it keeps the treated cells in the
    window; for \code{"att.cumu"} it sets the range of event times whose
    per-period ATTs are summed, and the sum is \code{NA} when one of them
    has no estimate. \code{"aptt"} and \code{"log.att"} do not take it.}

  \item{direction}{Either \code{"on"} (default) or \code{"off"}; see
    \code{\link{imputed_outcomes}}. For \code{type = "att"} with
    \code{test = "none"}, \code{"off"} needs \code{by = "overall"}:
    \code{estimand(fit, "att", "event.time")} returns \code{fit$est.att}
    as it is and stops. \code{"att.cumu"} takes only \code{"on"}.}

  \item{vartype}{\code{"bootstrap"} (default), \code{"jackknife"},
    \code{"parametric"}, or \code{"none"}. Selects which variance
    method to source replicates from. The replicates themselves are
    always those stored in the fit, made with the fit's own
    \code{vartype}, which the output \code{vartype} column reports.
    \code{"none"} returns point estimates without standard errors or
    intervals. \code{"parametric"} treats the stored draws as centred at
    zero, as parametric-bootstrap draws are, and re-centres them at the
    estimate. Fits made with \code{para.error = "wild"} have
    \code{vartype = "parametric"}.}

  \item{conf.level}{Two-sided confidence level. Defaults to 0.95. Not
    used for \code{"att.cumu"}; the per-event-time ATT without a test
    accepts only 0.95.}

  \item{ci.method}{One of \code{"basic"}, \code{"percentile"},
    \code{"bc"} (bias-corrected percentile), \code{"bca"}
    (bias-corrected accelerated; Efron 1987 in full), or
    \code{"normal"} (Wald: \eqn{\hat\theta \pm z \cdot SE}). Default
    is \code{NULL}, which triggers a per-type default:
    \code{"att"} -> \code{"normal"} (matches what \code{fit$est.att}
    already uses internally),
    \code{"aptt"} -> \code{"bca"} and \code{"log.att"} ->
    \code{"bca"} (ratio / log estimators benefit from joint
    bias and acceleration corrections when the bootstrap distribution
    is skewed; \code{"bc"} can degenerate at the boundary when the
    point estimate falls outside the bootstrap support). For a
    jackknife fit the default is \code{"normal"} for every type, the
    only method jackknife fits support. Pass an explicit value to
    override. \code{"bca"} requires bootstrap- or
    wild-bootstrap-sourced replicates. For \code{"att.cumu"} the
    interval comes from \code{\link{att.cumu}} (\code{by = "overall"})
    or \code{\link{effect}} (\code{by = "event.time"}), whatever
    \code{ci.method} is: bootstrap percentiles for bootstrap fits, and
    for parametric and jackknife fits the estimate plus or minus the
    normal critical value times the SE (the jackknife SE for jackknife
    fits). For bootstrap and parametric fits \code{NULL} still resolves
    to \code{"basic"} there, so \code{estimand()} warns about tail
    quantiles when \code{nboots} is below 1000.
    For \code{"att"} with \code{by = "event.time"} and no test, only
    the default is available (it returns \code{fit$est.att}); other
    values stop, so use \code{by = "overall"}.}

  \item{onset}{Which treated cells the ATT averages, for \code{type = "att"} with
    \code{by = "overall"}, \code{"calendar.time"} or \code{"cohort"}.
    \code{"observed"} (the default) takes the cells of treatment spells whose
    start is in the data. A unit that is already treated when first observed and
    leaves treatment later has cells without an event time; they are left out,
    with a message that counts them. \code{"any"} includes them, as
    \code{fit$att.avg} and \code{fit$est.avg} do. All the untreated periods of
    such a unit up to its next spell come after treatment, so its effects rest on
    the assumption of no carryover. \code{"any"} stops with
    \code{by = "event.time"}, \code{window}, a \code{test},
    \code{direction = "off"} and the other types, which need event times.}
}

\value{
  A data frame with columns \code{<by_key>}, \code{estimate}, \code{se},
  \code{ci.lo}, \code{ci.hi}, \code{n_cells}, and \code{vartype}.
  \code{n_cells} counts the cells with an outcome that the fit used.
  Always tidy regardless of \code{type} or \code{by}.
  With \code{by = "calendar.time"} or \code{"cohort"} three columns
  follow: \code{n_est} (cells with an estimate), \code{weight} (their
  total weight; equal to \code{n_est} for a fit without weights) and
  \code{n_draws} (bootstrap or jackknife draws that contain the row;
  \code{NA} with \code{vartype = "none"}).
}

\section{ATT by calendar time and by cohort}{
  The rows split the treated cells that \code{by = "overall"} averages,
  with the same weights, so the average of the rows' estimates weighted by
  \code{weight} is the overall ATT. A cohort is a unit's first treated
  period in the panel, whatever \code{cells} or \code{window} keep; units
  that are never treated form no row. All rows come from one fit with one
  set of period effects, so reading a row as the effect in that period or
  cohort assumes shared trends: without treatment, every cohort would have
  followed the same trend. For a fit without weights in which every treated
  cell has an event time, the calendar rows equal
  \code{fit$est.eff.calendar}, and the cohort rows equal
  \code{fit$est.group.att} of a fit whose \code{group} is the first treated
  period.

  A small cohort is missing from many bootstrap draws. Its standard error
  uses the draws that contain it (\code{n_draws}), and a row found in fewer
  than half of the draws has no interval. The bootstrap and the jackknife
  keep each unit's own outcomes fixed, so for a row that rests on one or two
  units the interval is usually too narrow. A cohort of one unit is in about 63\% of
  the bootstrap draws, a cohort of two in about 86\%.

  Treated cells without an event time (a unit treated from its first period,
  until it leaves treatment) are in these tables only with
  \code{onset = "any"}, as for \code{by = "overall"};
  \code{fit$est.eff.calendar} includes them. In the cohort table they join
  the row of the unit's first treated period, which then means treated in
  that period or earlier. The tables do not take \code{direction = "off"}, a \code{test}, a fit made
  with \code{balance.period} or a conformal fit.
}

\section{When the APTT has no interval}{
  The APTT divides the average effect by the average untreated outcome.
  When that average may be zero, the ratio can be anything, and its standard
  error and interval mean little. \code{estimand(fit, "aptt")} therefore
  stops when, at some event time, the average untreated outcome is less than
  5 of its own standard errors away from zero. The standard error comes from
  the same bootstrap, parametric or jackknife replicates. The call stops for
  the whole table, also when the other event times are fine.

  The message names these event times and says what you can do:
  \itemize{
    \item \emph{Drop the units behind the problem.} Often it comes from the
      units first treated in one or a few periods, whose untreated outcomes
      average near zero. The message proposes to drop them only when, in the
      same replicates, every event time that is left is then at least 5
      standard errors from zero. It looks for the fewest treatment dates that
      do so (with many dates, it tries the likely sets and takes the one with
      the fewest units), and gives the code. Run \code{fect()} again on these data. The
      APTT is then about the treated units that are left, not about all of
      them, so say so when you report it.
    \item \emph{Use the ATT}, \code{estimand(fit, "att", "event.time")}, which
      has no denominator.
    \item \emph{Get the point estimates alone} with \code{vartype = "none"}.
  }
  The error has class \code{"fect_aptt_error"} and contains the event times
  (\code{event.time}), their average untreated outcomes (\code{average}) and
  the distances from zero in standard errors (\code{distance}). When dropping
  units helps, it also contains their treatment dates (\code{first.treated})
  and ids (\code{units}):
  \preformatted{units <- tryCatch(estimand(fit, "aptt", "event.time"),
                  fect_aptt_error = function(e) e$units)}

  The cutoff was chosen in simulations by a rule set in advance. With an
  average two standard errors from zero, the standard error of the APTT was
  typically eight times the one implied by the middle half of the draws; with
  an average five standard errors away, 1.1 times. The cutoff is strict: in
  those simulations about four in ten of the event times whose standard error
  was sound also fell below it. It does not check anything else, such as the number of treated units.
}

\section{APTT and log ATT with the parametric bootstrap}{
  With \code{vartype = "parametric"}, each draw simulates the outcomes of the
  treated units and predicts their untreated outcomes again. The APTT and the
  log ATT of a draw use both. Their intervals cover the ratio (or log
  difference) that compares the average outcome under treatment with the
  untreated outcome that the model expects, without the noise of the single
  observations. In simulations with effects between 0 and 90\% of the
  untreated outcome, 91\% to 94\% of the 95\% intervals contained it. They
  contain the ratio to the realized untreated outcomes less often when the
  effect is large: about 75\% at an effect of 90\%.
  These two estimands need \code{fit$Y.boot.tr}, so a parametric fit saved
  before version 2.5.4 has to be refitted.
}

\section{Numerical equality with existing slots}{
  \code{estimand(fit, "att", "event.time")} returns \code{estimate},
  \code{se}, \code{ci.lo}, \code{ci.hi} byte-identical to columns
  \code{ATT}, \code{S.E.}, \code{CI.lower}, \code{CI.upper} of
  \code{fit$est.att}, when default arguments are used. This invariant
  is asserted by package tests.

  \code{estimand(fit, "att", "overall")} returns \code{fit$att.avg} as
  its \code{estimate}, and its \code{se} equals the SE in
  \code{fit$est.avg}, for bootstrap, parametric and jackknife fits,
  weighted or not, whatever the order of the treated units in the panel:
  every replicate is read through its own units
  (\code{fit$colnames.boot}). The exception is a panel with treated cells
  that have no event time (units treated from the first period on that
  leave treatment later): \code{fit$att.avg} and \code{fit$est.avg}
  average those cells too, and \code{estimand()} does so with
  \code{onset = "any"}.
}

\seealso{
  \code{\link{imputed_outcomes}} for the underlying long-form accessor;
  \code{\link{fect}} for the fitting interface.
}

\examples{
\donttest{
library(fect)
data(simdata)
fit <- fect(Y ~ D, data = simdata, index = c("id", "time"),
            method = "fe", force = "two-way",
            se = TRUE, nboots = 50, parallel = FALSE)

## Default: per-event-time ATT (matches fit$est.att numerically).
est <- estimand(fit, "att", "event.time")
head(est)
}
}

\references{
  Chen, Jiafeng, and Jonathan Roth. 2024. "Logs with Zeros? Some Problems
  and Solutions." \emph{Quarterly Journal of Economics} 139 (2):
  891--936.
}
