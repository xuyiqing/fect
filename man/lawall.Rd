\encoding{UTF-8}
\name{lawall}
\docType{data}
\alias{lawall}
\title{Negative identity appeals and donations: a field experiment}
\description{
Data from the preregistered field experiment of Lawall, Turnbull-Dugarte, Foos
and Townsley (2025) with a British political party, restricted to the 71,952
email recipients. In a \eqn{2 \times 2} design, each fundraising email randomly
paired a negative or positive identity appeal with an issue or party identity
cue. The outcome columns are cumulative donations counted from the start of
day \eqn{-7} before the email to day 14 after it. Only the columns used in the
user manual's effect-heterogeneity chapter are kept; the code that builds the
data from the replication archive is in the package source,
\code{data-raw/lawall.R}.
}
\usage{data(lawall)}
\format{A data frame with 71,952 rows and 32 columns:
\describe{
  \item{id}{recipient identifier}
  \item{negative}{1 if the email made a negative identity appeal, 0 if positive}
  \item{issue}{1 if the email used an issue identity cue, 0 if a party identity cue}
  \item{block}{baseline covariate (source variable \code{block})}
  \item{member}{baseline covariate (source variable \code{dem_member})}
  \item{fundraiser}{baseline covariate (source variable \code{dem_fundraiser})}
  \item{membership_amount}{baseline covariate (source variable \code{dem_membership_amount_num})}
  \item{volunteer}{baseline covariate (source variable \code{dem_pret.volunteer})}
  \item{donor_1yr}{baseline covariate (source variable \code{pret_donor1year})}
  \item{double_ask}{design variable (source variable \code{treat_dblask})}
  \item{region}{region (source variable \code{dem_region}), a factor}
  \item{don_m7}{cumulative donations from the start of day -7 to day -7}
  \item{don_m6}{cumulative donations from the start of day -7 to day -6}
  \item{don_m5}{cumulative donations from the start of day -7 to day -5}
  \item{don_m4}{cumulative donations from the start of day -7 to day -4}
  \item{don_m3}{cumulative donations from the start of day -7 to day -3}
  \item{don_m2}{cumulative donations from the start of day -7 to day -2}
  \item{don_m1}{cumulative donations from the start of day -7 to day -1}
  \item{don_1}{cumulative donations from the start of day -7 to day 1 after the email}
  \item{don_2}{cumulative donations from the start of day -7 to day 2 after the email}
  \item{don_3}{cumulative donations from the start of day -7 to day 3 after the email}
  \item{don_4}{cumulative donations from the start of day -7 to day 4 after the email}
  \item{don_5}{cumulative donations from the start of day -7 to day 5 after the email}
  \item{don_6}{cumulative donations from the start of day -7 to day 6 after the email}
  \item{don_7}{cumulative donations from the start of day -7 to day 7 after the email}
  \item{don_8}{cumulative donations from the start of day -7 to day 8 after the email}
  \item{don_9}{cumulative donations from the start of day -7 to day 9 after the email}
  \item{don_10}{cumulative donations from the start of day -7 to day 10 after the email}
  \item{don_11}{cumulative donations from the start of day -7 to day 11 after the email}
  \item{don_12}{cumulative donations from the start of day -7 to day 12 after the email}
  \item{don_13}{cumulative donations from the start of day -7 to day 13 after the email}
  \item{don_14}{cumulative donations from the start of day -7 to day 14 after the email}}
}
\source{
Lawall, Katharina; Turnbull-Dugarte, Stuart J.; Foos, Florian; Townsley,
Joshua, 2023, "Replication Data for: Negative Political Identities and Costly
Political Action", Harvard Dataverse, \doi{10.7910/DVN/LFT8R2}, file
\code{fieldexpdata.csv}. License: CC0 1.0.
}
\references{
Lawall, K., Turnbull-Dugarte, S. J., Foos, F., and Townsley, J. (2025).
"Negative Political Identities and Costly Political Action." \emph{The Journal
of Politics}, 87(1), 291--305.
}
\keyword{datasets}
