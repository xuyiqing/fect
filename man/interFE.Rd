\encoding{UTF-8}
\name{interFE}
\alias{interFE}
\title{Interactive Fixed Effects Models}
\description{Estimating interactive fixed effect models.}
\usage{interFE(formula = NULL, data, Y, X = NULL, W = NULL,
         index, r = 0, force = "two-way",
         se = FALSE, nboots = 500, seed = NULL, 
         tol = 1e-3, max_iteration = 500, 
         binary = FALSE, QR = FALSE, normalize = FALSE)
}
\arguments{
  \item{formula}{an object of class "formula" naming the outcome and the covariates, e.g. \code{Y ~ X1 + X2}. Every term must be a bare column name of \code{data}; other terms, such as \code{log(Y)}, \code{factor(g)} or \code{D:time}, stop with a message that names them. Create such variables as columns first. Intercept terms (\code{+ 0}, \code{- 1}) are accepted and ignored. With a formula, give the covariates in the formula; also passing \code{X} stops.}
  \item{data}{a data frame.}
  \item{Y}{outcome variable.}
  \item{X}{time-varying covariates: a character vector of column names, used when no \code{formula} is given. A covariate absorbed by the model stops with a message that says what absorbs it: one that does not vary over time within units (with unit fixed effects), one that does not vary across units within periods (with time fixed effects), one that does not vary at all (without fixed effects; it is absorbed by the intercept), or one that is the sum of a unit-level and a period-level variable (with unit and time fixed effects).}
  \item{W}{weights.}
  \item{index}{a two-element string vector specifying the unit (group) and time indicators.}
  \item{r}{an integer specifying the number of factors.}
  \item{force}{a string indicating whether unit/time/both fixed effects will be imposed: "none", "unit", "time", or "two-way".}
  \item{se}{logical; if \code{TRUE}, computes bootstrap-based standard errors.}
  \item{nboots}{number of bootstrap runs (ignored if \code{se=FALSE}).}
  \item{seed}{random seed.}
  \item{tol}{tolerance for EM algorithm.}
  \item{max_iteration}{max number of EM iterations.}
  \item{binary}{Not supported in this version: \code{binary = TRUE} stops with a message. Leave it at \code{FALSE} (the default).}
  \item{QR}{logical flag for QR-based factor analysis in probit model (not fully supported).}
  \item{normalize}{logical; if \code{TRUE}, scales outcome/covariates.}
}
\details{
  \code{interFE} estimates interactive fixed effect models as in Bai (2009).
}
\value{
  \item{beta}{estimated coefficients.}
  \item{mu}{estimated grand mean. With \code{force = "none"} and factors, it is the constant that is fitted together with the factors. It can be far from the average outcome, and only its sum with the factor part has a meaning. Its standard error can then be very large; the coefficients of the covariates are not affected.}
  \item{factor}{estimated time-varying factors.}
  \item{lambda}{estimated factor loadings.}
  \item{VNT}{diagonal matrix of r eigenvalues.}
  \item{niter}{number of iterations before convergence.}
  \item{alpha}{estimated unit fixed effects (if imposed).}
  \item{xi}{estimated time fixed effects (if imposed).}
  \item{residuals}{model residuals.}
  \item{sigma2}{residual mean squared error.}
  \item{IC}{information criterion.}
  \item{validX}{logical for whether valid covariates exist.}
  \item{dat.Y}{matrix of outcome data.}
  \item{dat.X}{array of independent variables.}
  \item{Y}{name of the outcome variable.}
  \item{X}{name of time-varying control variables.}
  \item{index}{name of unit/time indicators.}
  \item{est.table}{table of final estimates.}
  \item{est.boot}{matrix of bootstrap results.}
}
\author{
  Licheng Liu; Ye Wang; Yiqing Xu
}
\references{  
  Bai, J. (2009). 
  Panel data models with interactive fixed effects. 
  \emph{Econometrica, 77}(4), 1229-1279.
}
\seealso{
  \code{\link{print.interFE}}, \code{\link{fect}}
}
\examples{
library(fect)
data(simdata)
d <- simdata[-(1:150),] # remove the treated units
out <- interFE(Y ~ X1 + X2, data = d, index=c("id","time"),
               r = 2, force = "two-way", nboots = 50)
}
