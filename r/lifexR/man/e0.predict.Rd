\name{e0.predict}
\alias{e0.predict}
\alias{e0.predict.extra}
\title{Projections of Life Expectancy, Computed by lifex}
\description{
\pkg{bayesLife}'s \code{\link[bayesLife]{e0.predict}} and \code{\link[bayesLife]{e0.predict.extra}}
for the annual model, with the trajectories drawn by lifex.
}
\usage{
e0.predict(mcmc.set = NULL, end.year = 2100,
    sim.dir = file.path(getwd(), "bayesLife.output"), replace.output = FALSE,
    predict.jmale = TRUE, nr.traj = NULL, thin = NULL, burnin = 10000,
    use.diagnostics = FALSE, save.as.ascii = 0, start.year = NULL, output.dir = NULL,
    subdir = "predictions", low.memory = TRUE, ignore.last.observed = FALSE,
    seed = NULL, verbose = TRUE, ...)

e0.predict.extra(sim.dir = file.path(getwd(), "bayesLife.output"),
    prediction.dir = sim.dir, subdir = "predictions", countries = NULL,
    save.as.ascii = 1000, verbose = TRUE, ...)
}
\arguments{
  \item{mcmc.set, end.year, sim.dir, replace.output, predict.jmale, nr.traj, thin, burnin, use.diagnostics, save.as.ascii, start.year, output.dir, subdir, low.memory, ignore.last.observed, seed, verbose, prediction.dir, countries}{as in \code{\link[bayesLife]{e0.predict}} and \code{\link[bayesLife]{e0.predict.extra}}.}
  \item{...}{passed, as in \pkg{bayesLife}, to \code{\link{e0.jmale.predict}} (lifexR's).}
}
\details{
\pkg{bayesLife}'s code, unchanged but for the loop over the draws of
\code{run.e0.projection.for.all.countries}: for each country lifex draws every trajectory in one
call, in \pkg{bayesLife}'s order.  \pkg{bayesLife}'s code selects the draws, saves
\file{traj_country<code>.rda}, computes the quantiles and writes \file{prediction.rda} and the
summary files.  With \code{lifexR.options(rng = "lifex")} the trajectories come from lifex's
streams, seeded from R's generator (after \code{seed}), one stream per country.

As in \pkg{bayesLife} (bayesLife issue #9), a female trajectory that falls below e0 0 stops the
prediction with \pkg{bayesLife}'s error, except in the year before its last: there its last year
is \code{NaN}, with the warning \dQuote{NAs produced}, and the prediction goes on, its summaries
without the \code{NaN}; the male projection then stops at that country, as \pkg{bayesLife}'s
does.  \code{lifexR.options(fixes = list(lower_bound = c(value, tries)))} bounds the trajectories
instead, and \code{stop_negative_e0 = TRUE} stops the prediction in that last case too.  On a
five-year simulation the functions stop with a message.
}
\value{As in \pkg{bayesLife}: an object of class \code{bayesLife.prediction}, invisibly.}
\seealso{\code{\link[bayesLife]{e0.predict}}, \code{\link{e0.jmale.predict}},
\code{\link{lifexR.options}}}
\examples{
sim.dir <- file.path(tempdir(), "lifexR.example")
m <- run.e0.mcmc(nr.chains = 1, iter = 30, thin = 1, annual = TRUE, output.dir = sim.dir,
                 seed = 1, verbose.iter = 0)
pred <- e0.predict(m, burnin = 10, end.year = 2050, seed = 2, verbose = FALSE)
summary(pred, country = "Japan")
unlink(sim.dir, recursive = TRUE)
}
\keyword{distribution}
\keyword{multivariate}
