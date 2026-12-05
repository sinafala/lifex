\name{e0.jmale.estimate}
\alias{e0.jmale.estimate}
\alias{e0.jmale.predict}
\title{The Joint Female-Male Gap Model, Computed by lifex}
\description{
\pkg{bayesLife}'s \code{\link[bayesLife:joint.male.estimate]{e0.jmale.estimate}} and
\code{\link[bayesLife:joint.male.predict]{e0.jmale.predict}} for the annual model: the gap model
fitted, and male e0 projected from the female trajectories, by lifex.
}
\usage{
e0.jmale.estimate(mcmc.set, countries.index = NULL, estDof.eq1 = TRUE,
    start.eq1 = list(dof = 2), max.e0.eq1 = 83, estDof.eq2 = TRUE,
    start.eq2 = list(dof = 2), constant.gap.eq2 = TRUE, include.suppl.gap = FALSE,
    my.e0.file = NULL, my.locations.file = NULL, verbose = FALSE)

e0.jmale.predict(e0.pred, estimates = NULL, gap.lim = c(0, 18),
    max.e0.eq1.pred = 86, my.e0.file = NULL, my.locations.file = NULL,
    save.as.ascii = 1000, resample.outrange = TRUE, verbose = TRUE, ...)
}
\arguments{
  \item{mcmc.set, countries.index, max.e0.eq1, estDof.eq2, start.eq2, include.suppl.gap, my.e0.file, my.locations.file, verbose, e0.pred, estimates, gap.lim, max.e0.eq1.pred, save.as.ascii}{as in \pkg{bayesLife}.}
  \item{estDof.eq1, start.eq1, constant.gap.eq2}{as in \pkg{bayesLife}.  lifex fits equation 1 by
    hett's \code{tlm} with the degrees of freedom estimated from \code{start.eq1 = list(dof = d)},
    and equation 2 as a constant gap; with other values \pkg{bayesLife}'s own
    \code{e0.jmale.estimate} runs, with a message.}
  \item{resample.outrange}{as in \pkg{bayesLife}; with \code{FALSE} the male projection runs
    \pkg{bayesLife}'s own code, with a message.}
  \item{...}{passed, as in \pkg{bayesLife}, to \code{e0.jmale.estimate}.}
}
\details{
\pkg{bayesLife}'s code prepares the data and writes the outputs.  In \code{e0.jmale.estimate}
lifex replaces hett's \code{tlm} (the same estimates as R's, bit for bit on Apple Silicon, from the
design matrix R builds); with \code{verbose = TRUE} lifexR prints the fitted coefficients, scale
and degrees of freedom rather than hett's summary.  In the male projection lifex draws each
country's trajectories in one call, in \pkg{bayesLife}'s order.  The fixes \code{gap_ref_year},
\code{gap_min_e0d75} and \code{gap_eq2_sigma_fallback} of \code{\link{lifexR.options}} change
the gap model as their names say; all are off by default.
}
\value{As in \pkg{bayesLife}: \code{e0.jmale.estimate} returns the estimates (a list with
\code{eq1} and \code{eq2}); \code{e0.jmale.predict} the female prediction with its
\code{joint.male} part, invisibly.}
\seealso{\code{\link[bayesLife:joint.male.estimate]{bayesLife::e0.jmale.estimate}},
\code{\link{e0.predict}}}
\examples{
sim.dir <- file.path(tempdir(), "lifexR.example")
m <- run.e0.mcmc(nr.chains = 1, iter = 30, thin = 1, annual = TRUE, output.dir = sim.dir,
                 seed = 1, verbose.iter = 0)
est <- e0.jmale.estimate(m)
str(est)
unlink(sim.dir, recursive = TRUE)
}
\keyword{models}
