\name{run.e0.mcmc.extra}
\alias{run.e0.mcmc.extra}
\title{Countries Added to a Run, Computed by lifex}
\description{
\pkg{bayesLife}'s \code{\link[bayesLife]{run.e0.mcmc.extra}} for the annual model: countries
sampled given the world posterior of an existing run, with the updates done by lifex.
}
\usage{
run.e0.mcmc.extra(sim.dir = file.path(getwd(), "bayesLife.output"), countries = NULL,
    my.e0.file = NULL, iter = NULL, thin = 1, burnin = 0, parallel = FALSE,
    nr.nodes = NULL, my.locations.file = NULL, country.overwrites = NULL,
    verbose = FALSE, verbose.iter = 100, ...)
}
\arguments{
  \item{sim.dir, countries, my.e0.file, iter, thin, burnin, my.locations.file, country.overwrites, verbose, verbose.iter}{as in \code{\link[bayesLife]{run.e0.mcmc.extra}}.}
  \item{parallel, nr.nodes}{accepted; lifexR runs the chains one after the other in this R
    process (the added countries are updated one after the other).}
  \item{...}{arguments for snowFT in \pkg{bayesLife}, accepted and ignored.}
}
\details{
lifexR's function is \pkg{bayesLife}'s code, unchanged but for the loop of
\code{e0.mcmc.sampling.extra}, where lifex updates the added countries given the world parameters
that \pkg{bayesLife}'s code picks for each iteration; \pkg{bayesLife}'s code stores every
iteration.  As in \pkg{bayesLife}, every chain's world parameters are picked from chain 1's draws
(bayesLife issue #12), and with \code{my.e0.file} every population of the file outside the
estimation is sampled again (bayesLife issue #19).  On a five-year simulation the function stops
with a message.
}
\value{As in \pkg{bayesLife}: the run (\code{bayesLife.mcmc.set}), invisibly.}
\seealso{\code{\link[bayesLife]{run.e0.mcmc.extra}}, \code{\link{run.e0.mcmc}}}
\examples{
\dontrun{
sim.dir <- file.path(tempdir(), "lifexR.example")
m <- run.e0.mcmc(nr.chains = 2, iter = 30, thin = 1, annual = TRUE, output.dir = sim.dir)
m <- run.e0.mcmc.extra(sim.dir = sim.dir, countries = c(900, 908), burnin = 0)
unlink(sim.dir, recursive = TRUE)
}
}
\keyword{multivariate}
