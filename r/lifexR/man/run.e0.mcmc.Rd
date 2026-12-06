\name{run.e0.mcmc}
\alias{run.e0.mcmc}
\alias{continue.e0.mcmc}
\title{Running and Continuing bayesLife's MCMC, Computed by lifex}
\description{
\pkg{bayesLife}'s \code{\link[bayesLife]{run.e0.mcmc}} and
\code{\link[bayesLife:run.e0.mcmc]{continue.e0.mcmc}} for the annual model, with the same
arguments, defaults, outputs and returned objects, and the sampling done by lifex.
}
\usage{
run.e0.mcmc(sex = c("Female", "Male"), nr.chains = 3, iter = 160000,
    output.dir = file.path(getwd(), "bayesLife.output"), thin = 10,
    replace.output = FALSE, annual = FALSE, start.year = 1873, present.year = 2020,
    wpp.year = 2019, my.e0.file = NULL, my.locations.file = NULL, use.wpp.data = TRUE,
    constant.variance = FALSE, seed = NULL, parallel = FALSE, nr.nodes = nr.chains,
    compression.type = "None", verbose = FALSE, verbose.iter = 100,
    mcmc.options = NULL, ...)

continue.e0.mcmc(iter, chain.ids = NULL,
    output.dir = file.path(getwd(), "bayesLife.output"), parallel = FALSE,
    nr.nodes = NULL, auto.conf = NULL, verbose = FALSE, verbose.iter = 10, ...)
}
\arguments{
  \item{sex, nr.chains, iter, output.dir, thin, replace.output, start.year, present.year, wpp.year, my.e0.file, my.locations.file, use.wpp.data, constant.variance, seed, compression.type, verbose, verbose.iter, mcmc.options, chain.ids, auto.conf}{as in \pkg{bayesLife}: see \code{\link[bayesLife]{run.e0.mcmc}}.  \code{iter = "auto"} runs \pkg{bayesLife}'s convergence loop, on lifex.  \code{mcmc.options} may not set \code{estimation.function}, which lifexR sets.}
  \item{annual}{must be \code{TRUE}: lifexR implements the annual model only.  \code{FALSE},
    \pkg{bayesLife}'s default, stops with a message; call \code{bayesLife::run.e0.mcmc()} for
    the five-year model.}
  \item{parallel, nr.nodes}{as in \pkg{bayesLife}, \dQuote{use more cores}: lifexR runs the chains
    one after the other in this R process, and \code{parallel = TRUE} updates the countries of
    each iteration on \code{nr.nodes} threads (unless \code{lifexR.options(threads)} is set).
    The draws do not depend on the number of threads.  No snowFT cluster is started.}
  \item{...}{arguments for snowFT in \pkg{bayesLife}, accepted and ignored (with a message);
    \pkg{bayesLife}'s obsolete arguments stop as in \pkg{bayesLife}.}
}
\details{
\pkg{bayesLife}'s own \code{run.e0.mcmc} and \code{continue.e0.mcmc} run, with lifexR's sampler
given to them as \code{mcmc.options$estimation.function}.  \pkg{bayesLife}'s code reads the data,
builds the run's \code{meta}, draws the starting values and stores every draw; lifex runs the
iterations in chunks of \code{buffer.size} stored draws.  When the call ends (also after an error
or an interrupt), lifexR puts \pkg{bayesLife}'s default sampler back into the run's saved
\code{meta}, so that the folder is a plain \pkg{bayesLife} run.  lifexR adds \file{lifexR.json},
its record of the calls, and, with lifex's random streams, \file{lifexR-streams.json}.

\strong{Continuing.}  With lifex's random streams (\code{lifexR.options(rng = "lifex")}, the
default), lifexR writes where each chain's streams stand at the end of the chain to
\file{lifexR-streams.json}, with the chain's seed, iteration, world parameters and country codes.
\code{continue.e0.mcmc} goes on with those streams when they match the chain as \pkg{bayesLife}
stored it, so a run continued in steps stores the draws of one run without a stop (in any R
session, on any number of threads, with \code{chain.ids} too; steps that end at multiples of
\code{thin}).  Otherwise (a run that \pkg{bayesLife} made or advanced, an older lifexR's run, a step
with \code{rng = "R"}, a call stopped part way, populations added by
\code{\link{run.e0.mcmc.extra}}) the chain starts new streams seeded from R's generator, a valid
continuation but other draws; nothing is printed, and \file{lifexR.json} records it.  With
\code{rng = "R"}, R's generator is taken as it is found, as \pkg{bayesLife} does.

What may differ from \pkg{bayesLife}: the speed; the random numbers (unless
\code{lifexR.options(rng = "R")}); the progress lines, printed after each chunk; and
\pkg{bayesLife}'s warnings \dQuote{Maximum iterations reached in rnorm.trunc} and \dQuote{in
rgamma.ltrunc}, which lifexR gives once per chunk with their count rather than once each.
}
\value{As in \pkg{bayesLife}: an object of class \code{bayesLife.mcmc.set}, invisibly.}
\seealso{\code{\link[bayesLife]{run.e0.mcmc}}, \code{\link{lifexR.options}},
\code{\link{run.e0.mcmc.extra}}, \code{\link{e0.predict}}}
\examples{
sim.dir <- file.path(tempdir(), "lifexR.example")
m <- run.e0.mcmc(nr.chains = 1, iter = 30, thin = 1, annual = TRUE, output.dir = sim.dir,
                 seed = 1, verbose.iter = 0)
summary(m, burnin = 10)
m <- continue.e0.mcmc(iter = 20, output.dir = sim.dir, verbose.iter = 0)
\dontrun{
# the five-year model stops with a message
run.e0.mcmc(nr.chains = 1, iter = 30, output.dir = sim.dir, replace.output = TRUE)
}
unlink(sim.dir, recursive = TRUE)
}
\keyword{distribution}
\keyword{multivariate}
