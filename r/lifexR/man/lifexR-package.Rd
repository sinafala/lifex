\name{lifexR-package}
\alias{lifexR-package}
\alias{lifexR}
\docType{package}
\title{bayesLife's Annual Model, Computed by lifex}
\description{
lifexR runs scripts written for the annual model of \pkg{bayesLife} 5.3-1 with the computing done
by lifex, an independent port of the model to Rust.  \code{library(lifexR)} attaches
\pkg{bayesLife} and masks seven of its functions with versions of the same name, arguments and
defaults: \code{\link{run.e0.mcmc}}, \code{\link{continue.e0.mcmc}},
\code{\link{run.e0.mcmc.extra}}, \code{\link{e0.predict}}, \code{\link{e0.predict.extra}},
\code{\link{e0.jmale.estimate}} and \code{\link{e0.jmale.predict}}.  Every other function is
\pkg{bayesLife}'s own.

\strong{lifexR is not bayesLife.}  It is not part of \pkg{bayesLife} and is not endorsed by its
authors.  It uses \pkg{bayesLife}'s own R code for its inputs and outputs and lifex for the
computing.  Please report problems with lifexR to lifex
(\url{https://github.com/sinafala/lifex/issues}), not to \pkg{bayesLife}'s authors, and say that
the run was made with lifexR: a run folder with a file \file{lifexR.json} was.
}
\details{
\pkg{bayesLife}'s R code reads the data, builds the run's \code{meta}, draws the starting values,
stores the draws and writes every output file.  lifexR keeps all of that and replaces only the
three loops where the time goes:
\itemize{
  \item the MCMC sweep, through \pkg{bayesLife}'s own hook \code{mcmc.options$estimation.function}
    (in \code{run.e0.mcmc}, \code{continue.e0.mcmc}) and in a copy of
    \code{e0.mcmc.sampling.extra} (in \code{run.e0.mcmc.extra});
  \item the female e0 trajectories, in a copy of \code{run.e0.projection.for.all.countries};
  \item the gap model (hett's \code{tlm}) and the male trajectories, in copies of
    \code{e0.jmale.estimate} and \code{.do.jmale.predict}.
}
A run made with lifexR is therefore a \pkg{bayesLife} run in every respect but who did the
arithmetic: the same files, folders and objects, written by \pkg{bayesLife}'s code, so that
\pkg{bayesLife}'s readers, plots, maps and tables work on it, and \pkg{bayesLife} alone can read and
continue it.  lifexR adds two files of its own, which \pkg{bayesLife} does not read:
\file{lifexR.json}, lifexR's record of what it ran (the engine, the random numbers, threads, fixes,
versions and times), and, with lifex's random streams, \file{lifexR-streams.json}, where each
chain's streams stand.

\strong{The annual model only.}  \code{annual = FALSE}, \pkg{bayesLife}'s default (the five-year
model), stops with a message; so do the other six functions on a five-year simulation.  Call
\code{bayesLife::run.e0.mcmc()} and the like for the five-year model.  A call written
\code{bayesLife::f()} always runs \pkg{bayesLife}'s own function.

\strong{Random numbers.}  By default lifex draws from its own streams, seeded from R's generator,
so \code{set.seed()} or a \code{seed} argument makes a run repeatable; the results differ from
\pkg{bayesLife}'s as one \pkg{bayesLife} run differs from another with another seed.  A run
continued in steps with \code{\link{continue.e0.mcmc}} stores the draws of one run without a stop:
each chain goes on with its streams where they stood (\file{lifexR-streams.json}).
\code{lifexR.options(rng = "R")} uses R's own generator in \pkg{bayesLife}'s order, so that a
sequential run gives \pkg{bayesLife}'s results for the same seed (shown on Apple Silicon only).

\strong{Settings that lifex has not ported} (\code{e0.jmale.estimate} with \code{estDof.eq1 = FALSE},
other starting values or \code{constant.gap.eq2 = FALSE}; \code{e0.jmale.predict} with
\code{resample.outrange = FALSE}) run \pkg{bayesLife}'s own code for that step, with a one-line
message.

See \code{\link{lifexR.options}} and \code{vignette("lifexR")}.
}
\author{Samuel J. Clark.  The copied R code is \pkg{bayesLife}'s, by Hana Sevcikova, Adrian Raftery
and Jennifer Chunn.  lifex-core, inside the source package, ports code from \pkg{bayesLife},
\pkg{bayesTFR}, \pkg{MortCast}, \pkg{hett}, \pkg{coda} and R, and the reference BLAS routines R
ships; the file \file{COPYRIGHTS} names its copyright holders, who are not involved in lifexR.}
\references{
Raftery, A. E., Chunn, J. L., Gerland, P. and Sevcikova, H. (2013).  Bayesian probabilistic
projections of life expectancy for all countries.  \emph{Demography} 50(3), 777--801.

Raftery, A. E., Lalic, N. and Gerland, P. (2014).  Joint probabilistic projection of female and
male life expectancy.  \emph{Demographic Research} 30, 795--822.
}
\keyword{package}
