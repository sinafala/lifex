\name{lifexR.options}
\alias{lifexR.options}
\title{lifexR's Options}
\description{
Sets or reads lifexR's options, which are kept out of the functions' arguments so that their
signatures stay \pkg{bayesLife}'s.
}
\usage{
lifexR.options(...)
}
\arguments{
  \item{...}{options to set, by name, or one list of them (as returned by an earlier call); none
    returns the current options.}
}
\details{
\describe{
  \item{\code{engine}}{\code{"lifex"} (the default) or \code{"bayesLife"}: with \code{"bayesLife"}
    the seven masked functions call \pkg{bayesLife}'s own, so that the two can be compared in one
    session.}
  \item{\code{rng}}{\code{"lifex"} (the default): lifex's own random streams, seeded from R's
    generator at the start of each chain and each prediction, so that \code{set.seed()} or a
    \code{seed} argument makes a run repeatable, whatever the number of threads; a continued chain
    goes on with its streams where they stood, so a run continued in steps is one run without a
    stop (see \code{\link{continue.e0.mcmc}}).  \code{"R"}:
    R's own generator in \pkg{bayesLife}'s order, so that a sequential run gives
    \pkg{bayesLife}'s results for the same seed (shown on Apple Silicon; the arithmetic of R on
    other systems may differ); the exact kernel and one thread, so slower, and only with
    \code{parallel = FALSE}.  Needs R's default \code{RNGkind()}.}
  \item{\code{threads}}{the number of threads that update the countries in each iteration;
    \code{NULL} (the default) means 1 with \code{parallel = FALSE} and \code{nr.nodes} with
    \code{parallel = TRUE}.  lifexR runs the chains one after the other in one R process; the
    draws do not depend on the number of threads.}
  \item{\code{kernel}}{\code{"fast"} (the default: a country's log-density on the log scale with
    cached terms) or \code{"exact"} (\pkg{bayesLife}'s C code operation by operation; always
    used with \code{rng = "R"}).}
  \item{\code{fixes}}{a named list of fixes, all off by default.  Most repair a published
    behaviour that stops a run or leaves a value missing where the model has an answer; two
    (\code{stop_negative_e0} and \code{gap_ref_year}) are alternatives to a choice
    \pkg{bayesLife} makes on purpose, offered because the MDMx project needed them for its data:
    \describe{
      \item{\code{lower_bound = c(value, tries)}}{a female trajectory below \code{value} is
        redrawn, up to \code{tries} draws in all, then set to \code{value} (bayesLife issue #9,
        where trajectories below 0 stop the prediction);}
      \item{\code{stop_negative_e0 = TRUE}}{a female trajectory below 0 in the year before its
        last stops the prediction.  \pkg{bayesLife} (and lifexR by default) leaves that
        trajectory's last year \code{NaN} with the warning \dQuote{NAs produced} and goes on, its
        summaries without the \code{NaN}; its male projection then stops at that country
        (bayesLife issue #9);}
      \item{\code{gap_ref_year}}{the year of the gap model's covariate in place of 1953
        (bayesLife issue #10);}
      \item{\code{gap_min_e0d75}}{equation 1 of the gap model without its (e0 - 75)+ term when
        fewer population-years than this have it positive; its coefficient is then 0
        (bayesLife issue #11);}
      \item{\code{gap_eq2_sigma_fallback}}{equation 2's sigma when it cannot be estimated (no
        female e0 above 83; bayesLife issue #11); \pkg{bayesLife}'s annual value is 0.3429213;}
      \item{\code{impute_male_beyond_projection = TRUE}}{the male projection fills every male
        year between a country's last male observation and the present year, each with weight 1.
        \pkg{bayesLife} (and lifexR by default) weights the years it fills by a vector with one
        value per projected year, so a country with more years to fill than the prediction
        projects stops the male projection (\dQuote{missing value where TRUE/FALSE needed}; not
        yet reported to \pkg{bayesLife}).}
    }}
  \item{\code{allow.untested}}{\code{TRUE} lets lifexR run with versions of \pkg{bayesLife} and
    \pkg{bayesTFR} other than those it was tested with (5.3-1 and 7.4-5): a later \pkg{bayesLife}
    (lifexR's DESCRIPTION refuses an earlier one) and any other \pkg{bayesTFR}.  lifexR copies
    some of \pkg{bayesLife}'s code and calls its internal functions, so another release may break
    it; each new release of \pkg{bayesLife} or \pkg{bayesTFR} is followed by a lifexR release
    tested with it.}
}
}
\value{The current options (a list) when called without arguments; otherwise the previous
options, invisibly.}
\examples{
lifexR.options()
old <- lifexR.options(engine = "bayesLife")
lifexR.options("engine" = "lifex")
lifexR.options(old)
}
