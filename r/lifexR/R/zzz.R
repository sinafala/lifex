# Loading lifexR.
#
# The functions copied from bayesLife (R/bayesLife-copies.R) run in an environment whose parent
# is bayesLife's namespace, so that their code is bayesLife's, unchanged but for the lines marked
# '# lifexR': they find bayesLife's internal functions under their own names, and lifexR's copies
# (and helpers) where bayesLife's code calls one of the copied functions.

.lx_copied <- c("run.e0.mcmc.extra", "e0.mcmc.run.chain.extra", "e0.mcmc.sampling.extra",
                "e0.predict", "e0.predict.extra", "run.e0.projection.for.all.countries",
                "make.e0.prediction", "e0.jmale.estimate", "e0.jmale.predict",
                ".do.e0.jmale.predict.extra", ".do.jmale.predict")

.onLoad <- function(libname, pkgname) {
    ns <- asNamespace(pkgname)
    lxenv <- new.env(parent = asNamespace("bayesLife"))
    for (name in ls(ns, all.names = TRUE)) {
        f <- get(name, envir = ns)
        if (!is.function(f)) next
        if (name %in% .lx_copied) {
            environment(f) <- lxenv
            assign(name, f, envir = ns)
        }
        assign(name, f, envir = lxenv)
    }
    invisible()
}

.onAttach <- function(libname, pkgname) {
    packageStartupMessage(
        "lifexR ", utils::packageVersion("lifexR"), ": bayesLife's annual model, computed by lifex.\n",
        "lifexR is not bayesLife. It is not part of bayesLife and is not endorsed by its authors.\n",
        "It uses bayesLife's own R code for its inputs and outputs and lifex, an independent port\n",
        "to Rust, for the computing. Please report problems with lifexR to lifex, not to\n",
        "bayesLife's authors.")
    have <- c(bayesLife = as.character(utils::packageVersion("bayesLife")),
              bayesTFR = as.character(utils::packageVersion("bayesTFR")))
    if (any(have != .lx_tested))
        packageStartupMessage("lifexR was tested with bayesLife 5.3-1 and bayesTFR 7.4-5; ",
                              "bayesLife ", have[1], " and bayesTFR ", have[2], " are installed ",
                              "(see lifexR.options(allow.untested)).")
}
