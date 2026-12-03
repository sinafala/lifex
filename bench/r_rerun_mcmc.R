# Reruns R bayesLife's MCMC of an e0 file with another seed, as MDMx's runs call it (three chains
# in parallel, thin 20, annual), for the R-against-R yardstick of the parity checks.  Only the
# MCMC: no convergence loop, no extra populations, no prediction.
#
# Writes only to <simulation folder> (outside the repository).
# Usage: Rscript --vanilla bench/r_rerun_mcmc.R <simulation folder> <e0 file> <locations file> \
#            <start year> <present year> <iterations> <seed>
suppressPackageStartupMessages(library(bayesLife))
a <- commandArgs(trailingOnly = TRUE)
t <- system.time(run.e0.mcmc(sex = "F", nr.chains = 3, iter = as.integer(a[6]), output.dir = a[1],
                             thin = 20, replace.output = TRUE, annual = TRUE,
                             start.year = as.integer(a[4]), present.year = as.integer(a[5]),
                             wpp.year = 2019, my.e0.file = a[2], my.locations.file = a[3],
                             use.wpp.data = FALSE, seed = as.integer(a[7]), parallel = TRUE,
                             nr.nodes = 3, verbose = FALSE))
cat("MCMC seconds:", t[["elapsed"]], "\n")
