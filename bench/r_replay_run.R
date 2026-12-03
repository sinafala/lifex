# One sequential R bayesLife chain for the replay comparison (scoping plan, section 6.4):
# run.e0.mcmc(annual = TRUE, nr.chains = 1, parallel = FALSE, seed = <seed>), so that its random
# numbers come from set.seed(<seed>) in one stream.  Compare with `lifex replay --r-chain
# <simulation folder>/mc1`.
#
# Writes only to <simulation folder> (outside the repository for HMD inputs).
# Usage: Rscript --vanilla bench/r_replay_run.R wpp  <simulation folder> <iter> <thin> <seed>
#        Rscript --vanilla bench/r_replay_run.R file <simulation folder> <iter> <thin> <seed> \
#            <e0 file> <locations file> <start year> <present year> [<lambda.k starting value>]
suppressPackageStartupMessages(library(bayesLife))
a <- commandArgs(trailingOnly = TRUE)
stopifnot(identical(RNGkind()[1:2], c("Mersenne-Twister", "Inversion")))
base <- list(sex = "F", nr.chains = 1, iter = as.integer(a[3]), thin = as.integer(a[4]),
             output.dir = a[2], replace.output = TRUE, annual = TRUE, wpp.year = 2019,
             seed = as.integer(a[5]), parallel = FALSE, verbose = FALSE)
if (a[1] == "wpp") {
    args <- c(base, list(start.year = 1950, present.year = 2020))
} else {
    args <- c(base, list(my.e0.file = a[6], my.locations.file = a[7], start.year = as.integer(a[8]),
                         present.year = as.integer(a[9]), use.wpp.data = FALSE))
    if (length(a) >= 10) args$mcmc.options <- list(lambda.k = list(ini = as.numeric(a[10])))
}
t <- system.time(do.call(run.e0.mcmc, args))
cat("MCMC seconds:", t[["elapsed"]], "\n")
