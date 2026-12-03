# Times R bayesLife's MCMC for the lifex benchmark: run.e0.mcmc(annual = TRUE), one chain,
# parallel = FALSE, thin 20, no profiler, as MDMx calls it.  The cost per iteration is the
# difference between a run of `iter` iterations and one of `iter0`, divided by the difference in
# iterations, so that the set-up (reading and preparing the data, storing the meta) cancels.
#
# It reads its inputs at run time and writes only to <outdir> (keep it outside the repository: an
# HMD input must not enter it).
#
# Usage, from the repository root:
#   Rscript --vanilla bench/r_time_mcmc.R wpp  <outdir> <iter> <iter0> [seed]
#   Rscript --vanilla bench/r_time_mcmc.R file <outdir> <iter> <iter0> <e0 file> <locations file> \
#           <start year> <present year> [seed]
# `wpp` uses bayesLife's bundled wpp2019 data (1950-2020); `file` a my.e0.file and
# my.locations.file (tab-separated, as bayesLife reads them) with use.wpp.data = FALSE.

suppressPackageStartupMessages(library(bayesLife))
args <- commandArgs(trailingOnly = TRUE)
case <- args[1]; out <- args[2]; iter <- as.integer(args[3]); iter0 <- as.integer(args[4])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (case == "wpp") {
    seed <- if (length(args) >= 5) as.integer(args[5]) else 1L
    base <- list(annual = TRUE, wpp.year = 2019, start.year = 1950, present.year = 2020)
} else if (case == "file") {
    seed <- if (length(args) >= 9) as.integer(args[9]) else 1L
    base <- list(annual = TRUE, wpp.year = 2019, my.e0.file = args[5], my.locations.file = args[6],
                 start.year = as.integer(args[7]), present.year = as.integer(args[8]),
                 use.wpp.data = FALSE)
} else stop("case must be wpp or file")

one <- function(n) {
    sim <- file.path(out, paste0("sim-", case, "-", n))
    a <- c(base, list(sex = "F", nr.chains = 1, iter = n, thin = 20, output.dir = sim,
                      replace.output = TRUE, seed = seed, parallel = FALSE, verbose = FALSE))
    t <- system.time(m <- do.call(run.e0.mcmc, a))[["elapsed"]]
    C <- m$meta$nr.countries
    nobs <- sum(!is.na(m$meta$d.ct))
    unlink(sim, recursive = TRUE)
    c(seconds = t, countries = C, gains = nobs)
}
r0 <- one(iter0)
r1 <- one(iter)
per_iter <- (r1[["seconds"]] - r0[["seconds"]]) / (iter - iter0)
res <- data.frame(case = case, iter = iter, iter0 = iter0, seconds = r1[["seconds"]],
                  seconds0 = r0[["seconds"]], countries = r1[["countries"]], gains = r1[["gains"]],
                  ms_per_iteration = per_iter * 1e3,
                  us_per_country_iteration = per_iter / r1[["countries"]] * 1e6,
                  load1 = as.numeric(strsplit(system("sysctl -n vm.loadavg", intern = TRUE), " ")[[1]][2]))
write.csv(res, file.path(out, paste0("r-timing-", case, ".csv")), row.names = FALSE)
print(res)
writeLines(capture.output(sessionInfo()), file.path(out, paste0("r-sessionInfo-", case, ".txt")))
