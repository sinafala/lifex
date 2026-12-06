# One R run of the performance report (bench/perf_report.sh): bayesLife's bundled wpp2019, annual
# model, with bayesLife's defaults for the MCMC (3 chains of <iter> iterations, thin 10), then
# e0.predict (burn-in 10,000, or half the chain if shorter; 2,000 trajectories; to 2100) and the male
# projection as e0.predict makes it (e0.jmale.predict with save.as.ascii = 0), each step timed by
# the wall clock.  Writes <out>/time.csv, <out>/quantiles.csv (female and male) and the run folder
# <out>/run.
#
#   R_LIBS=<library with bayesLife 5.3-1 and lifexR> Rscript --vanilla bench/perf_run.R \
#       <label> <engine> <rng> <cores> <seed> <iter> <out>
#
# <engine> is "bayesLife" (lifexR.options(engine = "bayesLife"): bayesLife's own functions) or
# "lifex"; <rng> "lifex" or "R" (lifex engine only); <cores> 1 runs the chains one after another
# (parallel = FALSE), more runs them with parallel = TRUE and nr.nodes = <cores> (bayesLife: a snowFT
# cluster of that many R processes; lifexR: that many threads in this process).
a <- commandArgs(TRUE)
label <- a[1]; engine <- a[2]; rng <- a[3]; cores <- as.integer(a[4]); seed <- as.integer(a[5])
iter <- as.integer(a[6]); out <- a[7]
suppressPackageStartupMessages(library(lifexR))
stopifnot(as.character(packageVersion("bayesLife")) == "5.3.1")
lifexR.options(engine = engine, rng = rng)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sim <- file.path(out, "run")
burnin <- min(10000L, iter %/% 2L)

rows <- list()
timed <- function(step, expr) {
    gc()
    t0 <- proc.time()[["elapsed"]]
    utils::capture.output(val <- suppressMessages(expr))
    s <- proc.time()[["elapsed"]] - t0
    rows[[length(rows) + 1]] <<- data.frame(label = label, engine = engine, rng = rng, cores = cores,
                                            seed = seed, iter = iter, step = step, seconds = s)
    cat(sprintf("%s  %-8s %10.1f s\n", format(Sys.time(), "%H:%M:%S"), step, s))
    val
}

m <- timed("mcmc", run.e0.mcmc(annual = TRUE, nr.chains = 3, iter = iter, thin = 10,
                               output.dir = sim, replace.output = TRUE, seed = seed,
                               parallel = cores > 1, nr.nodes = cores, verbose.iter = 0))
p <- timed("predict", e0.predict(m, burnin = burnin, nr.traj = 2000, end.year = 2100,
                                 predict.jmale = FALSE, replace.output = TRUE, seed = seed,
                                 verbose = FALSE))
pm <- timed("male", e0.jmale.predict(p, save.as.ascii = 0, verbose = FALSE))
utils::write.csv(do.call(rbind, rows), file.path(out, "time.csv"), row.names = FALSE)

q <- function(pred, sex) {
    x <- pred$quantiles
    codes <- get.countries.table(pred)$code
    stopifnot(length(codes) == dim(x)[1])
    d <- expand.grid(country = codes, quantile = as.numeric(dimnames(x)[[2]]),
                     year = as.integer(dimnames(x)[[3]]))
    data.frame(sex = sex, d, e0 = as.vector(x))
}
res <- rbind(q(p, "F"), q(get.e0.jmale.prediction(pm), "M"))
utils::write.csv(res, file.path(out, "quantiles.csv"), row.names = FALSE)
writeLines(utils::capture.output(print(utils::sessionInfo())), file.path(out, "sessionInfo.txt"))
