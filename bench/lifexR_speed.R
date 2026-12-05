# Times bayesLife 5.3-1 and lifexR, step by step, on bayesLife's bundled wpp2019, annual model
# (180 estimation countries), for the performance report (docs/plan-packaging.md, section 6).
#
#   R_LIBS=<library with bayesLife 5.3-1 and lifexR> Rscript --vanilla bench/lifexR_speed.R <outdir> [iter]
#
# Steps, each with bayesLife (lifexR.options(engine = "bayesLife")) and lifexR (lifex's streams on
# one and four threads; R's random numbers, rng = "R"):
#   mcmc     run.e0.mcmc(annual = TRUE, nr.chains = 3, iter, thin = 10), chains in sequence (as
#            bayesLife's parallel = FALSE); the time per iteration and per chain of 160,000
#   extra    run.e0.mcmc.extra(countries = c(900, 908), burnin = iter / 2)
#   predict  e0.predict(nr.traj = 2000, end.year = 2100, predict.jmale = FALSE) and
#            e0.jmale.predict, both on the same chains (a lifexR run of 3 x 20,000, thin 10)
# Writes <outdir>/speed.csv and prints it; lifexR's own split of each chain's time (lifex
# against bayesLife's storage) is in each run's lifexR.json.
args <- commandArgs(TRUE)
out <- normalizePath(args[1], mustWork = FALSE)
iter <- if (length(args) > 1) as.integer(args[2]) else 2000L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(lifexR))
stopifnot(as.character(packageVersion("bayesLife")) == "5.3.1")

rows <- list()
timed <- function(step, engine, label, expr) {
    gc()
    t <- system.time(utils::capture.output(suppressWarnings(suppressMessages(force(expr)))))
    rows[[length(rows) + 1]] <<- data.frame(step = step, engine = label, seconds = t[["elapsed"]])
    cat(sprintf("%-8s %-22s %9.1f s\n", step, label, t[["elapsed"]]))
}
configs <- list(
    list(label = "bayesLife", opts = list(engine = "bayesLife"), parallel = FALSE),
    list(label = "lifexR 1 thread", opts = list(engine = "lifex", rng = "lifex"), parallel = FALSE),
    list(label = "lifexR 4 threads", opts = list(engine = "lifex", rng = "lifex"), parallel = TRUE),
    list(label = "lifexR rng = R", opts = list(engine = "lifex", rng = "R"), parallel = FALSE))

for (cf in configs) {
    lifexR.options(cf$opts)
    dir <- file.path(out, gsub("[^a-zA-Z0-9]+", "-", cf$label))
    timed("mcmc", cf$opts$engine, cf$label,
          run.e0.mcmc(annual = TRUE, nr.chains = 3, iter = iter, thin = 10, output.dir = dir,
                      replace.output = TRUE, seed = 1, parallel = cf$parallel, nr.nodes = 4,
                      verbose.iter = 0))
    timed("extra", cf$opts$engine, cf$label,
          run.e0.mcmc.extra(sim.dir = dir, countries = c(900, 908), burnin = iter %/% 2))
}

# the predictions, every engine on the same chains
lifexR.options(engine = "lifex", rng = "lifex")
pdir <- file.path(out, "predict-chains")
utils::capture.output(run.e0.mcmc(annual = TRUE, nr.chains = 3, iter = 20000, thin = 10,
                                  output.dir = pdir, replace.output = TRUE, seed = 2,
                                  parallel = TRUE, nr.nodes = 4, verbose.iter = 0))
for (cf in configs[c(1, 2, 4)]) {
    lifexR.options(cf$opts)
    pred.dir <- file.path(out, paste0("pred-", gsub("[^a-zA-Z0-9]+", "-", cf$label)))
    pred <- NULL
    timed("predict", cf$opts$engine, cf$label,
          pred <- e0.predict(sim.dir = pdir, output.dir = pred.dir, nr.traj = 2000, burnin = 5000,
                             end.year = 2100, predict.jmale = FALSE, replace.output = TRUE,
                             seed = 3, verbose = FALSE))
    timed("male", cf$opts$engine, cf$label,
          e0.jmale.predict(pred, verbose = FALSE))
}

res <- do.call(rbind, rows)
res$iter <- ifelse(res$step %in% c("mcmc"), iter, NA)
base <- res$seconds[res$engine == "bayesLife"][match(res$step, res$step[res$engine == "bayesLife"])]
res$speedup <- round(base / res$seconds, 1)
res$per.chain.160k.hours <- ifelse(res$step == "mcmc", round(res$seconds / 3 / iter * 160000 / 3600, 2), NA)
utils::write.csv(res, file.path(out, "speed.csv"), row.names = FALSE)
print(res, row.names = FALSE)
cat("\n"); print(utils::sessionInfo())
