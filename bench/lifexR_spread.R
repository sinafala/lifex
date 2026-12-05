# One run of the seed-to-seed comparison (lifexR_spread.sh): wpp2019, annual model, 3 chains of
# <iter> iterations (thin 10) by <engine> ("bayesLife" or "lifex") with <seed>, then e0.predict
# (burn-in iter/2, 2,000 trajectories, to 2100, with the male projection).  Writes the female and
# male quantiles to <out>/quantiles.csv.
#   R_LIBS=... Rscript --vanilla bench/lifexR_spread.R <engine> <seed> <iter> <out>
a <- commandArgs(TRUE)
engine <- a[1]; seed <- as.integer(a[2]); iter <- as.integer(a[3]); out <- a[4]
suppressPackageStartupMessages(library(lifexR))
lifexR.options(engine = engine, threads = if (engine == "lifex") 4 else NULL)
sim <- file.path(out, "run")
t0 <- Sys.time()
utils::capture.output({
    m <- run.e0.mcmc(annual = TRUE, nr.chains = 3, iter = iter, thin = 10, output.dir = sim,
                     replace.output = TRUE, seed = seed, verbose.iter = 0)
    t1 <- Sys.time()
    p <- e0.predict(m, burnin = iter %/% 2, nr.traj = 2000, end.year = 2100, seed = seed,
                    verbose = FALSE)
})
t2 <- Sys.time()
q <- function(pred, sex) {
    a <- pred$quantiles
    d <- expand.grid(country = dimnames(a)[[1]] %||% seq_len(dim(a)[1]), quantile = dimnames(a)[[2]],
                     year = dimnames(a)[[3]], stringsAsFactors = FALSE)
    d$country <- rep(pred$mcmc.set$meta$regions$country_code %||% get.countries.table(pred)$code, length.out = nrow(d))
    data.frame(sex = sex, d, e0 = as.vector(a))
}
`%||%` <- function(x, y) if (is.null(x)) y else x
res <- rbind(q(p, "F"), q(get.e0.jmale.prediction(p), "M"))
res$engine <- engine; res$seed <- seed
utils::write.csv(res, file.path(out, "quantiles.csv"), row.names = FALSE)
cat(engine, seed, "mcmc", format(difftime(t1, t0, units = "mins")), "predict", format(difftime(t2, t1, units = "mins")), "\n",
    file = file.path(out, "time.txt"))
unlink(sim, recursive = TRUE)
