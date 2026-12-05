# Writes the fixtures of the lifex program's own behaviour where bayesLife defines the answer
# (files cli_*.csv): include code 3 with and without include.hiv.countries, the summaries
# e0.predict stores (quantiles, means and standard deviations of each year's trajectories), and
# run.e0.mcmc.extra's choice of the posterior draws it picks world parameters from.
#
# Run from the repository root:
#   R_LIBS=<a private library with bayesLife 5.3-1> Rscript --vanilla fixtures/make_fixtures_cli.R
#
# Needs R 4.5.3, bayesLife 5.3-1 and bayesTFR 7.4-5.  Data: only the synthetic e0 file of
# make_fixtures.R (fixtures/synth_e0.csv, synth_locations.csv).  Every number is written with 17
# significant digits.
#
# Cases:
#   H  include code 3: the synthetic file with 90002 (code 2) and 90005 (code 0) given code 3, run
#      with include.hiv.countries FALSE and TRUE (one chain of 2 iterations); the run's countries
#      in order, and the populations run.e0.mcmc.extra(my.e0.file = the same file) processes.
#   P  e0.predict's summaries: the prediction of make_fixtures.R (a sequential chain of 200
#      iterations, seed 3; e0.predict(burnin = 100, nr.traj = 40, seed = 9, end.year = 1988)),
#      whose trajectories are fixtures/predict_synth.csv; bayesLife's quantiles and traj.mean.sd.
#   X  run.e0.mcmc.extra's post.idx, unique(round(seq(thin, total.iter, by = thin / mcthin))),
#      on a grid of total.iter, thin and the chains' thin.
#
# Files (CSV, in fixtures/):
#   cli_include3.csv          case, stage (fit or extra), position, country_code, estimation
#   cli_predict_quantiles.csv country_code, year, quantile, value (pred$quantiles)
#   cli_predict_mean_sd.csv   country_code, year, mean, sd (pred$traj.mean.sd)
#   cli_post_idx.csv          total, thin, mcthin, idx (';'-separated)
#   sessionInfo_cli.txt       the R session

suppressPackageStartupMessages(library(bayesLife))
stopifnot(as.character(packageVersion("bayesLife")) == "5.3.1",
          as.character(packageVersion("bayesTFR")) == "7.4.5",
          as.character(getRversion()) == "4.5.3",
          identical(RNGkind()[1:2], c("Mersenne-Twister", "Inversion")))
out <- "fixtures"
if (!dir.exists(out)) stop("run from the repository root")

num <- function(x) ifelse(is.na(x) & !is.nan(x), "NA", sprintf("%.17g", x))
write_fixture <- function(df, path) {
    for (col in names(df)) if (is.numeric(df[[col]]) && !is.integer(df[[col]])) df[[col]] <- num(df[[col]])
    write.csv(df, path, row.names = FALSE, quote = TRUE, na = "NA")
    cat("wrote", path, nrow(df), "rows\n")
}
fx <- function(name) file.path(out, name)

# the synthetic file exactly as bayesLife read it in make_fixtures.R
synth_txt <- read.csv(fx("synth_e0.csv"), colClasses = "character", check.names = FALSE)
tdir <- tempfile(); dir.create(tdir)
locfile <- file.path(tdir, "synth_locations.txt")
locs <- read.csv(fx("synth_locations.csv"), check.names = FALSE)
write.table(locs, locfile, sep = "\t", row.names = FALSE, quote = TRUE)

# ---------------------------------------------------------------------------------------------
# H: include code 3
h_txt <- synth_txt
h_txt$include_code[h_txt$country_code %in% c("90002", "90005")] <- "3"
hfile <- file.path(tdir, "synth_e0_hiv.txt")
write.table(h_txt, hfile, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
hrows <- list()
for (hiv in c(FALSE, TRUE)) {
    sim <- tempfile()
    run.e0.mcmc(sex = "F", nr.chains = 1, iter = 2, thin = 1, output.dir = sim, annual = TRUE,
                start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = hfile,
                my.locations.file = locfile, use.wpp.data = FALSE, seed = 1, parallel = FALSE,
                mcmc.options = list(include.hiv.countries = hiv), verbose = FALSE)
    m <- get.e0.mcmc(sim)
    meta <- m$meta
    case <- if (hiv) "hiv" else "default"
    hrows[[length(hrows) + 1]] <- data.frame(
        case = case, stage = "fit", position = seq_len(meta$nr.countries),
        country_code = as.integer(meta$regions$country_code),
        estimation = seq_len(meta$nr.countries) <= meta$nr.countries.estimation)
    ex <- bayesLife:::e0.mcmc.meta.ini.extra(m, countries = NULL, my.e0.file = hfile,
                                             my.locations.file = locfile, burnin = 0, verbose = FALSE)
    codes <- as.integer(ex$meta$regions$country_code)
    hrows[[length(hrows) + 1]] <- data.frame(
        case = case, stage = "extra", position = seq_along(ex$index),
        country_code = codes[ex$index], estimation = FALSE)
    unlink(sim, recursive = TRUE)
}
write_fixture(do.call(rbind, hrows), fx("cli_include3.csv"))

# ---------------------------------------------------------------------------------------------
# P: e0.predict's summaries, from the run of make_fixtures.R's replay case
e0file <- file.path(tdir, "synth_e0.txt")
write.table(synth_txt, e0file, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
rsim <- tempfile()
run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = rsim, annual = TRUE,
            start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = e0file,
            my.locations.file = locfile, use.wpp.data = FALSE, seed = 3, parallel = FALSE,
            verbose = FALSE)
pred <- e0.predict(mcmc.set = get.e0.mcmc(rsim), end.year = 1988, burnin = 100, nr.traj = 40,
                   seed = 9, predict.jmale = FALSE, replace.output = TRUE, verbose = FALSE)
# the trajectories are the fixture predict_synth.csv: check, so that the summaries belong to them
# (as text: R's parser can miss a 17-digit value by one unit in the last place)
traj_fix <- read.csv(fx("predict_synth.csv"), colClasses = "character")
codes <- as.integer(pred$mcmc.set$meta$regions$country_code)
for (code in codes) {
    tr <- get.e0.trajectories(pred, code)
    f <- traj_fix[traj_fix$country_code == as.character(code), ]
    stopifnot(identical(num(as.vector(tr)), f$value))
}
q <- pred$quantiles
years <- as.integer(dimnames(q)[[3]])
probs <- as.numeric(dimnames(q)[[2]])
qrows <- expand.grid(k = seq_along(probs), t = seq_along(years), c = seq_along(codes))
write_fixture(data.frame(country_code = codes[qrows$c], year = years[qrows$t],
                         quantile = probs[qrows$k], value = q[cbind(qrows$c, qrows$k, qrows$t)]),
              fx("cli_predict_quantiles.csv"))
ms <- pred$traj.mean.sd
mrows <- expand.grid(t = seq_along(years), c = seq_along(codes))
write_fixture(data.frame(country_code = codes[mrows$c], year = years[mrows$t],
                         mean = ms[cbind(mrows$c, 1, mrows$t)], sd = ms[cbind(mrows$c, 2, mrows$t)]),
              fx("cli_predict_mean_sd.csv"))
unlink(rsim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# X: run.e0.mcmc.extra's post.idx (its code, verbatim, on a grid)
post_idx <- function(total.iter, thin, mcthin) {
    thin <- max(thin, mcthin)
    if (thin > mcthin) unique(round(seq(thin, total.iter, by = thin / mcthin))) else 1:total.iter
}
grid <- expand.grid(total = c(7, 50, 101, 1000), thin = c(1, 3, 10, 25), mcthin = c(1, 2, 10))
# a thin above total.iter stops R's seq(); the fixture says "error"
grid$idx <- mapply(function(t, th, m) tryCatch(paste(post_idx(t, th, m), collapse = ";"),
                                                error = function(e) "error"),
                   grid$total, grid$thin, grid$mcthin)
grid$total <- as.integer(grid$total); grid$thin <- as.integer(grid$thin)
grid$mcthin <- as.integer(grid$mcthin)
write_fixture(grid, fx("cli_post_idx.csv"))

unlink(tdir, recursive = TRUE)
writeLines(capture.output(sessionInfo()), fx("sessionInfo_cli.txt"))
