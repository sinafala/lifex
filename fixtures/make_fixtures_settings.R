# Writes the fixtures of lifex's settings (files settings_*.csv): bayesLife's options and per-country
# bounds set by the user, the constant-variance option, supplemental data and the populations added
# after the world fit with their own bounds.
#
# Run from the repository root:
#   R_LIBS=<a private library with bayesLife 5.3-1> Rscript --vanilla fixtures/make_fixtures_settings.R
#
# Needs R 4.5.3, bayesLife 5.3-1 and bayesTFR 7.4-5.  Data: only the synthetic e0 file of
# make_fixtures.R (fixtures/synth_e0.csv, synth_locations.csv) and synthetic supplemental values
# made here with a fixed seed.  Every number is written with 17 significant digits.
#
# Each case is an R run of the annual model with sequential chains, so that lifex's replay mode
# can follow it draw by draw:
#   O  mcmc.options changing every setting lifex reads, and country.overwrites (one chain)
#   C  constant.variance = TRUE (one chain), and e0.predict from its chain
#   S  supplemental data before the e0 file's first year (one chain).  bayesLife reads supplemental
#      data only from WPP 2022 or later; here bayesLife's own functions build them from a synthetic
#      table (bayesTFR's .get.suppl.matrix.and.regions and bayesLife's .do.part.e0.mcmc.meta.ini),
#      through the hook mcmc.options$meta.ini.fun, so that the run's meta is the one a WPP run
#      with supplemental data would have.
#   X  country.overwrites in the world fit (two chains) and in run.e0.mcmc.extra
#
# Files (CSV, in fixtures/):
#   settings_default_options.csv   e0mcmc.options(annual = TRUE) flattened (name, values joined by ';')
#   settings_opt_changes.csv       case O's changes, flattened the same way
#   settings_opt_options.csv       e0mcmc.options(annual = TRUE) after them, flattened
#   settings_opt_overwrites.csv    case O's country.overwrites (R's column names, NA = not set)
#   settings_{opt,cv,suppl}_dldata.csv   the prepared data (get.DLdata.for.estimation), with a
#                                  column saying which gains are supplemental
#   settings_{opt,cv,suppl}_summary.csv  counts and psi.shape
#   settings_{opt,cv,suppl,extra}_bounds.csv  meta$country.bounds (for X, after the extra step)
#   settings_{opt,cv,suppl}_chain.csv    the chain, every draw (R writes 15 digits)
#   settings_cv_predict.csv, settings_cv_predict_reconstructed.csv
#                                  e0.predict from case C's chain (seed 9, burn-in 100, nr.traj 40)
#   settings_suppl_e0.csv          case S's supplemental table, in the e0 file's layout
#   settings_extra_overwrites.csv  case X's two country.overwrites (column 'step': fit or extra)
#   settings_extra_chain.csv       case X: both chains' world draws and the processed populations'
#                                  draws after run.e0.mcmc.extra
#   sessionInfo_settings.txt       the R session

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

# The synthetic e0 file exactly as make_fixtures.R gave it to bayesLife: its fields are the
# 15-digit strings that bayesLife read, so they are written back unchanged.
synth_txt <- read.csv(fx("synth_e0.csv"), colClasses = "character", check.names = FALSE)
tdir <- tempfile(); dir.create(tdir)
e0file <- file.path(tdir, "synth_e0.txt"); locfile <- file.path(tdir, "synth_locations.txt")
write.table(synth_txt, e0file, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
locs <- read.csv(fx("synth_locations.csv"), check.names = FALSE)
write.table(locs, locfile, sep = "\t", row.names = FALSE, quote = TRUE)

# bayesLife's options flattened to lifex's names: nested names joined by '.', a vector's values
# joined by ';'.  Functions and strings are not settings lifex reads; country.overwrites is a table
# of its own.
flatten <- function(x, prefix = NULL) {
    res <- list()
    for (nm in names(x)) {
        v <- x[[nm]]
        key <- if (is.null(prefix)) nm else paste(prefix, nm, sep = ".")
        if (key == "country.overwrites") next
        if (is.list(v)) res <- c(res, flatten(v, key))
        else if (is.numeric(v) || is.logical(v)) res[[key]] <- as.numeric(v)
    }
    res
}
flat_df <- function(fl) data.frame(name = names(fl),
                                   values = vapply(fl, function(v) paste(num(v), collapse = ";"), ""))

# Reads a chain's world and country draws (every stored draw) into one long table.
wn <- c(paste0("Triangle_", 1:4), "k", "z", paste0("lambda_", 1:4), "lambda.k", "lambda.z", "omega")
cn <- c(paste0("Triangle.c_", 1:4), "k.c", "z.c")
chain_rows <- function(sim, ch, codes, world = TRUE) {
    rd <- function(f) as.matrix(read.table(file.path(sim, paste0("mc", ch), f)))
    rows <- list()
    if (world) {
        w <- cbind(rd("Triangle.txt"), rd("k.txt"), rd("z.txt"), rd("lambda.txt"), rd("lambda.k.txt"),
                   rd("lambda.z.txt"), rd("omega.txt"))
        rows[[1]] <- data.frame(chain = ch, draw = rep(seq_len(nrow(w)), each = 13), country_code = NA_integer_,
                                name = rep(wn, nrow(w)), value = as.vector(t(w)))
    }
    for (code in codes) {
        cm <- cbind(rd(paste0("Triangle.c_country", code, ".txt")), rd(paste0("k.c_country", code, ".txt")),
                    rd(paste0("z.c_country", code, ".txt")))
        rows[[length(rows) + 1]] <- data.frame(chain = ch, draw = rep(seq_len(nrow(cm)), each = 6),
                                               country_code = as.integer(code), name = rep(cn, nrow(cm)),
                                               value = as.vector(t(cm)))
    }
    do.call(rbind, rows)
}

# The prepared data as the sampler reads them, the bounds and the counts.
dump_meta <- function(meta, prefix) {
    C <- meta$nr.countries
    codes <- meta$regions$country_code
    DL <- bayesLife:::get.DLdata.for.estimation(meta, 1:C)
    S <- meta$suppl.data
    dl <- do.call(rbind, lapply(seq_len(C), function(i) {
        d <- DL[[i]]
        if (ncol(d) == 0) return(NULL)
        yr <- as.integer(rownames(meta$d.ct)[which(!is.na(meta$d.ct[, i]))])
        supp <- rep(0L, length(yr))
        if (!is.null(S$e0.matrix)) {
            # get.DLdata.for.estimation appends each supplemental column's gains to its country
            for (j in which(S$index.to.all.countries == i)) {
                idx <- which(!is.na(S$d.ct[, j]))
                yr <- c(yr, as.integer(rownames(S$e0.matrix)[idx]))
                supp <- c(supp, rep(1L, length(idx)))
            }
        }
        stopifnot(length(yr) == ncol(d))
        data.frame(country_code = codes[i], year = yr, supplemental = supp, e0 = d["e0", ],
                   dct = d["dct", ], loess = d["loess", ], row.names = NULL)
    }))
    write_fixture(dl, fx(paste0("settings_", prefix, "_dldata.csv")))
    write_fixture(data.frame(key = c("nr_countries", "nr_countries_estimation", "observations", "psi_shape"),
                             value = c(C, meta$nr.countries.estimation, sum(sapply(DL, ncol)),
                                       bayesLife:::get.psi.shape(DL, C))),
                  fx(paste0("settings_", prefix, "_summary.csv")))
    write_fixture(cbind(country_code = codes, as.data.frame(meta$country.bounds)),
                  fx(paste0("settings_", prefix, "_bounds.csv")))
}

run_one <- function(sim, seed, ...) {
    run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = sim, annual = TRUE,
                start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = e0file,
                my.locations.file = locfile, use.wpp.data = FALSE, seed = seed, parallel = FALSE,
                verbose = FALSE, ...)
}

write_fixture(flat_df(flatten(e0mcmc.options(annual = TRUE))), fx("settings_default_options.csv"))

# ---------------------------------------------------------------------------------------------
# O: the settings lifex reads changed (all but most starting values and omega's slice width,
# which bayesLife's Gibbs step for omega does not use), and per-country bounds.  Two world
# starting values are given; T2 = 60 takes the D's sum above the new limit 90, so bayesLife
# scales them.  The others are the midpoints of their starting ranges (one chain).
changes <- list(
    a = c(13, 41.5, 9, 22.5, 0.5, 0.13), delta = c(12, 8, 13, 5.5, 0.5, 0.015),
    tau = c(19, 22, 15, 21, 0.6, 0.05),
    Triangle = list(ini = list(T2 = 60), ini.low = c(12, 28, 1, 12), ini.up = c(28, 48, 9, 28),
                    prior.low = c(0.5, 1, 0.1, 0.5), prior.up = c(90, 95, 45, 95),
                    slice.width = c(8, 8, 8, 8)),
    k = list(ini.low = 0.5, ini.up = 0.9, prior.low = 0.01, prior.up = 1.8),
    z = list(ini.low = 0.002, ini.up = 0.12, prior.low = 0.0005, prior.up = 0.125, slice.width = 0.8),
    lambda = list(ini = list(T3 = 0.05), ini.low = rep(0.02, 4), ini.up = rep(0.08, 4),
                  slice.width = rep(0.15, 4)),
    lambda.k = list(ini.low = 0.4, ini.up = 0.9),
    lambda.z = list(ini.low = 2, ini.up = 30, slice.width = 12),
    omega = list(ini.low = 0.2, ini.up = 4),
    Triangle.c = list(ini.norm = list(mean = c(18, 40, 6, 19), sd = c(2.5, 2.5, 1.5, 2.5)),
                      prior.low = c(1, 0, 0, 0), prior.up = c(90, 100, 45, 100), slice.width = c(9, 9, 9, 9)),
    k.c = list(ini.norm = c(mean = 0.7, sd = 0.35), prior.low = 0.02, prior.up = 1.9, slice.width = 1.5),
    z.c = list(ini.norm = c(mean = 0.12, sd = 0.03), prior.low = 0.001, prior.up = 0.125,
               slice.width = 0.9),
    nu = 5, dl.p1 = 8, dl.p2 = 10, sumTriangle.lim = c(25, 90), outliers = c(-4, 4.5))
# a country not in the run (ignored), and 90001 twice (the later row wins)
overwrites <- data.frame(country_code = c(90001, 90003, 99999, 90001),
                         Triangle_1.c.prior.low = c(5, NA, 50, NA),
                         k.c.prior.up = c(1.2, NA, NA, 1.1),
                         z.c.prior.up = c(NA, 0.1, NA, NA), check.names = FALSE)
write_fixture(flat_df(flatten(changes)), fx("settings_opt_changes.csv"))
write_fixture(overwrites, fx("settings_opt_overwrites.csv"))
using.bayesLife()
e0mcmc.options(changes, annual = TRUE)
write_fixture(flat_df(flatten(e0mcmc.options(annual = TRUE))), fx("settings_opt_options.csv"))
using.bayesLife()

osim <- tempfile()
om <- run_one(osim, 11, mcmc.options = c(changes, list(country.overwrites = overwrites)))
using.bayesLife()
stopifnot(om$meta$country.bounds$k.c.prior.up[["90001"]] == 1.1,
          om$meta$country.bounds$z.c.prior.up[["90003"]] == 0.1)
dump_meta(om$meta, "opt")
write_fixture(chain_rows(osim, 1, om$meta$regions$country_code), fx("settings_opt_chain.csv"))
unlink(osim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# C: constant variance, and a prediction from its chain
csim <- tempfile()
cm <- run_one(csim, 12, constant.variance = TRUE)
using.bayesLife()
stopifnot(isTRUE(cm$meta$constant.variance))
dump_meta(cm$meta, "cv")
write_fixture(chain_rows(csim, 1, cm$meta$regions$country_code), fx("settings_cv_chain.csv"))
pred <- e0.predict(mcmc.set = get.e0.mcmc(csim), end.year = 1988, burnin = 100, nr.traj = 40,
                   seed = 9, predict.jmale = FALSE, replace.output = TRUE, verbose = FALSE)
pr <- do.call(rbind, lapply(cm$meta$regions$country_code, function(code) {
    tr <- get.e0.trajectories(pred, code)
    data.frame(country_code = code, year = rep(as.integer(rownames(tr)), ncol(tr)),
               traj = rep(seq_len(ncol(tr)), each = nrow(tr)), value = as.vector(tr))
}))
write_fixture(pr, fx("settings_cv_predict.csv"))
rec <- pred$e0.matrix.reconstructed
write_fixture(data.frame(country_code = rep(as.integer(colnames(rec)), each = nrow(rec)),
                         year = rep(as.integer(rownames(rec)), ncol(rec)), value = as.vector(rec)),
              fx("settings_cv_predict_reconstructed.csv"))
unlink(csim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# S: supplemental data, 1880-1899, before the e0 file's first year (1900), with start.year 1880.
# Rows in another order than the file's; 90002's main data start late, so its last supplemental
# gain (to 1900) is missing; 90003's last.observed (1897) hides its last two years; 90004's row
# is all missing (bayesTFR drops it); 90005 is left out of the run and 90008 is not in it (both
# ignored); 90007 has no row.  Gaps and two outlying gains.
set.seed(301)
syears <- 1880:1899
scodes <- c(90006, 90001, 90002, 90003, 90004, 90005, 90008)
suppl <- data.frame(country_code = scodes, country = paste("Synthetic", scodes - 90000), include_code = 0L,
                    last.observed = c(1899, 1899, 1899, 1897, 1899, 1899, 1899), check.names = FALSE)
first_main <- suppressWarnings(as.numeric(synth_txt[["1900"]][match(scodes, as.numeric(synth_txt$country_code))]))
for (y in syears) suppl[[as.character(y)]] <- NA_real_
for (i in seq_along(scodes)) {
    end <- if (is.na(first_main[i])) 45 else first_main[i]
    e <- end - rev(cumsum(rnorm(length(syears), 0.35, 0.5)))
    suppl[i, as.character(syears)] <- e
}
suppl[suppl$country_code == 90001, c("1887", "1893")] <- NA
suppl[suppl$country_code == 90001, "1890"] <- suppl[suppl$country_code == 90001, "1890"] + 6
suppl[suppl$country_code == 90006, "1885"] <- suppl[suppl$country_code == 90006, "1885"] - 7
suppl[suppl$country_code == 90003, as.character(1880:1889)] <- NA
suppl[suppl$country_code == 90004, as.character(syears)] <- NA
# 15 significant digits, as for the e0 file (bayesLife reads them back exactly)
for (y in as.character(syears)) {
    v <- suppl[[y]]; ok <- !is.na(v)
    v[ok] <- as.numeric(sprintf("%.15g", v[ok]))
    suppl[[y]] <- v
}
supp_out <- suppl
names(supp_out)[names(supp_out) == "country"] <- "name"
write_fixture(supp_out, fx("settings_suppl_e0.csv"))

add_suppl <- function(meta) {
    smr <- bayesTFR:::.get.suppl.matrix.and.regions(list(suppl.data.object = list(data = suppl)),
                                                    list(regions = meta$regions),
                                                    data.frame(country_code = suppl$country_code),
                                                    meta$start.year, meta$present.year, annual = TRUE)
    data <- list(e0.matrix = meta$e0.matrix, e0.matrix.all = meta$e0.matrix.all, regions = meta$regions,
                 regionsDT = meta$regionsDT, nr.countries.estimation = meta$nr.countries.estimation,
                 suppl.data = bayesTFR:::.get.suppl.data.list(smr, matrix.name = "e0.matrix"))
    part <- bayesLife:::.do.part.e0.mcmc.meta.ini(data, meta)
    for (n in names(part)) meta[[n]] <- part[[n]]
    meta
}
ssim <- tempfile()
sm <- run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = ssim, annual = TRUE,
                  start.year = 1880, present.year = 1958, wpp.year = 2019, my.e0.file = e0file,
                  my.locations.file = locfile, use.wpp.data = FALSE, seed = 13, parallel = FALSE,
                  verbose = FALSE, mcmc.options = list(meta.ini.fun = add_suppl))
using.bayesLife()
stopifnot(identical(as.integer(rownames(sm$meta$suppl.data$e0.matrix)), syears),
          identical(rownames(sm$meta$e0.matrix)[1], "1900"),
          ncol(sm$meta$suppl.data$e0.matrix) == 4)
dump_meta(sm$meta, "suppl")
write_fixture(chain_rows(ssim, 1, sm$meta$regions$country_code), fx("settings_suppl_chain.csv"))
unlink(ssim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# X: per-country bounds in the world fit (two sequential chains of 60 iterations) and in
# run.e0.mcmc.extra (set.seed(31), burn-in 10), which merges its overwrites with the fit's.
# bayesLife draws the starting values of the populations it processes again (90003, 90007) within
# the options' bounds, not their own: 90003's k.c.prior.up = 0.3 makes that visible.
ow_fit <- data.frame(country_code = c(90001, 90003), Triangle_2.c.prior.low = c(35, NA),
                     k.c.prior.up = c(NA, 0.3), check.names = FALSE)
ow_extra <- data.frame(country_code = c(90005, 90007), z.c.prior.up = c(0.11, NA),
                       k.c.prior.low = c(0.1, 0.2), check.names = FALSE)
write_fixture(rbind(cbind(step = "fit", ow_fit, z.c.prior.up = NA, k.c.prior.low = NA),
                    cbind(step = "extra", ow_extra, Triangle_2.c.prior.low = NA, k.c.prior.up = NA)),
              fx("settings_extra_overwrites.csv"))
esim <- tempfile()
run.e0.mcmc(sex = "F", nr.chains = 2, iter = 60, thin = 1, output.dir = esim, annual = TRUE,
            start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = e0file,
            my.locations.file = locfile, use.wpp.data = FALSE, seed = 3, parallel = FALSE,
            verbose = FALSE, mcmc.options = list(country.overwrites = ow_fit))
using.bayesLife()
set.seed(31)
xm <- run.e0.mcmc.extra(sim.dir = esim, countries = 90005, my.e0.file = e0file,
                        my.locations.file = locfile, burnin = 10, parallel = FALSE,
                        country.overwrites = ow_extra, verbose = FALSE)
xmeta <- get.e0.mcmc(esim)$meta
write_fixture(cbind(country_code = xmeta$regions$country_code, as.data.frame(xmeta$country.bounds)),
              fx("settings_extra_bounds.csv"))
write_fixture(rbind(chain_rows(esim, 1, c(90003, 90007, 90005)),
                    chain_rows(esim, 2, c(90003, 90007, 90005))),
              fx("settings_extra_chain.csv"))
unlink(esim, recursive = TRUE)

unlink(tdir, recursive = TRUE)
writeLines(capture.output(sessionInfo()), fx("sessionInfo_settings.txt"))
cat("done\n")
