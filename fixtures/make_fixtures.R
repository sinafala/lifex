# Writes lifex's test fixtures from the installed R packages.
#
# Run from the repository root:   Rscript --vanilla fixtures/make_fixtures.R
#
# Needs bayesLife 5.3-1 (with bayesTFR 7.4-5 and wpp2019).  Uses only bayesLife's bundled wpp2019
# data (CC BY 3.0 IGO) and synthetic values made here with fixed seeds.  Every number is written
# with 17 significant digits, so that it reads back into exactly the same double.
#
# Files (all CSV, in fixtures/ unless stated):
#   ../crates/core/data/loess_sd.csv   bayesLife's spread table (x, y)
#   options_annual.csv                 e0mcmc1y.options(), flattened (name, value)
#   nmath_pnorm.csv, nmath_dnorm.csv, nmath_dgamma.csv
#                                      R's pnorm, dnorm and dgamma on a grid, tails included
#   dnorm_trunc.csv, par_integral.csv  bayesLife's dnorm.trunc and par.integral
#   spread_lookup.csv                  loess.lookup(): the interval index from cut() and the spread
#   g_dl6.csv                          the double-logistic g.dl6 (C doDL) on a parameter grid
#   logdens_country.csv                a country's log-density (C dologdensityTrianglekz) on a grid
#   logdens_world.csv                  the world-level log-densities logdensity.Triangle.k.z and
#                                      logdensity.lambda (country values ';'-separated)
#   synthetic_dldata.csv               the synthetic country data used by logdens_country.csv
#   wpp2019_e0F_annual.csv             the input: wpp2019's female e0, annual (interpolated), in
#                                      bayesLife's my.e0.file layout, as bayesLife's meta holds it
#   wpp2019_dldata.csv                 the prepared data: each country's increments, the levels
#                                      they start from and the spread (get.DLdata.for.estimation)
#   wpp2019_bounds.csv                 the country bounds (meta$country.bounds)
#   wpp2019_observed.csv               each country's observed years (meta$Tc.index)
#   wpp2019_summary.csv                counts: countries, years, observations, psi.shape
#   synth_e0.csv, synth_locations.csv  a synthetic e0 file with gaps, outliers, include codes 0-2,
#                                      a last.observed column and a window inside its years
#   synth_dldata.csv, synth_observed.csv, synth_summary.csv
#                                      what bayesLife prepares from it

suppressPackageStartupMessages(library(bayesLife))
stopifnot(as.character(packageVersion("bayesLife")) == "5.3.1",
          as.character(packageVersion("bayesTFR")) == "7.4.5")
out <- "fixtures"
if (!dir.exists(out)) stop("run from the repository root")

num <- function(x) ifelse(is.na(x) & !is.nan(x), "NA", sprintf("%.17g", x))
write_fixture <- function(df, path) {
    for (col in names(df)) if (is.numeric(df[[col]]) && !is.integer(df[[col]])) df[[col]] <- num(df[[col]])
    write.csv(df, path, row.names = FALSE, quote = TRUE, na = "NA")
    cat("wrote", path, nrow(df), "rows\n")
}
fx <- function(name) file.path(out, name)

# ---------------------------------------------------------------------------------------------
# Options and the spread table
opts <- e0mcmc.options(annual = TRUE)
keep <- c("a", "delta", "tau", "Triangle", "k", "z", "lambda", "lambda.k", "lambda.z", "omega",
          "Triangle.c", "k.c", "z.c", "nu", "dl.p1", "dl.p2", "sumTriangle.lim", "outliers")
flat <- unlist(opts[keep])
write_fixture(data.frame(name = names(flat), value = as.numeric(flat)), fx("options_annual.csv"))

lsd <- bayesLife:::loess.sd
dir.create("crates/core/data", showWarnings = FALSE)
write_fixture(data.frame(x = lsd$x, y = lsd$y), "crates/core/data/loess_sd.csv")

# ---------------------------------------------------------------------------------------------
# nmath: pnorm, dnorm, dgamma on grids reaching the tails
set.seed(101)
xs <- c(0, 1e-300, -1e-300, 1e-17, -1e-17, 0.5, -0.5, 0.67448975, -0.67448975, 0.6745, -0.6745,
        1, -1, 2.5, -2.5, 5, -5, 5.656854, -5.656854, 5.66, -5.66, 7, -7, 8.29, -8.29, 8.2924,
        -8.2924, 8.3, -8.3, 10, -10, 20, -20, 37, -37, 38.4, -38.4, 38.5, -38.5, 40, -40, 1e10,
        -1e10, Inf, -Inf, runif(400, -45, 45), rnorm(400) * 3)
pn <- data.frame(x = xs, mu = 0, sigma = 1)
more <- data.frame(x = runif(300, -50, 150), mu = runif(300, -10, 60), sigma = exp(runif(300, -4, 4)))
pn <- rbind(pn, more)
pn$value <- pnorm(pn$x, pn$mu, pn$sigma)
write_fixture(pn, fx("nmath_pnorm.csv"))

dn <- rbind(data.frame(x = xs, mu = 0, sigma = 1), more,
            data.frame(x = c(4.99, 5, 5.01, 38.5, 38.6, 39), mu = 0, sigma = 1))
dn$value <- dnorm(dn$x, dn$mu, dn$sigma)
write_fixture(dn, fx("nmath_dnorm.csv"))

dg <- data.frame(x = c(exp(runif(300, -10, 6)), 0, 1e-300, 1e3, 1e4),
                 shape = c(rep(2, 200), runif(100, 0.5, 60), 2, 2, 2, 2),
                 rate = c(exp(runif(300, -6, 6)), 1, 1, 0.5, 1))
dg$value <- dgamma(dg$x, dg$shape, rate = dg$rate)
write_fixture(dg, fx("nmath_dgamma.csv"))

# bayesLife's truncated-normal density and the truncation constant
dt <- data.frame(x = c(runif(300, -20, 120), 0, 100, -1, 101),
                 mean = c(runif(300, -5, 105), 50, 50, 50, 50),
                 sd = c(exp(runif(300, -3, 4)), 10, 10, 10, 10),
                 low = 0, high = 100)
dt$high[1:100] <- 2; dt$x[1:100] <- runif(100, -0.5, 2.5); dt$mean[1:100] <- runif(100, -1, 3)
dt$value <- mapply(bayesLife:::dnorm.trunc, dt$x, dt$mean, dt$sd, dt$low, dt$high)
write_fixture(dt, fx("dnorm_trunc.csv"))

pi_ <- data.frame(par = runif(300, -10, 110), sigma_inv = exp(runif(300, -4, 3)),
                  low = 0, up = c(rep(100, 200), rep(2, 100)))
pi_$value <- mapply(bayesLife:::par.integral, pi_$par, pi_$sigma_inv, pi_$low, pi_$up)
write_fixture(pi_, fx("par_integral.csv"))

# ---------------------------------------------------------------------------------------------
# The spread look-up: cut() index and value, for random values, every break point, both ends and
# values outside the table.
set.seed(102)
look <- c(runif(1000, -5, 1000), runif(1000, 25, 90), lsd$x, lsd$x[1], lsd$x[length(lsd$x)],
          -1, 1e4, -1e-12, 999.0000000001, (lsd$x[-1] + lsd$x[-length(lsd$x)]) / 2)
idx <- cut(look, lsd$x, labels = FALSE, include.lowest = TRUE)
write_fixture(data.frame(value = look, index = idx, spread = bayesLife:::loess.lookup(look)),
              fx("spread_lookup.csv"))

# ---------------------------------------------------------------------------------------------
# The double-logistic g.dl6, on a grid of parameters and levels
set.seed(103)
npar <- 40
pars <- data.frame(d1 = runif(npar, 0, 60), d2 = runif(npar, 0.05, 60), d3 = runif(npar, 0, 40),
                   d4 = runif(npar, 0.05, 60), k = runif(npar, 0, 2), z = runif(npar, 0, 0.6),
                   p1 = sample(c(9, 9, 9, 7, 12), npar, TRUE), p2 = sample(c(9, 9, 9, 5, 11), npar, TRUE))
pars[1:5, c("d2", "d4")] <- c(1e-3, 1e-6, 0.01, 100, 1e-3)   # steep and flat logistics
levels <- c(-10, 0, 15, seq(20, 90, by = 2.5), 120)
g <- do.call(rbind, lapply(seq_len(npar), function(i) {
    p <- pars[i, ]
    x <- c(p$d1, p$d2, p$d3, p$d4, p$k, p$z)
    data.frame(case = i, p, l = levels, value = bayesLife:::g.dl6(x, levels, p$p1, p$p2), row.names = NULL)
}))
write_fixture(g, fx("g_dl6.csv"))

# ---------------------------------------------------------------------------------------------
# The wpp2019 data, prepared as run.e0.mcmc(annual = TRUE) prepares it (female, 1950-2020)
meta <- bayesLife:::e0.mcmc.meta.ini(sex = "F", nr.chains = 1, start.year = 1950, present.year = 2020,
                                     wpp.year = 2019, annual.simulation = TRUE,
                                     mcmc.options = e0mcmc.options(annual = TRUE), use.wpp.data = TRUE,
                                     constant.variance = FALSE, output.dir = tempfile())
C <- meta$nr.countries
codes <- meta$regions$country_code
incl <- ifelse(seq_len(C) <= meta$nr.countries.estimation, 2L, 1L)
e0m <- meta$e0.matrix
input <- data.frame(country_code = codes, name = as.character(meta$regions$country_name),
                    include_code = incl, check.names = FALSE)
for (j in seq_len(nrow(e0m))) input[[rownames(e0m)[j]]] <- e0m[j, ]
write_fixture(input, fx("wpp2019_e0F_annual.csv"))

dump_prepared <- function(meta, prefix) {
    C <- meta$nr.countries
    codes <- meta$regions$country_code
    DL <- bayesLife:::get.DLdata.for.estimation(meta, 1:C)
    dl <- do.call(rbind, lapply(seq_len(C), function(i) {
        d <- DL[[i]]
        if (ncol(d) == 0) return(NULL)
        # get.DLdata.for.estimation keeps the increments that are not NA, in year order; the year
        # of an increment is the year of the level it starts from (a row name of d.ct)
        yr <- as.integer(rownames(meta$d.ct)[which(!is.na(meta$d.ct[, i]))])
        stopifnot(length(yr) == ncol(d))
        data.frame(country_code = codes[i], year = yr, e0 = d["e0", ], dct = d["dct", ],
                   loess = d["loess", ], row.names = NULL)
    }))
    write_fixture(dl, fx(paste0(prefix, "_dldata.csv")))
    obs <- do.call(rbind, lapply(seq_len(C), function(i)
        data.frame(country_code = codes[i], year = as.integer(rownames(meta$e0.matrix)[meta$Tc.index[[i]]]))))
    write_fixture(obs, fx(paste0(prefix, "_observed.csv")))
    nobs <- sum(sapply(DL, ncol))
    smry <- data.frame(key = c("nr_countries", "nr_countries_estimation", "years", "first_year",
                               "last_year", "observations", "psi_shape"),
                       value = c(C, meta$nr.countries.estimation, nrow(meta$e0.matrix),
                                 as.integer(rownames(meta$e0.matrix)[1]),
                                 as.integer(rownames(meta$e0.matrix)[nrow(meta$e0.matrix)]),
                                 nobs, bayesLife:::get.psi.shape(DL, C)))
    write_fixture(smry, fx(paste0(prefix, "_summary.csv")))
    invisible(DL)
}
DLwpp <- dump_prepared(meta, "wpp2019")
b <- as.data.frame(meta$country.bounds)
write_fixture(cbind(country_code = codes, b), fx("wpp2019_bounds.csv"))

# ---------------------------------------------------------------------------------------------
# A synthetic e0 file: gaps, outliers (gains outside [-5, 5]), include codes 0, 1 and 2, a
# last.observed column, and a window (start.year, present.year) inside its years.
set.seed(104)
yrs <- 1900:1960
ns <- 7
synth <- data.frame(country_code = 90001:(90000 + ns), name = paste("Synthetic", 1:ns),
                    include_code = c(2L, 2L, 1L, 2L, 0L, 2L, 1L),
                    last.observed = c(1960, 1955, 1960, 1940, 1960, 1952, 1958), check.names = FALSE)
for (y in yrs) synth[[as.character(y)]] <- NA_real_
for (i in 1:ns) {
    e <- 30 + 5 * i + cumsum(rnorm(length(yrs), 0.4, 0.8))
    e[sample(length(yrs), 6)] <- NA                                     # gaps
    jump <- sample(10:50, 2); e[jump[1]] <- e[jump[1]] + 7; e[jump[2]] <- e[jump[2]] - 9   # outliers
    synth[i, as.character(yrs)] <- e
}
synth[2, as.character(1900:1925)] <- NA                                   # starts late
tdir <- tempfile(); dir.create(tdir)
e0file <- file.path(tdir, "synth_e0.txt"); locfile <- file.path(tdir, "synth_locations.txt")
# 15 significant digits, as data.table's fwrite writes MDMx's input files: R's parser
# (R_strtod) reads up to 15 digits exactly on every platform, so bayesLife reads exactly the
# values of the fixture.  (With more digits, R on Apple Silicon can be one unit in the last place
# away from the correctly rounded double, because its long double is a double there.)
synth_txt <- synth
for (y in as.character(yrs)) synth_txt[[y]] <- ifelse(is.na(synth[[y]]), "NA", sprintf("%.15g", synth[[y]]))
write.table(synth_txt, e0file, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
locs <- data.frame(country_code = synth$country_code, name = synth$name, location_type = 4)
write.table(locs, locfile, sep = "\t", row.names = FALSE, quote = TRUE)
write.csv(synth_txt, fx("synth_e0.csv"), row.names = FALSE, quote = TRUE)
cat("wrote", fx("synth_e0.csv"), nrow(synth_txt), "rows\n")
write_fixture(locs, fx("synth_locations.csv"))
smeta <- bayesLife:::e0.mcmc.meta.ini(sex = "F", nr.chains = 1, start.year = 1905, present.year = 1958,
                                      wpp.year = 2019, annual.simulation = TRUE, my.e0.file = e0file,
                                      my.locations.file = locfile, use.wpp.data = FALSE,
                                      mcmc.options = e0mcmc.options(annual = TRUE), constant.variance = FALSE,
                                      output.dir = tempfile())
stopifnot(identical(as.integer(smeta$regions$country_code), c(90001L, 90002L, 90004L, 90006L, 90003L, 90007L)))
dump_prepared(smeta, "synth")

# ---------------------------------------------------------------------------------------------
# run.e0.mcmc.extra on the synthetic file: two sequential chains of 60 iterations, then the
# population left out of the fit (90005) sampled given their world draws (set.seed(31), burn-in
# 10 iterations).  The fixture holds both chains' world draws and the added population's draws.
esim <- tempfile()
run.e0.mcmc(sex = "F", nr.chains = 2, iter = 60, thin = 1, output.dir = esim, annual = TRUE,
            start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = e0file,
            my.locations.file = locfile, use.wpp.data = FALSE, seed = 3, parallel = FALSE,
            verbose = FALSE)
set.seed(31)
run.e0.mcmc.extra(sim.dir = esim, countries = 90005, my.e0.file = e0file, my.locations.file = locfile,
                  burnin = 10, parallel = FALSE, verbose = FALSE)
wn <- c(paste0("Triangle_", 1:4), "k", "z", paste0("lambda_", 1:4), "lambda.k", "lambda.z", "omega")
er <- list()
for (ch in 1:2) {
    rd <- function(f) as.matrix(read.table(file.path(esim, paste0("mc", ch), f)))
    w <- cbind(rd("Triangle.txt"), rd("k.txt"), rd("z.txt"), rd("lambda.txt"), rd("lambda.k.txt"),
               rd("lambda.z.txt"), rd("omega.txt"))
    er[[length(er) + 1]] <- data.frame(chain = ch, draw = rep(seq_len(nrow(w)), each = 13),
                                       country_code = NA_integer_, name = rep(wn, nrow(w)), value = as.vector(t(w)))
    x <- cbind(rd("Triangle.c_country90005.txt"), rd("k.c_country90005.txt"), rd("z.c_country90005.txt"))
    er[[length(er) + 1]] <- data.frame(chain = ch, draw = rep(seq_len(nrow(x)), each = 6), country_code = 90005L,
        name = rep(c(paste0("Triangle.c_", 1:4), "k.c", "z.c"), nrow(x)), value = as.vector(t(x)))
}
write_fixture(do.call(rbind, er), fx("extra_synth.csv"))
unlink(esim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# A country's log-density (C dologdensityTrianglekz through logdensity.Triangle.k.z.c)
set.seed(105)
synthDL <- list()
for (s in 1:2) {
    n <- c(30, 120)[s]
    e0 <- sort(runif(n, 25, 86))
    synthDL[[s]] <- rbind(e0 = e0, dct = rnorm(n, 0.25, 0.4), loess = bayesLife:::loess.lookup(e0))
}
synthDL[[2]]["dct", 1:3] <- c(25, -30, 40)                              # densities below the floor
write_fixture(do.call(rbind, lapply(1:2, function(s) data.frame(data = paste0("synthetic", s),
                                                                 e0 = synthDL[[s]]["e0", ],
                                                                 dct = synthDL[[s]]["dct", ],
                                                                 loess = synthDL[[s]]["loess", ]))),
              fx("synthetic_dldata.csv"))
datasets <- c(list(synthetic1 = synthDL[[1]], synthetic2 = synthDL[[2]]),
              setNames(DLwpp[c(1, 50, 120, C)], as.character(codes[c(1, 50, 120, C)])))
ld <- list()
for (dname in names(datasets)) {
    D <- datasets[[dname]]
    for (r in 1:60) {
        idx <- ((r - 1) %% 6) + 1
        dlx <- c(runif(1, 5, 30), runif(1, 20, 60), runif(1, 0, 20), runif(1, 5, 40), runif(1, 0, 2), runif(1, 0, 0.13))
        if (r %% 13 == 0) dlx[c(2, 4)] <- c(1e-3, 1e-3)
        low <- if (idx <= 4) 0 else 0
        up <- c(100, 100, 50, 100, 2, 0.1306)[idx]
        if (r %% 7 == 0) { low <- runif(1, 0, 10); up <- low + runif(1, 1, 30) }
        mean <- c(13, 41, 9.5, 22, 0.55, 0.125)[idx] + rnorm(1)
        sd <- exp(runif(1, -3, 3))
        # mostly near the prior mean (finite densities); a few outside the bounds or far away (-Inf)
        x <- if (r %% 11 == 0) up + 1 else if (r %% 5 == 0) runif(1, low, up) else
            min(max(mean + 3 * sd * rnorm(1), low), up)
        omega <- exp(runif(1, -2, 1.5))
        p <- if (r %% 9 == 0) c(7, 11) else c(9, 9)
        v <- bayesLife:::logdensity.Triangle.k.z.c(x, mean = mean, sd = sd, dlx = dlx, low = low, up = up,
                                                   par.idx = idx, p1 = p[1], p2 = p[2], omega = omega,
                                                   DLdata = D)
        ld[[length(ld) + 1]] <- data.frame(data = dname, par_idx = idx, x = x, mean = mean, sd = sd,
                                           low = low, up = up, d1 = dlx[1], d2 = dlx[2], d3 = dlx[3],
                                           d4 = dlx[4], k = dlx[5], z = dlx[6], p1 = p[1], p2 = p[2],
                                           omega = omega, value = v)
    }
}
write_fixture(do.call(rbind, ld), fx("logdens_country.csv"))

# ---------------------------------------------------------------------------------------------
# The world-level log-densities
set.seed(106)
lw <- list()
for (r in 1:200) {
    n <- sample(c(1, 3, 36, 180), 1)
    i <- ((r - 1) %% 6) + 1
    c.low <- 0; c.up <- c(100, 100, 50, 100, 2, 0.1306)[i]
    par.c <- runif(n, c.low, c.up)
    if (r %% 10 == 0) par.c[1] <- c.up + 1                              # a value outside: density 0
    par <- runif(1, c.low, c.up)
    low <- runif(1, 0, 5); up <- c.up - runif(1, 0, 5)
    if (r %% 17 == 0) par <- up + 0.5
    sd <- exp(runif(1, -3, 3))
    alpha <- opts$a[i]; delta <- opts$delta[i]
    v1 <- bayesLife:::logdensity.Triangle.k.z(par, low = low, up = up, alpha = alpha, delta = delta,
                                              par.c = par.c, sd = sd, c.low = c.low, c.up = c.up)
    lambda <- exp(runif(1, -8, 1))
    if (r %% 19 == 0) lambda <- 300                                    # dgamma underflows to 0
    tau.sq <- opts$tau[i]^2
    v2 <- bayesLife:::logdensity.lambda(lambda, nu = opts$nu, c.low = c.low, c.up = c.up, Triangle = par,
                                        Triangle.c = par.c, tau.sq = tau.sq)
    pc <- paste(sprintf("%.17g", par.c), collapse = ";")
    lw[[length(lw) + 1]] <- data.frame(fn = "Triangle.k.z", par = par, low = low, up = up, alpha = alpha,
                                       delta = delta, sd = sd, c_low = c.low, c_up = c.up, nu = NA,
                                       tau_sq = NA, par_c = pc, value = v1)
    lw[[length(lw) + 1]] <- data.frame(fn = "lambda", par = lambda, low = NA, up = NA, alpha = NA,
                                       delta = NA, sd = NA, c_low = c.low, c_up = c.up, nu = opts$nu,
                                       tau_sq = tau.sq, par_c = pc, value = v2, world = par)
}
lw <- lapply(lw, function(d) { if (is.null(d$world)) d$world <- NA_real_; d })
write_fixture(do.call(rbind, lw), fx("logdens_world.csv"))

# ---------------------------------------------------------------------------------------------
# A sequential chain on the synthetic file, for the replay test: run.e0.mcmc(nr.chains = 1,
# parallel = FALSE, seed = 3), 200 iterations, every draw stored (R writes 15 digits).
rsim <- tempfile()
run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = rsim, annual = TRUE,
            start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = e0file,
            my.locations.file = locfile, use.wpp.data = FALSE, seed = 3, parallel = FALSE,
            verbose = FALSE)
rd <- function(f) as.matrix(read.table(file.path(rsim, "mc1", f)))
world <- cbind(rd("Triangle.txt"), rd("k.txt"), rd("z.txt"), rd("lambda.txt"), rd("lambda.k.txt"),
               rd("lambda.z.txt"), rd("omega.txt"))
wn <- c(paste0("Triangle_", 1:4), "k", "z", paste0("lambda_", 1:4), "lambda.k", "lambda.z", "omega")
rep_rows <- list(data.frame(draw = rep(seq_len(nrow(world)), each = 13), country_code = NA_integer_,
                            name = rep(wn, nrow(world)), value = as.vector(t(world))))
for (code in smeta$regions$country_code) {
    cm <- cbind(rd(paste0("Triangle.c_country", code, ".txt")), rd(paste0("k.c_country", code, ".txt")),
                rd(paste0("z.c_country", code, ".txt")))
    rep_rows[[length(rep_rows) + 1]] <- data.frame(draw = rep(seq_len(nrow(cm)), each = 6), country_code = code,
        name = rep(c(paste0("Triangle.c_", 1:4), "k.c", "z.c"), nrow(cm)), value = as.vector(t(cm)))
}
write_fixture(do.call(rbind, rep_rows), fx("replay_synth.csv"))
# bayesLife's prediction from that chain: burn-in 100, nr.traj 40 (thinned to 50 draws), seed 9,
# to 1988; two countries' data end before 1958, so their missing years are projected too
pred <- e0.predict(mcmc.set = get.e0.mcmc(rsim), end.year = 1988, burnin = 100, nr.traj = 40,
                   seed = 9, predict.jmale = FALSE, replace.output = TRUE, verbose = FALSE)
pr <- do.call(rbind, lapply(smeta$regions$country_code, function(code) {
    tr <- get.e0.trajectories(pred, code)
    data.frame(country_code = code, year = rep(as.integer(rownames(tr)), ncol(tr)),
               traj = rep(seq_len(ncol(tr)), each = nrow(tr)), value = as.vector(tr))
}))
write_fixture(pr, fx("predict_synth.csv"))
rec <- pred$e0.matrix.reconstructed
write_fixture(data.frame(country_code = rep(as.integer(colnames(rec)), each = nrow(rec)),
                         year = rep(as.integer(rownames(rec)), ncol(rec)), value = as.vector(rec)),
              fx("predict_synth_reconstructed.csv"))
unlink(rsim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# The gap model on wpp2019: e0.jmale.estimate, and e0.predict with the male prediction (seed 13,
# all three stored draws of a three-iteration chain, to 2030).  The estimation does not use the
# chain; the prediction draws the female trajectories and then the male ones from one stream.
gsim <- tempfile()
gm <- run.e0.mcmc(sex = "F", nr.chains = 1, iter = 3, thin = 1, output.dir = gsim, annual = TRUE,
                  wpp.year = 2019, start.year = 1950, present.year = 2020, seed = 21,
                  parallel = FALSE, verbose = FALSE)
est <- e0.jmale.estimate(gm)
e0m <- bayesLife:::get.wpp.e0.data.for.countries(gm$meta, sex = "M")$e0.matrix
minput <- data.frame(country_code = gm$meta$regions$country_code,
                     name = as.character(gm$meta$regions$country_name), include_code = 2L,
                     check.names = FALSE)
for (j in seq_len(nrow(e0m))) minput[[rownames(e0m)[j]]] <- e0m[j, ]
write_fixture(minput, fx("wpp2019_e0M_annual.csv"))
write_fixture(data.frame(name = c(paste0("eq1.", names(est$eq1$coefficients)), "eq1.sigma", "eq1.dof",
                                  "eq2.Gprev", "eq2.sigma"),
                         value = c(est$eq1$coefficients, est$eq1$sigma, est$eq1$dof,
                                   est$eq2$coefficients[["Gprev"]], est$eq2$sigma)),
              fx("gap_wpp2019_estimates.csv"))
rd <- function(f) as.matrix(read.table(file.path(gsim, "mc1", f)))
gch <- list(data.frame(draw = 1:3, country_code = NA_integer_, name = "omega", value = rd("omega.txt")[, 1]))
for (code in gm$meta$regions$country_code) {
    cm <- cbind(rd(paste0("Triangle.c_country", code, ".txt")), rd(paste0("k.c_country", code, ".txt")),
                rd(paste0("z.c_country", code, ".txt")))
    gch[[length(gch) + 1]] <- data.frame(draw = rep(1:3, each = 6), country_code = code,
        name = rep(c(paste0("Triangle.c_", 1:4), "k.c", "z.c"), 3), value = as.vector(t(cm)))
}
write_fixture(do.call(rbind, gch), fx("gap_wpp2019_chain.csv"))
gpred <- e0.predict(gm, end.year = 2030, burnin = 0, nr.traj = 3, seed = 13, predict.jmale = TRUE,
                    replace.output = TRUE, verbose = FALSE)
gtr <- list()
for (sex in c("F", "M")) {
    pp <- if (sex == "F") gpred else get.e0.jmale.prediction(gpred)
    for (code in gm$meta$regions$country_code) {
        tr <- get.e0.trajectories(pp, code)
        gtr[[length(gtr) + 1]] <- data.frame(sex = sex, country_code = code,
            year = rep(as.integer(rownames(tr)), ncol(tr)), traj = rep(seq_len(ncol(tr)), each = nrow(tr)),
            value = as.vector(tr))
    }
}
write_fixture(do.call(rbind, gtr), fx("gap_wpp2019_traj.csv"))
unlink(gsim, recursive = TRUE)

# ---------------------------------------------------------------------------------------------
# R's generators (RNGkind Mersenne-Twister, Inversion), for lifex's replay mode
stopifnot(identical(RNGkind()[1:2], c("Mersenne-Twister", "Inversion")))
rr <- list()
add <- function(case, v) rr[[length(rr) + 1]] <<- data.frame(case = case, i = seq_along(v), value = v)
set.seed(1); add("runif", runif(2000))
set.seed(-5); add("runif_negative_seed", runif(700))
set.seed(2); add("rnorm", rnorm(2000))
set.seed(3); add("rexp", rexp(2000))
set.seed(4); add("rgamma_0.5", rgamma(500, shape = 0.5)); add("rgamma_2_rate3", rgamma(500, 2, rate = 3))
add("rgamma_20", rgamma(500, 20, rate = 0.7)); add("rgamma_3000", rgamma(500, 3000))
set.seed(6)
add("mixed", unlist(lapply(1:500, function(i) c(rexp(1), runif(1, 0, 10), rnorm(1, 2, 3), rgamma(1, 5, 2),
                                                 runif(1, 4, 4), rnorm(1, 1, 0)))))
qp <- c(1e-300, 1e-100, 1e-20, 1e-15, 1e-11, 1e-5, 0.01, 0.074, 0.075, 0.076, 0.3, 0.5, 0.7, 0.924,
        0.925, 0.926, 0.99, 1 - 1e-10, 1 - 1e-15, runif(300))
add("qnorm", qnorm(qp)); add("qnorm_p", qp)
write_fixture(do.call(rbind, rr), fx("r_rng.csv"))

# ---------------------------------------------------------------------------------------------
# coda's diagnostics on simulated chains: gelman.diag (autoburnin = FALSE, the point estimate),
# effectiveSize and spectrum0.ar's order
suppressPackageStartupMessages(library(coda))
set.seed(201)
ar1 <- function(n, phi, mu) as.numeric(arima.sim(list(ar = phi), n)) + mu
sets <- list(
    ar1_agree = lapply(1:3, function(c) ar1(500, 0.9, 1)),
    ar1_disagree = lapply(1:3, function(c) ar1(500, 0.95, c * 0.5)),
    ar2_long = lapply(1:3, function(c) as.numeric(arima.sim(list(ar = c(0.5, 0.3)), 2000)) * 7 + 100),
    white_short = lapply(1:4, function(c) rnorm(30, 0, 1e-3)),
    with_constant = list(ar1(300, 0.5, 2), rep(2.5, 300), ar1(300, 0.5, 2.1))
)
ser <- list(); res <- list()
for (nm in names(sets)) {
    ch <- sets[[nm]]
    for (c in seq_along(ch)) {
        ser[[length(ser) + 1]] <- data.frame(set = nm, chain = c, i = seq_along(ch[[c]]), value = ch[[c]])
        res[[length(res) + 1]] <- data.frame(set = nm, chain = c, what = c("ess", "order"),
                                             value = c(effectiveSize(mcmc(ch[[c]])), spectrum0.ar(ch[[c]])$order))
    }
    if (nm != "with_constant")
        res[[length(res) + 1]] <- data.frame(set = nm, chain = NA, what = c("psrf", "ess_total"),
            value = c(gelman.diag(mcmc.list(lapply(ch, mcmc)), autoburnin = FALSE)$psrf[1, 1],
                      effectiveSize(mcmc.list(lapply(ch, mcmc)))))
}
write_fixture(do.call(rbind, ser), fx("diag_series.csv"))
write_fixture(do.call(rbind, res), fx("diag_results.csv"))

writeLines(capture.output(sessionInfo()), fx("sessionInfo.txt"))
cat("done\n")
