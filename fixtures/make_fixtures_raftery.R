# Writes lifex's Raftery-Lewis test fixtures (files raftery_*.csv) from the installed R packages.
#
# Run from the repository root:   Rscript --vanilla fixtures/make_fixtures_raftery.R
#
# Needs coda 0.19-4.1, bayesLife 5.3-1 and bayesTFR 7.4-5 (R 4.5.3).  Data: synthetic series
# made here with a fixed seed, and a short run of bayesLife's annual model on five countries of
# the wpp2019 female e0 (fixtures/wpp2019_e0F_annual.csv; United Nations Population Division,
# World Population Prospects 2019, CC BY 3.0 IGO).  Every number is written with 17 significant
# digits.
#
# Files (CSV, in fixtures/):
#   raftery_series.csv        the series (id, t, x): AR(1) at several dependences, rounded values
#                             with ties, a constant series, a short one
#   raftery_diag.csv          coda's raftery.diag(mcmc(x, thin = thin), q, r) on each series:
#                             M, N, Nmin, I, or the "Error" result
#   raftery_chains.csv        the run's stored chains as bayesLife reads them (chain, draw, every
#                             world and country parameter), with raftery_chains_meta.csv (thin,
#                             length and finished.iter of each chain, the country codes)
#   raftery_e0diag.csv        e0.diagnose() on the run at several (burnin, thin): status,
#                             iter.needed, iter.total, use.nr.traj, or R's error message
#   raftery_e0diag_n.csv      the same: Nmedian and burnin of the world parameters and of the
#                             country parameters' kinds, and each chain's N (N.country.indep,
#                             N.country.spec)
#   sessionInfo_raftery.txt   the R session

suppressPackageStartupMessages({ library(coda); library(bayesLife) })
stopifnot(as.character(packageVersion("coda")) == "0.19.4.1",
          as.character(packageVersion("bayesLife")) == "5.3.1",
          as.character(packageVersion("bayesTFR")) == "7.4.5",
          as.character(getRversion()) == "4.5.3")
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
# coda's raftery.diag on fixed series
set.seed(20261203)
ar1 <- function(n, phi) { x <- numeric(n); e <- rnorm(n); x[1] <- e[1]
    for (t in 2:n) x[t] <- phi * x[t - 1] + e[t]; x }
series <- list(ar0 = ar1(3000, 0), ar50 = ar1(3000, 0.5), ar90 = ar1(3000, 0.9), ar99 = ar1(3000, 0.99),
               ties = round(ar1(2000, 0.7), 1), skew = exp(ar1(2500, 0.8)),
               const = rep(0.65, 1000), short = ar1(500, 0.5))
write_fixture(do.call(rbind, lapply(names(series), function(k)
    data.frame(id = k, t = seq_along(series[[k]]) - 1L, x = series[[k]]))), fx("raftery_series.csv"))
rows <- list()
for (k in names(series)) for (thin in c(1, 20)) for (q in c(0.025, 0.5, 0.975)) for (r in c(0.0125, 0.02)) {
    rd <- suppressWarnings(raftery.diag(mcmc(series[[k]], thin = thin), q = q, r = r))
    rm <- rd$resmatrix
    rows[[length(rows) + 1]] <- if (is.character(rm))
        data.frame(id = k, thin = thin, q = q, r = r, error = TRUE, M = NA_real_, N = NA_real_,
                   Nmin = as.numeric(rm[2]), I = NA_real_)
    else data.frame(id = k, thin = thin, q = q, r = r, error = FALSE, M = as.numeric(rm[1, "M"]),
                    N = as.numeric(rm[1, "N"]), Nmin = as.numeric(rm[1, "Nmin"]), I = as.numeric(rm[1, "I"]))
}
write_fixture(do.call(rbind, rows), fx("raftery_diag.csv"))

# ---------------------------------------------------------------------------------------------
# A short run of the annual model on five wpp2019 countries, and e0.diagnose on it
e0 <- read.csv(fx("wpp2019_e0F_annual.csv"), check.names = FALSE)
keep <- e0$name %in% c("Brazil", "Japan", "Ghana", "Sweden", "Viet Nam")
stopifnot(sum(keep) == 5)
work <- tempfile("raftery")
dir.create(work)
write.table(e0[keep, ], file.path(work, "e0.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
sim <- file.path(work, "sim")
invisible(run.e0.mcmc(sex = "F", nr.chains = 3, iter = 3200, thin = 4, annual = TRUE,
                      my.e0.file = file.path(work, "e0.txt"), use.wpp.data = FALSE, output.dir = sim,
                      start.year = 1950, present.year = 2020, seed = 7, parallel = FALSE, verbose = FALSE))
m <- get.e0.mcmc(sim)
codes <- m$meta$regions$country_code[1:m$meta$nr.countries]
wn <- e0.parameter.names(m$meta$mcmc.options)
cn <- e0.parameter.names.cs(m$meta$mcmc.options)
# the stored draws as bayesLife reads them (no burn-in, no thinning)
chains <- lapply(m$mcmc.list, function(mc)
    bayesTFR:::coda.mcmc.bayesTFR.mcmc(mc, par.names = wn, par.names.cs = cn, burnin = 0, thin = 1))
write_fixture(do.call(rbind, lapply(seq_along(chains), function(i)
    data.frame(chain = i, draw = seq_len(nrow(chains[[i]])) - 1L, as.data.frame(unclass(chains[[i]])),
               check.names = FALSE))), fx("raftery_chains.csv"))
write_fixture(data.frame(chain = seq_along(m$mcmc.list), thin = sapply(m$mcmc.list, `[[`, "thin"),
                         length = sapply(m$mcmc.list, `[[`, "length"),
                         finished_iter = sapply(m$mcmc.list, `[[`, "finished.iter"),
                         codes = paste(codes, collapse = ";")), fx("raftery_chains_meta.csv"))

diag_rows <- list(); n_rows <- list()
run_diag <- function(case, s, burnin, thin) {
    d <- tryCatch(e0.diagnose(sim.dir = s, thin = thin, burnin = burnin, express = FALSE, verbose = FALSE),
                  error = function(e) conditionMessage(e))
    if (is.character(d)) {
        diag_rows[[length(diag_rows) + 1]] <<- data.frame(case = case, burnin = burnin, thin = thin, error = d,
            green = NA, iter_needed = NA_real_, iter_total = NA_real_, use_nr_traj = NA_real_)
        return(invisible())
    }
    diag_rows[[length(diag_rows) + 1]] <<- data.frame(case = case, burnin = burnin, thin = thin, error = "",
        green = d$status[["green"]], iter_needed = as.numeric(d$iter.needed), iter_total = as.numeric(d$iter.total),
        use_nr_traj = as.numeric(d$use.nr.traj))
    for (part in c("country.independent", "country.specific")) {
        x <- d[[part]]
        for (j in 1:2) n_rows[[length(n_rows) + 1]] <<- data.frame(case = case, burnin = burnin, thin = thin, kind = "median", part = part,
            q = c(0.025, 0.975)[j], chain = NA_integer_, name = colnames(x$Nmedian),
            N = as.numeric(x$Nmedian[j, ]), M = as.numeric(x$burnin[j, ]))
        tab <- if (part == "country.independent") x$N.country.indep else x$N.country.spec
        for (j in 1:2) n_rows[[length(n_rows) + 1]] <<- data.frame(case = case, burnin = burnin, thin = thin, kind = "chain", part = part,
            q = c(0.025, 0.975)[j], chain = as.integer(tab$chain.id), name = as.character(tab$parameter.name),
            N = as.numeric(as.character(tab[[c("N0.025", "N0.975")[j]]])), M = NA_real_)
    }
}
run_diag("run", sim, burnin = 400, thin = 4)
run_diag("run", sim, burnin = 0, thin = 4)
run_diag("run", sim, burnin = 200, thin = 4)
run_diag("run", sim, burnin = 400, thin = 8)       # 350 draws: fewer than the minimum
run_diag("run", sim, burnin = 4000, thin = 4)      # no iterations left
run_diag("run", sim, burnin = 400, thin = 20000)   # thin too high
# lambda.k constant in chain 2 only (bayesTFR issue #15)
sim2 <- file.path(work, "sim_const")
dir.create(sim2)
file.copy(list.files(sim, full.names = TRUE), sim2, recursive = TRUE)
lk <- file.path(sim2, "mc2", "lambda.k.txt")
v <- readLines(lk)
writeLines(rep(v[1], length(v)), lk)
run_diag("lambda_k_constant_in_chain_2", sim2, burnin = 400, thin = 4)
write_fixture(do.call(rbind, diag_rows), fx("raftery_e0diag.csv"))
write_fixture(do.call(rbind, n_rows), fx("raftery_e0diag_n.csv"))
unlink(work, recursive = TRUE)

writeLines(capture.output(sessionInfo()), fx("sessionInfo_raftery.txt"))
cat("done\n")
