# Writes the fixtures of female trajectories that fall below e0 0 (files negative_*.csv).  What
# bayesLife does depends on the year.  Below 0 in the year before the last projected year, the
# last year is NaN: the spread look-up (loess.lookup) gives NA, rnorm() returns NaN without
# drawing a number and warns "NAs produced", and e0.predict goes on, its quantiles, means and
# standard deviations without the NaN (na.rm = TRUE).  Below 0 in an earlier year, the next year's
# g.dl6() is called on NaN and stops the prediction ("NA/NaN/Inf in foreign function call").  The
# male projection stops at a NaN female year ("missing value where TRUE/FALSE needed").
#
# Run from the repository root:
#   R_LIBS=<a private library with bayesLife 5.3-1> Rscript --vanilla fixtures/make_fixtures_negative.R
#
# Needs R 4.5.3, bayesLife 5.3-1 and bayesTFR 7.4-5.  Data: synthetic only, the synthetic e0 file
# of make_fixtures.R with one synthetic population added here.  Every number is written with 17
# significant digits.
#
# Cases:
#   G  bayesLife's generate.e0.trajectory as run.e0.projection.for.all.countries calls it for one
#      country: from set.seed(s), five draws of four projected years each from l.start = 1.5,
#      with one set of double-logistic parameters and omega 2, for s = 1, ..., 60.  Each draw's
#      years, the warnings, and the error that stopped the loop, if any.
#   P  The synthetic file with population 90099 added in fourth place, its e0 falling to about
#      0.5 in 1958; a run of one chain of 200 iterations (seed 5, start 1905, present 1958), then
#      e0.predict(end.year = 1960, burnin = 100, nr.traj = 40, seed = 9) with the male projection
#      from given gap estimates and a synthetic male file (female e0 times 0.93, observed to the
#      present year), which stops at the first NaN female year.
#      The female prediction, written before the male projection stopped, is read back.
#
# Files (CSV, in fixtures/):
#   negative_generator.csv          G: seed, draw, year (1-4), value (NaN where R gives NaN)
#   negative_generator_outcome.csv  G: seed, draws (completed), nan_warnings, error ("" or R's)
#   negative_e0.csv                 P: the female e0 file (15 digits, as bayesLife read it)
#   negative_male_e0.csv            P: the male e0 file
#   negative_chain.csv              P: the chain, every draw (R writes 15 digits)
#   negative_predict.csv            P: every trajectory (country_code, year, traj, value)
#   negative_predict_reconstructed.csv  P: e0.matrix.reconstructed
#   negative_predict_quantiles.csv  P: pred$quantiles (country_code, year, quantile, value)
#   negative_predict_mean_sd.csv    P: pred$traj.mean.sd
#   negative_gap_estimates.csv      P: the gap estimates given to the male projection
#   negative_outcome.csv            P: key, value (the warnings, the NaN count, the male step's
#                                   error, the populations whose male trajectories were written)
#   sessionInfo_negative.txt        the R session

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

# Runs expr counting the warnings "NAs produced" (muffled) and keeping the others.
with_warnings <- function(expr) {
    nan <- 0L; other <- character(0)
    value <- withCallingHandlers(expr, warning = function(w) {
        if (identical(conditionMessage(w), "NAs produced")) nan <<- nan + 1L
        else other <<- c(other, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = value, nan = nan, other = other)
}

# ---------------------------------------------------------------------------------------------
# G: the generator, draw after draw in one stream
x <- c(10, 40, 10, 20, 0.2, 0.05)
grows <- list(); orows <- list()
for (s in 1:60) {
    set.seed(s)
    done <- 0L; err <- ""; nan <- 0L
    for (j in 1:5) {
        r <- tryCatch(with_warnings(bayesLife:::generate.e0.trajectory(x, l.start = 1.5, kap = 2,
                                                                        n.proj = 4, p1 = 9, p2 = 9)),
                      error = function(e) conditionMessage(e))
        if (is.character(r)) { err <- r; break }
        stopifnot(length(r$other) == 0)
        nan <- nan + r$nan
        grows[[length(grows) + 1]] <- data.frame(seed = s, draw = j, year = 1:4, value = r$value)
        done <- done + 1L
    }
    orows[[length(orows) + 1]] <- data.frame(seed = s, draws = done, nan_warnings = nan, error = err)
}
gen <- do.call(rbind, grows); outc <- do.call(rbind, orows)
gen$seed <- as.integer(gen$seed); gen$draw <- as.integer(gen$draw); gen$year <- as.integer(gen$year)
outc$seed <- as.integer(outc$seed)
cat("G:", sum(outc$error != ""), "seeds stopped,", sum(is.nan(gen$value)), "NaN years in",
    sum(outc$error == ""), "seeds that ran to the end\n")
stopifnot(all(is.nan(gen$value) == (gen$year == 4 & is.nan(gen$value))), sum(is.nan(gen$value)) > 0,
          any(outc$error != ""), sum(outc$nan_warnings) == sum(is.nan(gen$value)))
write_fixture(gen, fx("negative_generator.csv"))
write_fixture(outc, fx("negative_generator_outcome.csv"))

# ---------------------------------------------------------------------------------------------
# P: a prediction with a population whose trajectories fall below 0 in the year before the last
synth_txt <- read.csv(fx("synth_e0.csv"), colClasses = "character", check.names = FALSE)
yrs <- names(synth_txt)[-(1:4)]
low <- synth_txt[1, ]
low$country_code <- "90099"; low$name <- "Synthetic low"; low$include_code <- "2"
low$last.observed <- "1958"
yr <- as.integer(yrs)
e <- 0.5 + 0.2 * (1958 - yr) + 0.1 * sin(yr)
low[yrs] <- ifelse(yr <= 1958, sprintf("%.15g", e), "NA")
f_txt <- rbind(synth_txt[1:3, ], low, synth_txt[4:nrow(synth_txt), ])
# The male file is observed to the present year (last.observed 1960), so that no population has
# more male years to impute before the present year than the two projected years: bayesLife's
# .do.jmale.predict weights the imputed years by W, whose length is the number of projections, and
# stops on the NA beyond it (docs/upstream-issues.md), which would end the male projection before
# it reaches the NaN years.
m_txt <- f_txt
m_txt$last.observed <- "1960"
for (y in yrs) {
    v <- 0.93 * as.numeric(ifelse(f_txt[[y]] == "NA", NA, f_txt[[y]]))
    m_txt[[y]] <- ifelse(is.na(v), "NA", sprintf("%.15g", v))
}
write.csv(f_txt, fx("negative_e0.csv"), row.names = FALSE, quote = TRUE)
write.csv(m_txt, fx("negative_male_e0.csv"), row.names = FALSE, quote = TRUE)
cat("wrote the e0 files\n")

tdir <- tempfile(); dir.create(tdir)
ffile <- file.path(tdir, "e0F.txt"); mfile <- file.path(tdir, "e0M.txt")
locfile <- file.path(tdir, "locations.txt")
write.table(f_txt, ffile, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
write.table(m_txt, mfile, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
write.table(data.frame(country_code = as.integer(f_txt$country_code), name = f_txt$name,
                       location_type = 4), locfile, sep = "\t", row.names = FALSE, quote = TRUE)

sim <- tempfile()
m <- run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = sim, annual = TRUE,
                 start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = ffile,
                 my.locations.file = locfile, use.wpp.data = FALSE, seed = 5, parallel = FALSE,
                 verbose = FALSE)
codes <- as.integer(m$meta$regions$country_code)
cat("P: the run's populations in order:", codes, "\n")
# populations come before and after the low one, so that its NaN years are shown not to move
# the random stream
stopifnot(which(codes == 90099) %in% 2:(length(codes) - 1))

wn <- c(paste0("Triangle_", 1:4), "k", "z", paste0("lambda_", 1:4), "lambda.k", "lambda.z", "omega")
cn <- c(paste0("Triangle.c_", 1:4), "k.c", "z.c")
rd <- function(f) as.matrix(read.table(file.path(sim, "mc1", f)))
w <- cbind(rd("Triangle.txt"), rd("k.txt"), rd("z.txt"), rd("lambda.txt"), rd("lambda.k.txt"),
           rd("lambda.z.txt"), rd("omega.txt"))
crows <- list(data.frame(chain = 1L, draw = rep(seq_len(nrow(w)), each = 13), country_code = NA_integer_,
                         name = rep(wn, nrow(w)), value = as.vector(t(w))))
for (code in codes) {
    cm <- cbind(rd(paste0("Triangle.c_country", code, ".txt")), rd(paste0("k.c_country", code, ".txt")),
                rd(paste0("z.c_country", code, ".txt")))
    crows[[length(crows) + 1]] <- data.frame(chain = 1L, draw = rep(seq_len(nrow(cm)), each = 6),
                                             country_code = code, name = rep(cn, nrow(cm)),
                                             value = as.vector(t(cm)))
}
write_fixture(do.call(rbind, crows), fx("negative_chain.csv"))

est <- list(eq1 = list(coefficients = c("(Intercept)" = 0.5, e0.1953 = -0.01, Gprev = 0.9,
                                        e0 = 0.012, e0d75 = -0.05), sigma = 0.2, dof = 4),
            eq2 = list(coefficients = c(Gprev = 0.98), sigma = 0.34, dof = NULL))
write_fixture(data.frame(name = c(paste0("eq1.", names(est$eq1$coefficients)), "eq1.sigma", "eq1.dof",
                                  "eq2.Gprev", "eq2.sigma"),
                         value = c(unname(est$eq1$coefficients), est$eq1$sigma, est$eq1$dof,
                                   unname(est$eq2$coefficients), est$eq2$sigma)),
              fx("negative_gap_estimates.csv"))

res <- tryCatch(with_warnings(e0.predict(mcmc.set = get.e0.mcmc(sim), end.year = 1960, burnin = 100,
                                         nr.traj = 40, seed = 9, predict.jmale = TRUE,
                                         estimates = est, my.e0.file = mfile,
                                         my.locations.file = locfile, save.as.ascii = 0,
                                         replace.output = TRUE, verbose = FALSE)),
                error = function(e) e)
stopifnot(inherits(res, "error"))
cat("P: e0.predict stopped:", conditionMessage(res), "\n")
# the male trajectories written before the stop, one file per population
jdir <- file.path(sim, "predictions", "joint_male")
done <- sort(as.integer(sub("traj_country([0-9]+)[.]rda", "\\1",
                            list.files(jdir, pattern = "^traj_country"))))
# the female prediction was stored before the male projection began
pred <- get.e0.prediction(sim)
pr <- do.call(rbind, lapply(codes, function(code) {
    tr <- get.e0.trajectories(pred, code)
    data.frame(country_code = code, year = rep(as.integer(rownames(tr)), ncol(tr)),
               traj = rep(seq_len(ncol(tr)), each = nrow(tr)), value = as.vector(tr))
}))
write_fixture(pr, fx("negative_predict.csv"))
nan_codes <- unique(pr$country_code[is.nan(pr$value)])
stopifnot(identical(as.integer(nan_codes), 90099L), all(pr$year[is.nan(pr$value)] == 1960),
          !anyNA(pr$value[!is.nan(pr$value)]))
rec <- pred$e0.matrix.reconstructed
write_fixture(data.frame(country_code = rep(as.integer(colnames(rec)), each = nrow(rec)),
                         year = rep(as.integer(rownames(rec)), ncol(rec)), value = as.vector(rec)),
              fx("negative_predict_reconstructed.csv"))
q <- pred$quantiles
years <- as.integer(dimnames(q)[[3]])
probs <- as.numeric(dimnames(q)[[2]])
qrows <- expand.grid(k = seq_along(probs), t = seq_along(years), c = seq_along(codes))
write_fixture(data.frame(country_code = codes[qrows$c], year = years[qrows$t],
                         quantile = probs[qrows$k], value = q[cbind(qrows$c, qrows$k, qrows$t)]),
              fx("negative_predict_quantiles.csv"))
ms <- pred$traj.mean.sd
mrows <- expand.grid(t = seq_along(years), c = seq_along(codes))
write_fixture(data.frame(country_code = codes[mrows$c], year = years[mrows$t],
                         mean = ms[cbind(mrows$c, 1, mrows$t)], sd = ms[cbind(mrows$c, 2, mrows$t)]),
              fx("negative_predict_mean_sd.csv"))

# the warnings of the female projection: rerun it alone (same seed, same draws) to count them,
# since the error above ends e0.predict before its warnings are returned
pw <- with_warnings(e0.predict(mcmc.set = get.e0.mcmc(sim), end.year = 1960, burnin = 100,
                               nr.traj = 40, seed = 9, predict.jmale = FALSE, save.as.ascii = 0,
                               replace.output = TRUE, verbose = FALSE))
stopifnot(identical(pw$value$quantiles, pred$quantiles))
# the male projection stopped in its test of female e0 against max.e0.eq1.pred
stopifnot(grepl("^if \\(ftraj\\[time\\] <= maxe0\\)", deparse(conditionCall(res))[1]))
write_fixture(data.frame(key = c("nan_warnings", "other_warnings", "nan_values", "jmale_error",
                                 "jmale_error_call", "jmale_written"),
                         value = c(pw$nan, length(pw$other), sum(is.nan(pr$value)),
                                   conditionMessage(res), deparse(conditionCall(res))[1],
                                   paste(done, collapse = ";"))),
              fx("negative_outcome.csv"))
cat("P:", sum(is.nan(pr$value)), "NaN values,", pw$nan, "warnings; male trajectories written for",
    paste(done, collapse = " "), "\n")
unlink(c(sim, tdir), recursive = TRUE)
writeLines(capture.output(sessionInfo()), fx("sessionInfo_negative.txt"))
