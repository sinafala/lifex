# Writes the fixtures of a male projection in which a population's male e0 ends more years before
# the present year than the prediction projects (files male_imputation_*.csv).  bayesLife's
# .do.jmale.predict fills the male years between a population's last male observation and the
# present year with the gap model's deterministic part, multiplying each year's gap by W[time],
# where W <- rep(1, e0.pred$nr.projections) has one value per projected year.  With more years to
# fill than the prediction projects, the weights beyond the projection are NA, so are the present
# year's male e0 and gap, and the male projection stops at the population's first trajectory, in
# the `while` that keeps a gap within its bounds ("missing value where TRUE/FALSE needed").  lifex
# stops there too by default; its fix impute_male_beyond_projection fills every year with weight
# 1, which is what bayesLife computes when its weights reach every year it fills (below, its own
# e0.jmale.predict with adj.factors = rep(1, n), which sets W to n ones).
#
# Run from the repository root:
#   R_LIBS=<a private library with bayesLife 5.3-1> Rscript --vanilla fixtures/make_fixtures_male_imputation.R
#
# Needs R 4.5.3, bayesLife 5.3-1 and bayesTFR 7.4-5.  Data: synthetic only, the synthetic e0 file
# of make_fixtures.R (fixtures/synth_e0.csv) and a male file made from it here.  Every number is
# written with 17 significant digits.
#
# Case M: the synthetic file; a run of one chain of 200 iterations (seed 5, start 1905, present
# 1958); e0.predict(end.year = 1960, burnin = 100, nr.traj = 40, seed = 9) without the male
# projection, so two projected years.  Then, from set.seed(21), e0.jmale.predict with given gap
# estimates and a male file of 0.93 times female e0, observed to the present year but for 90001,
# observed to 1957 (one year to fill, within the projection), and 90002, observed to 1955 (three
# years to fill, beyond it); 90007, whose female e0 is missing in 1958, has one year to fill.  It
# stops at 90002 after writing 90001's trajectories.  Then, from
# set.seed(21) again, the same with bayesLife's weights extended to every year it fills, which
# runs to the end: the reference for the fix.
#
# Files (CSV, in fixtures/):
#   male_imputation_male_e0.csv         the male e0 file (15 digits, as bayesLife read it)
#   male_imputation_gap_estimates.csv   the gap estimates given to the male projection
#   male_imputation_female_traj.csv     the female prediction: every trajectory (country_code,
#                                       year, traj, value), the present year included
#   male_imputation_female_data.csv     the female e0 the male projection starts from, by
#                                       population and year (.do.jmale.predict's e0f.data: the
#                                       observed values and the reconstructed medians)
#   male_imputation_male_data.csv       the male e0 it starts from (joint.male's
#                                       e0.matrix.reconstructed before it fills any year)
#   male_imputation_outcome.csv         key, value: the error (message and call), the population
#                                       it stopped at, its years to fill and the projection's
#                                       length, the populations written before the stop
#   male_imputation_male_traj.csv       the run with weights extended: every male trajectory
#   male_imputation_male_filled.csv     the run with weights extended: the male years it filled
#                                       (country_code, year, value)
#   sessionInfo_male_imputation.txt     the R session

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
long <- function(m) data.frame(country_code = rep(as.integer(colnames(m)), each = nrow(m)),
                               year = rep(as.integer(rownames(m)), ncol(m)),
                               value = as.vector(m))

# ---------------------------------------------------------------------------------------------
# The files: the synthetic female file, and male e0 0.93 times it, observed to 1960 (beyond the
# present year, so that no year is filled) but for 90001 (to 1957) and 90002 (to 1955)
f_txt <- read.csv(fx("synth_e0.csv"), colClasses = "character", check.names = FALSE)
yrs <- names(f_txt)[-(1:4)]
male_end <- c("90001" = 1957L, "90002" = 1955L)
m_txt <- f_txt
m_txt$last.observed <- "1960"
for (y in yrs) {
    v <- 0.93 * as.numeric(ifelse(f_txt[[y]] == "NA", NA, f_txt[[y]]))
    for (code in names(male_end)) v[f_txt$country_code == code & as.integer(y) > male_end[[code]]] <- NA
    m_txt[[y]] <- ifelse(is.na(v), "NA", sprintf("%.15g", v))
}
for (code in names(male_end)) m_txt$last.observed[m_txt$country_code == code] <- as.character(male_end[[code]])
write.csv(m_txt, fx("male_imputation_male_e0.csv"), row.names = FALSE, quote = TRUE)

tdir <- tempfile(); dir.create(tdir)
ffile <- file.path(tdir, "e0F.txt"); mfile <- file.path(tdir, "e0M.txt")
locfile <- file.path(tdir, "locations.txt")
write.table(f_txt, ffile, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
write.table(m_txt, mfile, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
write.table(data.frame(country_code = as.integer(f_txt$country_code), name = f_txt$name,
                       location_type = 4), locfile, sep = "\t", row.names = FALSE, quote = TRUE)

# ---------------------------------------------------------------------------------------------
# The female run and prediction (two projected years)
sim <- tempfile()
m <- run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = sim, annual = TRUE,
                 start.year = 1905, present.year = 1958, wpp.year = 2019, my.e0.file = ffile,
                 my.locations.file = locfile, use.wpp.data = FALSE, seed = 5, parallel = FALSE,
                 verbose = FALSE)
pred <- e0.predict(mcmc.set = m, end.year = 1960, burnin = 100, nr.traj = 40, seed = 9,
                   predict.jmale = FALSE, save.as.ascii = 0, replace.output = TRUE, verbose = FALSE)
codes <- as.integer(m$meta$regions$country_code)
cat("M: the run's populations in order:", codes, "; projected years:", pred$nr.projections, "\n")
stopifnot(pred$nr.projections == 2, codes[1:2] == c(90001L, 90002L), length(codes) > 2)
pr <- do.call(rbind, lapply(codes, function(code) {
    tr <- get.e0.trajectories(pred, code)
    data.frame(country_code = code, year = rep(as.integer(rownames(tr)), ncol(tr)),
               traj = rep(seq_len(ncol(tr)), each = nrow(tr)), value = as.vector(tr))
}))
stopifnot(!anyNA(pr$value))
write_fixture(pr, fx("male_imputation_female_traj.csv"))

est <- list(eq1 = list(coefficients = c("(Intercept)" = 0.5, e0.1953 = -0.01, Gprev = 0.9,
                                        e0 = 0.012, e0d75 = -0.05), sigma = 0.2, dof = 4),
            eq2 = list(coefficients = c(Gprev = 0.98), sigma = 0.34, dof = NULL))
write_fixture(data.frame(name = c(paste0("eq1.", names(est$eq1$coefficients)), "eq1.sigma", "eq1.dof",
                                  "eq2.Gprev", "eq2.sigma"),
                         value = c(unname(est$eq1$coefficients), est$eq1$sigma, est$eq1$dof,
                                   unname(est$eq2$coefficients), est$eq2$sigma)),
              fx("male_imputation_gap_estimates.csv"))

# What .do.jmale.predict starts from: the female e0 with the reconstructed medians, and the male
# e0 as e0.jmale.predict reads it
e0f <- bayesLife:::get.e0.reconstructed(pred$e0.matrix.reconstructed, m$meta)
e0m <- bayesLife:::get.wpp.e0.data.for.countries(m$meta, sex = "M", my.e0.file = mfile,
                                                 my.locations.file = locfile,
                                                 verbose = FALSE)$e0.matrix
stopifnot(identical(dim(e0f), dim(e0m)), identical(rownames(e0f), rownames(e0m)),
          as.integer(colnames(e0f)) == codes, as.integer(colnames(e0m)) == codes,
          rownames(e0f)[pred$present.year.index] == "1958")
last_male <- apply(e0m, 2, function(v) max(which(!is.na(v))))
to_fill <- pred$present.year.index - last_male
cat("M: male years to fill before 1958:", paste(codes, to_fill, sep = ": ", collapse = ", "), "\n")
# 90007's female e0 is missing in 1958, so its male e0 too: one year to fill, within the projection
stopifnot(identical(unname(to_fill), c(1L, 3L, 0L, 0L, 0L, 1L)))
write_fixture(long(e0f), fx("male_imputation_female_data.csv"))
write_fixture(long(e0m), fx("male_imputation_male_data.csv"))

# ---------------------------------------------------------------------------------------------
# bayesLife's male projection: it stops at 90002
jdir <- file.path(sim, "predictions", "joint_male")
set.seed(21)
res <- tryCatch(e0.jmale.predict(pred, estimates = est, my.e0.file = mfile,
                                 my.locations.file = locfile, save.as.ascii = 0, verbose = FALSE),
                error = function(e) e)
stopifnot(inherits(res, "error"))
call1 <- deparse(conditionCall(res))[1]
cat("M: e0.jmale.predict stopped:", conditionMessage(res), "in", call1, "\n")
# the stop is in equation 1's `while`, the first time it tests the first trajectory's gap
stopifnot(conditionMessage(res) == "missing value where TRUE/FALSE needed",
          startsWith(call1, "while (Gt < min(Gprev, gap.lim[1]) || Gt > gap.lim[2]) Gt <- Gtdeterm"))
written <- sort(as.integer(sub("traj_country([0-9]+)[.]rda", "\\1",
                               list.files(jdir, pattern = "^traj_country"))))
stopifnot(identical(written, 90001L))
load(file.path(jdir, "traj_country90001.rda"))
stopped_90001 <- trajectories

# ---------------------------------------------------------------------------------------------
# The same with bayesLife's weights extended to every year it fills: its own e0.jmale.predict,
# with adj.factors = rep(1, n) added to its call of .do.jmale.predict (W[1:n] <- adj.factors then
# makes W n ones)
jmale_predict_weights1 <- function(n) {
    f <- bayesLife::e0.jmale.predict
    b <- body(f)
    i <- which(vapply(as.list(b), function(s)
        any(grepl(".do.jmale.predict(", deparse(s), fixed = TRUE)), NA))
    stopifnot(length(i) == 1)
    s <- b[[i]]
    stopifnot(identical(s[[1]], as.name("<-")), identical(s[[3]][[1]], as.name(".do.jmale.predict")),
              is.null(s[[3]]$adj.factors))
    s[[3]]$adj.factors <- rep(1, n)
    b[[i]] <- s
    body(f) <- b
    f
}
set.seed(21)
fixed <- jmale_predict_weights1(nrow(e0m))(pred, estimates = est, my.e0.file = mfile,
                                           my.locations.file = locfile, save.as.ascii = 0,
                                           verbose = FALSE)
mpred <- get.e0.jmale.prediction(fixed)
mt <- do.call(rbind, lapply(codes, function(code) {
    tr <- get.e0.trajectories(mpred, code)
    data.frame(country_code = code, year = rep(as.integer(rownames(tr)), ncol(tr)),
               traj = rep(seq_len(ncol(tr)), each = nrow(tr)), value = as.vector(tr))
}))
stopifnot(!anyNA(mt$value))
# before 90002, the run with weights extended is bayesLife's own: the same draws, the same values
stopifnot(identical(unname(get.e0.trajectories(mpred, 90001)), unname(stopped_90001)))
write_fixture(mt, fx("male_imputation_male_traj.csv"))
filled <- long(mpred$e0.matrix.reconstructed)
filled <- filled[is.na(long(e0m)$value) & !is.na(filled$value), ]
stopifnot(nrow(filled) == sum(pmax(to_fill, 0)))
write_fixture(filled, fx("male_imputation_male_filled.csv"))

write_fixture(data.frame(key = c("jmale_error", "jmale_error_call", "stopped_at", "years_to_fill",
                                 "projected_years", "jmale_written"),
                         value = c(conditionMessage(res), call1, "90002", "3",
                                   as.character(pred$nr.projections),
                                   paste(written, collapse = ";"))),
              fx("male_imputation_outcome.csv"))
cat("M: with the weights extended,", nrow(mt), "male trajectory values; filled",
    paste(filled$country_code, filled$year, collapse = ", "), "\n")
unlink(c(sim, tdir), recursive = TRUE)
writeLines(capture.output(sessionInfo()), fx("sessionInfo_male_imputation.txt"))
