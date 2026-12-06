# A female trajectory that falls below e0 0 in the year before its last: bayesLife's spread
# look-up gives NA, rnorm() returns NaN (drawing nothing) and warns "NAs produced", and e0.predict
# goes on, its summaries without the NaN; the male projection then stops at that population
# ("missing value where TRUE/FALSE needed", in predict.one.trajectory's `if` on the female year).
# lifexR does the same, with bayesLife's error (message and call) and, with R's generator, R's
# generator after it; with the fix stop_negative_e0 it stops in the female projection.
# Synthetic data: four populations, the third with e0 falling to about 0.5 in the present year,
# so that many of its trajectories are below 0 a year later.

negative_files <- function(dir) {
    yrs <- 1900:1960
    set.seed(11)
    e0 <- rbind(40 + 0.45 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)),
                50 + 0.40 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)),
                0.5 + 0.2 * (1958 - yrs) + 0.1 * sin(yrs),
                45 + 0.50 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)))
    e0[3, yrs > 1958] <- NA
    write_e0 <- function(m, file) {
        d <- data.frame(country_code = 90001:90004, name = paste("Synthetic", 1:4),
                        include_code = 2L, last.observed = 1960L)
        d <- cbind(d, matrix(sprintf("%.15g", m), nrow = 4, dimnames = list(NULL, yrs)))
        d[d == "NA"] <- NA
        write.table(d, file, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
    }
    f <- file.path(dir, "e0F.txt"); m <- file.path(dir, "e0M.txt"); l <- file.path(dir, "loc.txt")
    write_e0(e0, f)
    # male e0 observed to the present year, so that no male year is imputed before it
    write_e0(0.93 * e0, m)
    write.table(data.frame(country_code = 90001:90004, name = paste("Synthetic", 1:4),
                           location_type = 4), l, sep = "\t", row.names = FALSE, quote = TRUE)
    list(female = f, male = m, locations = l)
}

# Given estimates: the gap model cannot be estimated on these files (the male e0 is a fixed share
# of the female, so the gaps have no residuals).
negative_estimates <- list(
    eq1 = list(coefficients = c("(Intercept)" = 0.5, e0.1953 = -0.01, Gprev = 0.9, e0 = 0.012,
                                e0d75 = -0.05), sigma = 0.2, dof = 4),
    eq2 = list(coefficients = c(Gprev = 0.98), sigma = 0.34, dof = NULL))

# Everything a prediction does: its trajectories, quantiles and means, its warnings (message and
# call), its male projection's error (message and call) with the male files written before it,
# and R's generator after the error.
negative_predict <- function(engine, rng, sim, files, out, fixes = list()) {
    old <- lifexR.options(engine = engine, rng = rng, fixes = fixes)
    on.exit(lifexR.options(old))
    w <- list()
    p <- tryCatch(withCallingHandlers(
        quietly(e0.predict(sim.dir = sim, end.year = 1960, burnin = 100, nr.traj = 40, seed = 9,
                           predict.jmale = FALSE, output.dir = out, verbose = FALSE)),
        warning = function(x) {
            w[[length(w) + 1]] <<- list(conditionMessage(x), deparse(conditionCall(x)))
            invokeRestart("muffleWarning")
        }), error = function(e) conditionMessage(e))
    if (is.character(p)) return(list(error = p))
    jm <- tryCatch(quietly(e0.jmale.predict(p, estimates = negative_estimates,
                                            my.e0.file = files$male,
                                            my.locations.file = files$locations,
                                            save.as.ascii = 0, verbose = FALSE)),
                   error = function(e) e)
    seed <- .Random.seed
    jdir <- file.path(out, "predictions", "joint_male")
    list(traj = lapply(90001:90004, function(code) get.e0.trajectories(p, code)),
         quantiles = p$quantiles, mean.sd = p$traj.mean.sd, warnings = w, jmale = jm,
         jmale.files = sort(list.files(jdir, pattern = "^traj_country")), seed = seed)
}

negative_setup <- function() {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    files <- negative_files(dir)
    sim <- file.path(dir, "sim")
    old <- lifexR.options(engine = "bayesLife")
    on.exit(lifexR.options(old))
    quietly(run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = sim,
                        annual = TRUE, start.year = 1905, present.year = 1958, wpp.year = 2019,
                        my.e0.file = files$female, my.locations.file = files$locations,
                        use.wpp.data = FALSE, seed = 5, verbose = FALSE))
    list(dir = dir, files = files, sim = sim)
}

test_that("NaN in the last year, R's warnings and the male projection's stop are bayesLife's", {
    skip_on_cran()
    s <- negative_setup()
    b <- negative_predict("bayesLife", "R", s$sim, s$files, file.path(s$dir, "b"))
    nan <- is.nan(b$traj[[3]])
    # the case: NaN only in 90003's last year, one warning each, and the male projection stops
    # there after writing the two populations before it
    expect_gt(sum(nan), 0)
    expect_true(all(nan[rownames(b$traj[[3]]) != "1960", ] == FALSE))
    expect_false(any(sapply(b$traj[-3], function(t) anyNA(t))))
    expect_length(b$warnings, sum(nan))
    expect_identical(unique(vapply(b$warnings, `[[`, "", 1)), "NAs produced")
    expect_s3_class(b$jmale, "error")
    expect_identical(conditionMessage(b$jmale), "missing value where TRUE/FALSE needed")
    expect_match(deparse(conditionCall(b$jmale))[1], "^if \\(ftraj\\[time\\] <= maxe0\\) \\{")
    expect_identical(b$jmale.files, c("traj_country90001.rda", "traj_country90002.rda"))
    # lifexR with lifex's streams: the same kind of outcome
    x <- negative_predict("lifex", "lifex", s$sim, s$files, file.path(s$dir, "x"))
    xnan <- is.nan(x$traj[[3]])
    expect_gt(sum(xnan), 0)
    expect_true(all(xnan[rownames(x$traj[[3]]) != "1960", ] == FALSE))
    expect_identical(x$warnings, rep(list(b$warnings[[1]]), sum(xnan)))
    expect_false(anyNA(x$quantiles))
    # the same error, message and call (the condition objects identical)
    expect_identical(x$jmale, b$jmale)
    expect_identical(x$jmale.files, b$jmale.files)
    # with R's generator, everything is bayesLife's, R's generator after the stop included
    # (shown on Apple Silicon)
    skip_if_not(apple_silicon(), "the replay of R's arithmetic is shown on Apple Silicon only")
    r <- negative_predict("lifex", "R", s$sim, s$files, file.path(s$dir, "r"))
    expect_identical(r, b)
})

test_that("the fix stop_negative_e0 stops the female projection", {
    skip_on_cran()
    s <- negative_setup()
    f <- negative_predict("lifex", "lifex", s$sim, s$files, file.path(s$dir, "f"),
                          fixes = list(stop_negative_e0 = TRUE))
    expect_match(f$error, "country 90003: a trajectory reached e0 -")
    expect_match(f$error, "the fix stop_negative_e0 stops here")
    expect_error(lifexR.options(fixes = list(stop_negative_e0 = 1)), "not valid")
})
