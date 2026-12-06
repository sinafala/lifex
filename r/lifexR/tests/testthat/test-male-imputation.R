# A country whose male e0 ends more years before the present year than the prediction projects:
# bayesLife's .do.jmale.predict fills the male years before the present year with weights W, one
# per projected year (NA beyond them), so the present year's gap is NA and the male projection
# stops at that country's first trajectory ("missing value where TRUE/FALSE needed", in the
# `while` that keeps a gap within its bounds).  lifexR stops there too, with bayesLife's error
# (message and call); with the fix impute_male_beyond_projection it fills every year with weight
# 1, which is what bayesLife computes when its weights reach every year it fills.  Synthetic data:
# four countries observed to the present year 1958, the first one's male e0 ending in 1957 (one
# year to fill), the second one's in 1955 (three); two projected years.

male_files <- function(dir) {
    yrs <- 1900:1958
    set.seed(12)
    e0 <- rbind(40 + 0.45 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)),
                50 + 0.40 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)),
                45 + 0.50 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)),
                42 + 0.42 * (yrs - 1900) + cumsum(rnorm(length(yrs), 0, 0.6)))
    male <- 0.93 * e0
    male[1, yrs > 1957] <- NA
    male[2, yrs > 1955] <- NA
    write_e0 <- function(m, last, file) {
        d <- data.frame(country_code = 90001:90004, name = paste("Synthetic", 1:4),
                        include_code = 2L, last.observed = last)
        d <- cbind(d, matrix(sprintf("%.15g", m), nrow = 4, dimnames = list(NULL, yrs)))
        d[d == "NA"] <- NA
        write.table(d, file, sep = "\t", row.names = FALSE, na = "NA", quote = FALSE)
    }
    f <- file.path(dir, "e0F.txt"); m <- file.path(dir, "e0M.txt"); l <- file.path(dir, "loc.txt")
    write_e0(e0, 1958L, f)
    write_e0(male, c(1957L, 1955L, 1958L, 1958L), m)
    write.table(data.frame(country_code = 90001:90004, name = paste("Synthetic", 1:4),
                           location_type = 4), l, sep = "\t", row.names = FALSE, quote = TRUE)
    list(female = f, male = m, locations = l)
}

# Given estimates: male e0 a fixed share of the female leaves the gap model nothing to estimate.
male_estimates <- list(
    eq1 = list(coefficients = c("(Intercept)" = 0.5, e0.1953 = -0.01, Gprev = 0.9, e0 = 0.012,
                                e0d75 = -0.05), sigma = 0.2, dof = 4),
    eq2 = list(coefficients = c(Gprev = 0.98), sigma = 0.34, dof = NULL))

# bayesLife's female run and prediction (two projected years), shared by every male projection.
male_setup <- function() {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    files <- male_files(dir)
    sim <- file.path(dir, "sim")
    old <- lifexR.options(engine = "bayesLife")
    on.exit(lifexR.options(old))
    quietly(run.e0.mcmc(sex = "F", nr.chains = 1, iter = 200, thin = 1, output.dir = sim,
                        annual = TRUE, start.year = 1905, present.year = 1958, wpp.year = 2019,
                        my.e0.file = files$female, my.locations.file = files$locations,
                        use.wpp.data = FALSE, seed = 5, verbose = FALSE))
    pred <- quietly(e0.predict(sim.dir = sim, end.year = 1960, burnin = 100, nr.traj = 40,
                               seed = 9, predict.jmale = FALSE, verbose = FALSE))
    list(files = files, pred = pred)
}

# bayesLife's e0.jmale.predict with its weights extended to n years (adj.factors = rep(1, n) in
# its call of .do.jmale.predict, which makes W n ones): the reference for the fix.
bayesLife_weights_extended <- function(n) {
    f <- bayesLife::e0.jmale.predict
    b <- body(f)
    i <- which(vapply(as.list(b), function(s)
        any(grepl(".do.jmale.predict(", deparse(s), fixed = TRUE)), NA))
    stopifnot(length(i) == 1)
    b[[i]][[3]]$adj.factors <- rep(1, n)
    body(f) <- b
    f
}

# A male projection from set.seed(21): its value or its error, R's generator after it, and the
# trajectories of the countries it wrote.
male_predict <- function(s, engine, rng, fixes = list(), fun = e0.jmale.predict) {
    old <- lifexR.options(engine = engine, rng = rng, fixes = fixes)
    on.exit(lifexR.options(old))
    set.seed(21)
    res <- tryCatch(quietly(fun(s$pred, estimates = male_estimates, my.e0.file = s$files$male,
                                my.locations.file = s$files$locations, save.as.ascii = 0,
                                verbose = FALSE)),
                    error = function(e) e)
    seed <- .Random.seed
    jdir <- file.path(s$pred$output.directory, "joint_male")
    files <- sort(list.files(jdir, pattern = "^traj_country"))
    traj <- lapply(files, function(f) {
        trajectories <- NULL
        load(file.path(jdir, f))
        trajectories
    })
    names(traj) <- files
    list(res = res, seed = seed, traj = traj)
}

test_that("the male projection stops where bayesLife's stops, with bayesLife's error", {
    skip_on_cran()
    s <- male_setup()
    b <- male_predict(s, "bayesLife", "R")
    expect_s3_class(b$res, "error")
    expect_identical(conditionMessage(b$res), "missing value where TRUE/FALSE needed")
    expect_match(deparse(conditionCall(b$res))[1],
                 "^while \\(Gt < min\\(Gprev, gap.lim\\[1\\]\\) \\|\\| Gt > gap.lim\\[2\\]\\) Gt <- Gtdeterm")
    expect_identical(names(b$traj), "traj_country90001.rda")
    # lifexR with lifex's streams: the same error, message and call, after the same country
    x <- male_predict(s, "lifex", "lifex")
    expect_identical(x$res, b$res)
    expect_identical(names(x$traj), names(b$traj))
    # with R's generator, everything is bayesLife's, R's generator after the stop included
    skip_if_not(apple_silicon(), "the replay of R's arithmetic is shown on Apple Silicon only")
    r <- male_predict(s, "lifex", "R")
    expect_identical(r, b)
})

test_that("the fix impute_male_beyond_projection fills every year, as bayesLife with its weights extended", {
    skip_on_cran()
    s <- male_setup()
    fix <- list(impute_male_beyond_projection = TRUE)
    x <- male_predict(s, "lifex", "lifex", fixes = fix)
    expect_s3_class(x$res, "bayesLife.prediction")
    expect_identical(names(x$traj), paste0("traj_country", 90001:90004, ".rda"))
    expect_false(anyNA(x$res$joint.male$quantiles))
    expect_error(lifexR.options(fixes = list(impute_male_beyond_projection = 1)), "not valid")
    skip_if_not(apple_silicon(), "the replay of R's arithmetic is shown on Apple Silicon only")
    b <- male_predict(s, "bayesLife", "R",
                      fun = bayesLife_weights_extended(nrow(s$pred$e0.matrix.reconstructed)))
    expect_s3_class(b$res, "bayesLife.prediction")
    r <- male_predict(s, "lifex", "R", fixes = fix)
    expect_identical(r$traj, b$traj)
    expect_identical(r$seed, b$seed)
    for (part in c("quantiles", "traj.mean.sd", "e0.matrix.reconstructed"))
        expect_identical(r$res$joint.male[[part]], b$res$joint.male[[part]], label = part)
    # the fix acts only beyond the projection: the country before it is as without the fix
    d <- male_predict(s, "lifex", "R")
    expect_identical(d$traj, r$traj[1])
})
