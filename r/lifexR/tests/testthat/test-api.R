# lifexR as a swap-in: the same signatures as bayesLife, the annual-only errors, the options,
# the engine switch, the version check, the fallback rule, and a run folder that bayesLife alone
# can read and continue.

seven <- c("run.e0.mcmc", "continue.e0.mcmc", "run.e0.mcmc.extra", "e0.predict",
           "e0.predict.extra", "e0.jmale.estimate", "e0.jmale.predict")

test_that("the seven functions have bayesLife's names, arguments and defaults", {
    for (f in seven)
        expect_identical(formals(getExportedValue("lifexR", f)),
                         formals(getExportedValue("bayesLife", f)), info = f)
    # and mask bayesLife's when attached
    for (f in seven) expect_identical(get(f), getExportedValue("lifexR", f), info = f)
})

test_that("the five-year model stops with the message", {
    dir <- withr::local_tempdir()
    expect_error(run.e0.mcmc(nr.chains = 1, iter = 5, output.dir = dir),
                 "annual model only. annual = FALSE .* bayesLife::run.e0.mcmc\\(\\)")
    # bayesLife's bundled run is a five-year simulation
    five <- file.path(withr::local_tempdir(), "five")
    dir.create(five)
    file.copy(list.files(ex_data(), full.names = TRUE), five, recursive = TRUE)
    msg <- "annual model only, and this is a five-year simulation"
    expect_error(continue.e0.mcmc(iter = 2, output.dir = five), msg)
    expect_error(run.e0.mcmc.extra(sim.dir = five, countries = 908), msg)
    expect_error(e0.predict(sim.dir = five, output.dir = withr::local_tempdir()), msg)
    expect_error(e0.predict.extra(sim.dir = five, countries = 908), msg)
    expect_error(e0.jmale.estimate(get.e0.mcmc(five)), "bayesLife::e0.jmale.estimate")
    expect_error(e0.jmale.predict(get.e0.prediction(five)), "bayesLife::e0.jmale.predict")
})

test_that("lifexR.options checks and restores its options", {
    o <- lifexR.options()
    expect_identical(o$engine, "lifex")
    expect_identical(o$rng, "lifex")
    expect_error(lifexR.options(engine = "fast"))
    expect_error(lifexR.options(fixes = list(lower_bound = 3)), "not valid")
    expect_error(lifexR.options(fixes = list(mortcast_ax = "last")), "lifex's, not lifexR's")
    expect_error(lifexR.options(colour = 1), "unknown option")
    old <- lifexR.options(fixes = list(lower_bound = c(10, 50)), threads = 2)
    expect_identical(lifexR.options()$fixes$lower_bound, c(10, 50))
    lifexR.options(old)
    expect_identical(lifexR.options(), o)
})

test_that("a run is a bayesLife run: bayesLife's sampler in its meta, and bayesLife continues it", {
    r <- lx_test_run()
    expect_identical(r$m$meta$mcmc.options$estimation.function, "e0.mcmc.sampling")
    expect_identical(bayesLife::e0mcmc.options(annual = TRUE)$estimation.function, "e0.mcmc.sampling")
    expect_true(file.exists(file.path(r$dir, "lifexR.json")))
    dir <- file.path(withr::local_tempdir(), "copy")
    dir.create(dir)
    file.copy(list.files(r$dir, full.names = TRUE), dir, recursive = TRUE)
    m <- quietly(bayesLife::continue.e0.mcmc(iter = 4, output.dir = dir, verbose.iter = 0))
    expect_identical(m$mcmc.list[[1]]$finished.iter, 44)
    # and lifexR continues a run that bayesLife made
    m <- quietly(continue.e0.mcmc(iter = 4, output.dir = dir, verbose.iter = 0))
    expect_identical(m$mcmc.list[[2]]$finished.iter, 48)
    expect_identical(get.e0.mcmc(dir)$meta$mcmc.options$estimation.function, "e0.mcmc.sampling")
})

test_that("the sampler is put back after an error", {
    dir <- withr::local_tempdir()
    local_mocked_bindings(lx_chain_advance = function(chain, end) stop("an interrupted chain"))
    expect_error(quietly(run.e0.mcmc(nr.chains = 1, iter = 5, annual = TRUE, output.dir = dir,
                                     replace.output = TRUE, verbose.iter = 0)),
                 "an interrupted chain")
    expect_identical(bayesLife::e0mcmc.options(annual = TRUE)$estimation.function, "e0.mcmc.sampling")
    expect_identical(get.e0.mcmc(dir)$meta$mcmc.options$estimation.function, "e0.mcmc.sampling")
})

test_that("engine = \"bayesLife\" runs bayesLife's own functions", {
    old <- lifexR.options(engine = "bayesLife")
    withr::defer(lifexR.options(old))
    dir <- withr::local_tempdir()
    m <- quietly(run.e0.mcmc(nr.chains = 1, iter = 3, thin = 1, annual = TRUE, output.dir = dir,
                             replace.output = TRUE, verbose.iter = 0))
    expect_false(file.exists(file.path(dir, "lifexR.json")))
    expect_identical(m$mcmc.list[[1]]$finished.iter, 3)
})

test_that("another version of bayesLife stops the compute functions", {
    local_mocked_bindings(.lx_installed_versions = function() c(bayesLife = "5.4.0", bayesTFR = "7.4.5"))
    expect_error(run.e0.mcmc(annual = TRUE, output.dir = withr::local_tempdir()),
                 "tested with bayesLife 5.3-1 .*bayesLife 5.4.0 .*allow.untested")
    old <- lifexR.options(allow.untested = TRUE)
    withr::defer(lifexR.options(old))
    expect_error(run.e0.mcmc(output.dir = withr::local_tempdir()), "annual model only")
})

test_that("the gap model's estimates are bayesLife's", {
    r <- lx_test_run()
    ours <- e0.jmale.estimate(r$m)
    theirs <- bayesLife::e0.jmale.estimate(r$m)
    # lifex reproduces R's arithmetic on Apple Silicon, fused multiply-adds included; R on other
    # systems (Windows, built by Rtools' gcc) rounds without them, so its nlm takes slightly
    # different steps and stops at a point that differs within nlm's own tolerances (1e-6).
    # Measured on Windows with R 4.6.2: the estimates agree to about 7e-7, relatively.
    if (apple_silicon()) expect_identical(ours, theirs) else expect_equal(ours, theirs, tolerance = 1e-5)
})

test_that("settings lifex has not ported run bayesLife's own code, with a message", {
    r <- lx_test_run()
    expect_message(ours <- e0.jmale.estimate(r$m, estDof.eq1 = FALSE), "estDof.eq1 = FALSE.*bayesLife's own code")
    expect_identical(ours, bayesLife::e0.jmale.estimate(r$m, estDof.eq1 = FALSE))
    expect_message(suppressWarnings(e0.jmale.estimate(r$m, constant.gap.eq2 = FALSE)),
                   "constant.gap.eq2 = FALSE")
    expect_message(utils::capture.output(e0.jmale.predict(r$p, resample.outrange = FALSE,
                                                          verbose = FALSE)),
                   "resample.outrange = FALSE")
})

test_that("snowFT's arguments are accepted and ignored with parallel = TRUE", {
    dir <- withr::local_tempdir()
    expect_message(utils::capture.output(run.e0.mcmc(nr.chains = 2, iter = 3, thin = 1, annual = TRUE,
                                       output.dir = dir, replace.output = TRUE, parallel = TRUE,
                                       nr.nodes = 2, verbose.iter = 0, cltype = "SOCK")),
                   "snowFT ignored: cltype")
    old <- lifexR.options(rng = "R")
    withr::defer(lifexR.options(old))
    expect_error(run.e0.mcmc(annual = TRUE, parallel = TRUE, output.dir = withr::local_tempdir()),
                 "sequential runs only")
})

test_that("only another sampler than bayesLife's own is refused", {
    dir <- withr::local_tempdir()
    expect_error(run.e0.mcmc(annual = TRUE, output.dir = dir,
                             mcmc.options = list(estimation.function = "my.sampler")),
                 "your own mcmc.options\\$estimation.function")
    m <- quietly(run.e0.mcmc(nr.chains = 1, iter = 3, thin = 1, annual = TRUE, output.dir = dir,
                             replace.output = TRUE, verbose.iter = 0,
                             mcmc.options = list(estimation.function = "e0.mcmc.sampling")))
    expect_identical(m$mcmc.list[[1]]$finished.iter, 3)
    expect_true(file.exists(file.path(dir, "lifexR.json")))
})
