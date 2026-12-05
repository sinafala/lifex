# bayesLife's readers, plots, maps, tables, converters and stores (the plan's class ii), and the
# functions that read a run's outputs (class i-b), on a lifexR run.  They are bayesLife's own
# functions: each must do on a lifexR run what it does on bayesLife's own run of the same
# settings (succeed, or fail with the same error: some of bayesLife's functions fail on any short
# annual run), and the checks below that it succeeds where it should.

plots <- function(expr) {
    f <- tempfile(fileext = ".pdf")
    grDevices::pdf(f)
    on.exit(grDevices::dev.off())
    force(expr)
    invisible()
}

test_that("bayesLife's readers do on a lifexR run what they do on bayesLife's", {
    r <- lx_test_run()
    m <- get.e0.mcmc(r$dir)
    p <- get.e0.prediction(r$dir)
    expect_true(has.e0.mcmc(r$dir))
    expect_s3_class(m, "bayesLife.mcmc.set")
    expect_s3_class(e0.mcmc(m, 1), "bayesLife.mcmc")
    expect_length(e0.mcmc.list(m), 2)
    expect_true(has.e0.prediction(sim.dir = r$dir))
    expect_identical(basename(available.e0.predictions(r$dir)), "predictions")
    expect_true(has.e0.jmale.prediction(p))
    expect_s3_class(get.e0.jmale.prediction(p), "bayesLife.prediction")
    th <- sub("^thinned_mcmc_", "", list.files(r$dir, pattern = "^thinned_mcmc_"))
    expect_s3_class(get.thinned.e0.mcmc(m, thin = as.integer(sub("_.*", "", th)),
                                        burnin = as.integer(sub(".*_", "", th))),
                    "bayesLife.mcmc.set")
    tr <- get.e0.parameter.traces(m$mcmc.list, burnin = 10)
    expect_identical(colnames(tr), e0.parameter.names.extended())
    trc <- get.e0.parameter.traces.cs(m$mcmc.list, get.country.object("Japan", m$meta), burnin = 10)
    expect_true(all(is.finite(tr)) && all(is.finite(trc)))
    expect_identical(dim(get.e0.trajectories(p, "Japan")), c(41L, p$nr.traj))
    expect_s3_class(e0.coda.list.mcmc(m, burnin = 10), "mcmc.list")
    tbl <- e0.trajectories.table(p, "Japan", pi = c(80, 95))
    expect_true(all(is.finite(tbl[as.character(2021:2060), "median"])))
    expect_identical(quietly(summary(p, country = "Japan"))$nr.traj, p$nr.traj)
    expect_true(nrow(get.countries.table(p)) > 180)
    expect_null(get.e0.shift(392, p))
    # and the same as on bayesLife's run
    for (f in list(
        function(d) get.e0.mcmc(d, low.memory = FALSE, burnin = 10),
        function(d) summary(get.e0.mcmc(d), burnin = 10),
        function(d) summary(get.e0.mcmc(d), country = "Japan", burnin = 10),
        function(d) summary(get.e0.prediction(d), country = "Japan"),
        function(d) summary(get.e0.jmale.prediction(get.e0.prediction(d)), country = "Japan"),
        function(d) e0.trajectories.table(get.e0.prediction(d), "Japan", both.sexes = TRUE),
        function(d) get.e0.parameter.traces(get.e0.mcmc(d)$mcmc.list, par.names = "z"),
        function(d) e0.coda.list.mcmc(sim.dir = d, country = "France", burnin = 10),
        function(d) get.e0.map.parameters(get.e0.prediction(d)),
        function(d) e0.parameter.names.cs.extended(392)))
        expect_as_bayesLife(f)
})

test_that("bayesLife's plots do on a lifexR run what they do on bayesLife's", {
    r <- lx_test_run()
    m <- get.e0.mcmc(r$dir)
    p <- get.e0.prediction(r$dir)
    out <- withr::local_tempdir()
    plots({
        e0.DLcurve.plot(m, "Japan", burnin = 10)
        e0.trajectories.plot(p, "Japan", pi = c(80, 95))
        e0.trajectories.plot(p, "Japan", both.sexes = TRUE)
        e0.partraces.plot(m)
        e0.partraces.cs.plot("Japan", m)
        e0.pardensity.plot(m, burnin = 10)
        e0.pardensity.cs.plot("Japan", m, burnin = 10)
        e0.gap.plot(p, "Japan")
        e0.joint.plot(p, "Japan", years = c(2025, 2050))
    })
    quietly({
        e0.DLcurve.plot.all(m, output.dir = out, burnin = 10, output.type = "pdf")
        e0.trajectories.plot.all(p, output.dir = out, output.type = "pdf")
        e0.gap.plot.all(p, output.dir = out, output.type = "pdf")
        e0.joint.plot.all(p, output.dir = out, output.type = "pdf", years = 2050)
    })
    expect_true(length(list.files(out, pattern = "[.]pdf$")) > 4 * 180)
    for (f in list(
        function(d) plots(e0.DLcurve.plot(get.e0.mcmc(d), "Japan", predictive.distr = TRUE)),
        function(d) plots({e0.DLcurve.plot(get.e0.mcmc(d), "Japan", burnin = 10)
                           e0.parDL.plot(get.e0.mcmc(d), "Japan", burnin = 10)}),
        function(d) plots(e0.pardensity.plot(sim.dir = d, burnin = 10)),
        function(d) plots(e0.partraces.cs.plot(country = "JPN", sim.dir = d)),
        function(d) e0.ggmap(get.e0.prediction(d), year = 2050),
        function(d) plots(e0.map(get.e0.prediction(d), year = 2050)),
        function(d) e0.map.gvis(get.e0.prediction(d), year = 2050)))
        expect_as_bayesLife(f)
})

test_that("bayesLife's converters and stores work on a lifexR run", {
    dir <- copy_run("lifex")
    out <- withr::local_tempdir()
    quietly(convert.e0.trajectories(dir, n = 5, output.dir = out))
    expect_true(file.exists(file.path(out, "F", "ascii_trajectories.csv")))
    expect_true(file.exists(file.path(out, "M", "ascii_trajectories.csv")))
    quietly(write.e0.projection.summary(dir, output.dir = out))
    expect_true(length(list.files(out, pattern = "projection_summary", recursive = TRUE)) >= 4)
    quietly(store.bayesLife.prediction(get.e0.prediction(dir), output.dir = out))
    expect_true(file.exists(file.path(out, "prediction.rda")))
    for (f in list(
        function(d) convert.e0.trajectories(d, n = "all", output.dir = tempfile()),
        function(d) write.e0.projection.summary(d, output.dir = tempfile(), adjusted = TRUE)))
        expect_as_bayesLife(f)
})

test_that("bayesLife's diagnostics and DL curves do on a lifexR run what they do on bayesLife's", {
    dir <- copy_run("lifex")
    m <- get.e0.mcmc(dir)
    th <- quietly(create.thinned.e0.mcmc(m, thin = 2, burnin = 10, output.dir = dir))
    expect_s3_class(th, "bayesLife.mcmc.set")
    expect_true(file.exists(store.bayesLife.convergence(
        structure(list(), class = "bayesLife.convergence"), 1, 10, dir)))
    cov <- quietly(e0.dl.coverage(dir, burnin = 10))
    expect_true(is.numeric(cov$total.coverage))
    x <- seq(40, 90, length = 20)
    expect_identical(ncol(e0.world.dlcurves(x, m, burnin = 10)), 20L)
    expect_identical(ncol(e0.country.dlcurves(x, m, "Japan", burnin = 10)), 20L)
    cobj <- get.country.object("Japan", m$meta)
    expect_identical(ncol(e0.get.dlcurves(x, m$mcmc.list, cobj$code, cobj$index, burnin = 10,
                                          nr.curves = 5)), 20L)
    for (f in list(
        function(d) e0.diagnose(d, thin = 1, burnin = 10, verbose = FALSE),
        function(d) e0.raftery.diag(get.e0.mcmc(d), burnin = 10),
        function(d) get.e0.convergence.all(d),
        # bayesLife's compute.residuals fails on any run with missing e0 (here the aggregates)
        function(d) compute.residuals(d, burnin = 10),
        function(d) e0.dl.coverage(d, burnin = 10)))
        expect_as_bayesLife(f)
})

test_that("bayesLife's median adjustments work on a lifexR run", {
    dir <- copy_run("lifex")
    p <- get.e0.prediction(dir)
    i <- get.country.object("Japan", p$mcmc.set$meta)$index
    yrs <- as.character(2030:2040)
    before <- p$quantiles[i, "0.5", yrs]
    shifted <- quietly(e0.median.shift(dir, country = "Japan", shift = 1.5, from = 2030, to = 2040))
    expect_equal(summary(shifted, country = "Japan")$projections[yrs, "50%"], before + 1.5,
                 ignore_attr = TRUE)
    set <- quietly(e0.median.set(dir, country = "Japan", values = c(90, 91), years = 2050:2051))
    expect_equal(summary(set, country = "Japan")$projections[c("2050", "2051"), "50%"], c(90, 91),
                 ignore_attr = TRUE)
    quietly(e0.median.reset(dir, countries = "Japan"))
    expect_s3_class(quietly(e0.median.adjust.jmale(dir, countries = "Japan")), "bayesLife.prediction")
    for (f in list(
        function(d) e0.median.reset(d, joint.male = TRUE),
        function(d) e0.shift.prediction.to.wpp(d),
        function(d) e0.shift.prediction.to.wpp(d, joint.male = TRUE)))
        expect_as_bayesLife(f)
})

test_that("bayesLife's subnational projections work on a lifexR run", {
    # as bayesLife's own annual subnational test: the template's 2010-2015 column as 2013
    tmpl <- read.delim(file.path(find.package("bayesLife"), "extdata", "subnational_e0_template.txt"),
                       check.names = FALSE)
    fileF <- tempfile()
    fileM <- tempfile()
    datF <- data.frame(tmpl[, c("country_code", "country_name", "reg_code", "name")],
                       "2013" = tmpl[["2010-2015"]], check.names = FALSE)
    write.table(datF, fileF, sep = "\t", row.names = FALSE)
    datF[["2013"]] <- datF[["2013"]] * 0.95
    write.table(datF, fileM, sep = "\t", row.names = FALSE)
    r <- lx_test_run()
    out <- withr::local_tempdir()
    preds <- quietly(e0.predict.subnat(c(36, 124), my.e0.file = fileF, sim.dir = r$dir,
                                       output.dir = out, start.year = 2016, end.year = 2030,
                                       annual = TRUE, predict.jmale = TRUE, my.e0M.file = fileM))
    expect_identical(sort(names(preds)), c("124", "36"))
    expect_identical(dim(get.e0.trajectories(preds[["124"]], "Alberta")), c(16L, r$p$nr.traj))
    expect_true(has.e0.jmale.prediction(get.rege0.prediction(out, 124)))
    for (f in list(
        function(d) e0.predict.subnat(c(36, 124), my.e0.file = fileF, sim.dir = d,
                                      output.dir = tempfile(), start.year = 2016, end.year = 2030,
                                      annual = TRUE),
        function(d) e0.jmale.predict.subnat(
            e0.predict.subnat(124, my.e0.file = fileF, sim.dir = d, output.dir = tempfile(),
                              start.year = 2016, end.year = 2030, annual = TRUE)[["124"]],
            my.e0.file = fileM)))
        expect_as_bayesLife(f)
})
