# bayesLife's own tests of its runs, in annual versions (bayesLife-tests-annual.R says what was
# changed and why), run through lifexR.  Each passes under bayesLife:: as well; the long test
# (LIFEXR_LONG_TESTS) checks that too.

source(test_path("bayesLife-tests-annual.R"), local = TRUE)

run_annual_test <- function(name, engine = "lifex") {
    old <- lifexR.options(engine = engine)
    withr::defer(lifexR.options(old))
    withr::local_options(list(warn = -1))
    res <- NULL
    utils::capture.output(res <- suppressMessages(get(name)()))
    res
}

for (name in c("annual.test.run.annual.simulation", "annual.test.estimate.mcmc",
               "annual.test.run.mcmc.simulation.auto", "annual.test.estimate.mcmc.with.overwrites",
               "annual.test.imputation", "annual.test.reproduce.simulation"))
    local({
        n <- name
        test_that(paste("bayesLife's", sub("^annual[.]", "", n), "(annual) passes through lifexR"), {
            expect_true(run_annual_test(n))
        })
    })

test_that("user files merged with WPP's data in an annual run fail as in bayesLife", {
    for (f in annual.test.user.files) expect_as_bayesLife(f)
})

test_that("the annual versions pass under bayesLife itself", {
    skip_unless_long()
    for (name in c("annual.test.estimate.mcmc", "annual.test.imputation",
                   "annual.test.estimate.mcmc.with.overwrites"))
        expect_true(run_annual_test(name, engine = "bayesLife"), label = name)
})
