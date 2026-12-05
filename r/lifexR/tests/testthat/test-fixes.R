# The fixes of lifexR.options(fixes = ...): off by default (the tests above are bayesLife's
# behaviour), each doing what its name says when set.

test_that("lower_bound bounds the female trajectories", {
    r <- lx_test_run()
    old <- lifexR.options(fixes = list(lower_bound = c(84, 3)))
    withr::defer(lifexR.options(old))
    p <- quietly(e0.predict(r$m, burnin = 10, end.year = 2040, seed = 4, predict.jmale = FALSE,
                            output.dir = withr::local_tempdir(), verbose = FALSE))
    # the bound acts on every projected year, those imputed before the present year included
    tr <- get.e0.trajectories(p, "Nigeria")
    expect_true(all(tr >= 84))
    expect_lt(max(get.e0.trajectories(r$p, "Nigeria")[as.character(2021:2040), ]), 84)
    json <- readLines(file.path(p$output.directory, "lifexR.json"))
    expect_true(any(grepl("lower_bound", json)))
})

test_that("the gap model's fixes change what they name", {
    r <- lx_test_run()
    base <- e0.jmale.estimate(r$m)
    old <- lifexR.options(fixes = list(gap_ref_year = 1960))
    withr::defer(lifexR.options(old))
    ref <- e0.jmale.estimate(r$m)
    expect_false(identical(ref$eq1$coefficients, base$eq1$coefficients))
    lifexR.options(fixes = list(gap_min_e0d75 = 1e9))
    expect_warning(drop <- e0.jmale.estimate(r$m), "without its \\(e0 - 75\\)\\+ term")
    expect_identical(unname(drop$eq1$coefficients["e0d75"]), 0)
    expect_length(drop$eq1$coefficients, 5)
    lifexR.options(fixes = list(gap_eq2_sigma_fallback = 0.3429213))
    expect_identical(lifexR:::.lx_gap_eq2_sigma(NaN), 0.3429213)
    expect_identical(lifexR:::.lx_gap_eq2_sigma(0.2), 0.2)
    expect_identical(e0.jmale.estimate(r$m), base)
})
