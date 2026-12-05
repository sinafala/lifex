# With lifexR.options(rng = "R") a sequential run is bayesLife's for the same seed: each engine
# runs in its own R process (bayesLife keeps state between runs in one session, its issue #18),
# and every file of the two run folders must be the same: the trace files and the text outputs
# byte for byte, the .rda objects identical but for the folders' paths.  Shown on Apple Silicon,
# where lifex reproduces R's arithmetic; elsewhere R's own arithmetic may differ.

replay_run <- function(engine, dir) {
    suppressPackageStartupMessages(library(lifexR))
    lifexR.options(engine = engine, rng = "R")
    utils::capture.output({
        m <- run.e0.mcmc(nr.chains = 2, iter = 30, thin = 3, annual = TRUE, output.dir = dir,
                         seed = 17, verbose.iter = 0)
        m <- run.e0.mcmc.extra(sim.dir = dir, countries = c(900, 908), burnin = 0)
        p <- e0.predict(m, burnin = 6, nr.traj = 12, end.year = 2070, seed = 5, verbose = FALSE)
        m <- continue.e0.mcmc(iter = 6, output.dir = dir, verbose.iter = 0)
    })
    invisible()
}

# An object as loaded from a run folder, with the folder's path in its strings replaced.
load_rda <- function(file, dir) {
    env <- new.env()
    load(file, envir = env)
    x <- as.list(env)
    dir <- normalizePath(dir)
    fix <- function(s) gsub(dir, "<dir>", gsub(normalizePath(dir, mustWork = FALSE), "<dir>", s,
                                               fixed = TRUE), fixed = TRUE)
    rapply(x, fix, classes = "character", how = "replace")
}

test_that("with rng = \"R\" a sequential run is bayesLife's for the same seed", {
    skip_on_cran()
    skip_if_not(apple_silicon(), "the replay of R's arithmetic is shown on Apple Silicon only")
    skip_if_not_installed("callr")
    a <- file.path(withr::local_tempdir(), "bayesLife")
    b <- file.path(withr::local_tempdir(), "lifexR")
    callr::r(replay_run, list("bayesLife", a))
    callr::r(replay_run, list("lifex", b))
    fa <- sort(list.files(a, recursive = TRUE))
    fb <- sort(list.files(b, recursive = TRUE))
    expect_identical(setdiff(fb, fa), c("lifexR.json", "predictions/lifexR.json"))
    expect_identical(setdiff(fa, fb), character(0))
    rda <- grepl("[.]rda$", fa)
    # the chains, the meta, the predictions and a trajectory file per country and sex
    expect_gt(sum(rda), 2 * 180)
    for (f in fa[!rda]) {
        same <- identical(readBin(file.path(a, f), "raw", file.size(file.path(a, f))),
                          readBin(file.path(b, f), "raw", file.size(file.path(b, f))))
        expect_true(same, label = f)
    }
    for (f in fa[rda])
        expect_true(identical(load_rda(file.path(a, f), a), load_rda(file.path(b, f), b),
                              ignore.environment = TRUE, ignore.bytecode = TRUE,
                              ignore.srcref = TRUE), label = f)
})
