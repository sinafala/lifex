# With lifex's random streams (rng = "lifex", the default) a run continued in steps is one run
# without a stop: at the end of each chain lifexR keeps where its streams stand in
# lifexR-streams.json, and continue.e0.mcmc goes on from there.  The steps run in R processes of
# their own and set.seed() before each continuation, so the streams come from the file, not from
# the session or R's generator.  Without a state that matches the chain, a continuation starts
# new streams seeded from R's generator, as lifexR did before it kept the streams.

# Runs `steps` on the run folder `dir` in this R process.  Each step is a list: `step` ("run",
# "continue", or "bayesLife" for bayesLife's own continue.e0.mcmc), `iter`, and optionally
# `chain.ids`, `seed` (set.seed() before the step), `rng` (lifexR's option, "lifex" by default)
# and `threads`.
steps_run <- function(dir, steps) {
    suppressPackageStartupMessages(library(lifexR))
    for (s in steps) {
        lifexR.options(rng = if (is.null(s$rng)) "lifex" else s$rng, threads = s$threads)
        if (!is.null(s$seed)) set.seed(s$seed)
        utils::capture.output(switch(s$step,
            run = run.e0.mcmc(nr.chains = 2, iter = s$iter, thin = 3, annual = TRUE,
                              output.dir = dir, seed = 23, verbose.iter = 0),
            continue = continue.e0.mcmc(iter = s$iter, chain.ids = s$chain.ids, output.dir = dir,
                                        verbose.iter = 0),
            bayesLife = bayesLife::continue.e0.mcmc(iter = s$iter, output.dir = dir,
                                                    verbose.iter = 0)))
    }
    invisible()
}

# A named list with its components in the order of their names.  bayesLife's sampler keeps a
# chain in an environment and stores as.list() of it, which reverses the order of the components
# at each call (bayesLife's own e0.mcmc.sampling as lifexR's), so a chain stored after two calls
# has them in the opposite order to a chain stored after one or three; bayesLife reads them by
# name.
by_name <- function(x) {
    if (!is.list(x) || is.null(names(x))) return(x)
    a <- attributes(x)
    y <- x[order(names(x))]
    attributes(y) <- c(a[names(a) != "names"], list(names = names(y)))
    y
}

# The files of run folder `b` that differ from `a`'s (or that only one has), among those `keep`
# keeps: text files byte for byte, .rda objects but for the folders' paths and the order of the
# chains' components.  lifexR.json, lifexR's record of its calls, is left out.
differing_files <- function(a, b, keep = function(f) TRUE) {
    files <- function(d) Filter(function(f) f != "lifexR.json" && keep(f),
                                sort(list.files(d, recursive = TRUE)))
    fa <- files(a)
    fb <- files(b)
    if (!identical(fa, fb)) return(union(setdiff(fa, fb), setdiff(fb, fa)))
    same <- function(f) {
        pa <- file.path(a, f)
        pb <- file.path(b, f)
        if (grepl("[.]rda$", f))
            identical(lapply(load_rda(pa, a), by_name), lapply(load_rda(pb, b), by_name),
                      ignore.environment = TRUE, ignore.bytecode = TRUE, ignore.srcref = TRUE)
        else identical(readBin(pa, "raw", file.size(pa)), readBin(pb, "raw", file.size(pb)))
    }
    Filter(Negate(same), fa)
}

in_chains <- function(f) grepl("^mc[0-9]+/", f)

# What lifexR.json records of each chain's streams, in order ("new" or "continued"), and why a
# state was not used.
streams_records <- function(dir, key = "streams") {
    txt <- readLines(file.path(dir, "lifexR.json"))
    m <- regmatches(txt, regexpr(sprintf('"%s": "[^"]*"', key), txt))
    sub(sprintf('^"%s": "(.*)"$', key), "\\1", m)
}

copy_folder <- function(from, to) {
    dir.create(to)
    file.copy(list.files(from, full.names = TRUE), to, recursive = TRUE)
    to
}

test_that("with lifex's streams a run continued in steps is one run without a stop", {
    skip_on_cran()
    skip_if_not_installed("callr")
    root <- withr::local_tempdir()
    one <- file.path(root, "one")
    steps <- file.path(root, "steps")
    ids <- file.path(root, "chain-ids")
    callr::r(steps_run, list(one, list(list(step = "run", iter = 30))))
    # 12 iterations and 9 more in one session, then 9 more in another, on 3 threads
    callr::r(steps_run, list(steps, list(list(step = "run", iter = 12),
                                         list(step = "continue", iter = 9, seed = 1))))
    callr::r(steps_run, list(steps, list(list(step = "continue", iter = 9, seed = 2,
                                              threads = 3))))
    # 12 iterations, then chain 2 alone and chain 1 alone, 18 more each, each in its own session
    callr::r(steps_run, list(ids, list(list(step = "run", iter = 12))))
    callr::r(steps_run, list(ids, list(list(step = "continue", iter = 18, chain.ids = 2,
                                            seed = 3))))
    callr::r(steps_run, list(ids, list(list(step = "continue", iter = 18, chain.ids = 1,
                                            seed = 4))))
    # every file of the three folders the same: the trace files, the chains as bayesLife stored
    # them (their last state, iteration and length), the meta and lifexR-streams.json
    files <- list.files(one, recursive = TRUE)
    expect_gt(sum(grepl("^mc[12]/.*[.]txt$", files)), 1000)
    expect_true(all(c("mc1/bayesLife.mcmc.rda", "mc2/bayesLife.mcmc.rda",
                      "lifexR-streams.json") %in% files))
    expect_identical(differing_files(one, steps), character(0))
    expect_identical(differing_files(one, ids), character(0))
    # 11 stored draws per chain, the last at iteration 30
    expect_identical(length(readLines(file.path(steps, "mc2", "omega.txt"))), 11L)
    expect_identical(get.e0.mcmc(steps)$mcmc.list[[2]]$finished.iter, 30)
    # each continued chain went on with its streams
    expect_identical(streams_records(steps), c(rep("new", 2), rep("continued", 4)))
    expect_identical(streams_records(ids), c(rep("new", 2), rep("continued", 2)))
})

test_that("a chain's state is used only for that chain, after its last iteration", {
    dir <- withr::local_tempdir()
    quietly(run.e0.mcmc(nr.chains = 2, iter = 6, thin = 1, annual = TRUE, output.dir = dir,
                        replace.output = TRUE, seed = 2, verbose.iter = 0))
    m <- get.e0.mcmc(dir)
    file <- file.path(dir, "lifexR-streams.json")
    mc <- m$mcmc.list[[2]]
    world <- c(mc$Triangle, mc$k, mc$z, mc$lambda, mc$lambda.k, mc$lambda.z, mc$omega)
    codes <- m$meta$regions$country_code[seq_len(m$meta$nr.countries)]
    find <- function(...) lifexR:::lx_streams_find(...)
    ok <- find(file, 2, 6, codes, world)
    expect_null(ok$why)
    expect_length(ok$seed, 2)
    expect_length(ok$positions, 1 + length(codes))
    expect_true(all(grepl("^[0-9]+$", ok$positions)))
    expect_identical(find(file, 2, 5, codes, world)$why,
                     "the state is after iteration 6, the chain's stored draws end at 5")
    expect_identical(find(file, 3, 6, codes, world)$why, "no state for chain 3")
    expect_identical(find(file, 1, 6, codes, world)$why,
                     "the state's world parameters are not the chain's")
    expect_identical(find(file, 2, 6, rev(codes), world)$why,
                     "the state's countries are not the chain's")
    w <- world
    w[13] <- w[13] * (1 + 4 * .Machine$double.eps)
    expect_false(identical(w, world))
    expect_identical(find(file, 2, 6, codes, w)$why,
                     "the state's world parameters are not the chain's")
    expect_identical(find(file.path(dir, "none.json"), 2, 6, codes, world)$why,
                     "no lifexR-streams.json")
    writeLines("not JSON", bad <- file.path(dir, "bad.json"))
    expect_identical(find(bad, 2, 6, codes, world)$why, "lifexR-streams.json is not lifexR's JSON")
    # with R's generator lifexR keeps no streams
    r <- withr::local_tempdir()
    old <- lifexR.options(rng = "R")
    withr::defer(lifexR.options(old))
    quietly(run.e0.mcmc(nr.chains = 1, iter = 3, thin = 1, annual = TRUE, output.dir = r,
                        replace.output = TRUE, seed = 2, verbose.iter = 0))
    expect_false(file.exists(file.path(r, "lifexR-streams.json")))
})

test_that("without a state that matches the chain, a continuation starts new streams", {
    skip_on_cran()
    skip_if_not_installed("callr")
    root <- withr::local_tempdir()
    first <- file.path(root, "first")
    callr::r(steps_run, list(first, list(list(step = "run", iter = 12))))
    state <- file.path(first, "lifexR-streams.json")
    expect_true(file.exists(state))

    # no state (a run that bayesLife or an older lifexR made): new streams seeded from R's
    # generator, so other draws than the continuation with the state, after iteration 12
    none <- copy_folder(first, file.path(root, "none"))
    unlink(file.path(none, "lifexR-streams.json"))
    with <- copy_folder(first, file.path(root, "with"))
    for (d in c(none, with))
        callr::r(steps_run, list(d, list(list(step = "continue", iter = 18, seed = 5))))
    expect_identical(streams_records(none), rep("new", 4))
    expect_identical(streams_records(with), c(rep("new", 2), rep("continued", 2)))
    expect_gt(length(differing_files(none, with, in_chains)), 1000)
    a <- readLines(file.path(none, "mc1", "omega.txt"))
    b <- readLines(file.path(with, "mc1", "omega.txt"))
    expect_identical(a[1:5], b[1:5])
    expect_false(any(a[6:11] == b[6:11]))
    # the state is then the new streams', and the next continuation goes on with them
    callr::r(steps_run, list(none, list(list(step = "continue", iter = 3))))
    expect_identical(tail(streams_records(none), 2), rep("continued", 2))

    # a state that no longer matches the chain (bayesLife advanced it, with R's generator): the
    # continuation is the one without a state, draw for draw
    adv <- copy_folder(first, file.path(root, "advanced"))
    callr::r(steps_run, list(adv, list(list(step = "bayesLife", iter = 3, seed = 6))))
    adv_none <- copy_folder(adv, file.path(root, "advanced-none"))
    unlink(file.path(adv_none, "lifexR-streams.json"))
    for (d in c(adv, adv_none))
        callr::r(steps_run, list(d, list(list(step = "continue", iter = 15, seed = 5))))
    expect_identical(differing_files(adv, adv_none, in_chains), character(0))
    expect_identical(tail(streams_records(adv), 2), rep("new", 2))
    expect_identical(streams_records(adv, "streams.why"),
                     rep("the state is after iteration 12, the chain's stored draws end at 15", 2))

    # a step with rng = "R" leaves the state as it was; the next step with lifex's streams starts
    # new streams
    r <- copy_folder(first, file.path(root, "rng-R"))
    rstate <- file.path(r, "lifexR-streams.json")
    before <- readBin(rstate, "raw", file.size(rstate))
    callr::r(steps_run, list(r, list(list(step = "continue", iter = 3, rng = "R"))))
    expect_identical(readBin(rstate, "raw", file.size(rstate)), before)
    callr::r(steps_run, list(r, list(list(step = "continue", iter = 3))))
    expect_identical(streams_records(r), rep("new", 4))
})
