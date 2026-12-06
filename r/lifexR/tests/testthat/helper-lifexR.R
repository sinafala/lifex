# Shared by the tests: a short lifexR run of the annual model on bayesLife's bundled wpp2019
# (two chains, the added aggregates 900 and 908, predictions with the male projection), made once
# per test session.

long_tests <- function() identical(Sys.getenv("LIFEXR_LONG_TESTS"), "true")

skip_unless_long <- function() skip_if_not(long_tests(), "set LIFEXR_LONG_TESTS=true for the long tests")

apple_silicon <- function()
    identical(Sys.info()[["sysname"]], "Darwin") && identical(Sys.info()[["machine"]], "arm64")

# Runs `expr` without its printed output (bayesLife prints a great deal).
quietly <- function(expr) {
    res <- NULL
    utils::capture.output(res <- suppressMessages(expr))
    res
}

ex_data <- function() file.path(find.package("bayesLife"), "ex-data", "bayesLife.output")

# A short run of the annual model on wpp2019 by `engine` ("lifex" or "bayesLife"), made once
# per test session: two chains, the aggregates 900 and 908 added, predictions to 2060 with the
# male projection.
test_run <- local({
    cache <- list()
    function(engine = "lifex") {
        r <- cache[[engine]]
        if (is.null(r) || !dir.exists(r$dir)) {
            dir <- file.path(tempdir(), paste0("test-run-", engine))
            unlink(dir, recursive = TRUE)
            old <- lifexR.options(engine = engine)
            on.exit(lifexR.options(old))
            quietly({
                m <- run.e0.mcmc(nr.chains = 2, iter = 40, thin = 2, annual = TRUE,
                                 output.dir = dir, seed = 3, verbose.iter = 0)
                m <- run.e0.mcmc.extra(sim.dir = dir, countries = c(900, 908), burnin = 0)
                p <- suppressWarnings(e0.predict(m, burnin = 10, end.year = 2060, seed = 4,
                                                 verbose = FALSE))
            })
            r <- list(dir = dir, m = get.e0.mcmc(dir), p = p)
            cache[[engine]] <<- r
        }
        r
    }
})

lx_test_run <- function() test_run("lifex")

# A copy of a test run's folder, for functions that write into it.
copy_run <- function(engine) {
    dir <- file.path(tempfile(), "run")
    dir.create(dir, recursive = TRUE)
    file.copy(list.files(test_run(engine)$dir, full.names = TRUE), dir, recursive = TRUE)
    dir
}

# An object as loaded from a run folder, with the folder's path in its strings replaced, as
# given and normalised (bayesLife keeps the path it was given; macOS's temporary folders are
# links, /var to /private/var).
load_rda <- function(file, dir) {
    env <- new.env()
    load(file, envir = env)
    x <- as.list(env)
    full <- normalizePath(dir)
    fix <- function(s) gsub(dir, "<dir>", gsub(full, "<dir>", s, fixed = TRUE), fixed = TRUE)
    rapply(x, fix, classes = "character", how = "replace")
}

# What an expression does: "ok", or its error message with the run's folder taken out.
outcome <- function(expr, dir) {
    res <- tryCatch({ quietly(suppressWarnings(expr)); "ok" },
                    error = function(e) conditionMessage(e))
    gsub(dir, "<dir>", res, fixed = TRUE)
}

# `f(dir)` on a copy of lifexR's run and of bayesLife's: the same outcome.
expect_as_bayesLife <- function(f, label = paste(deparse(body(f)), collapse = " ")) {
    a <- copy_run("lifex")
    b <- copy_run("bayesLife")
    expect_identical(outcome(f(a), a), outcome(f(b), b), label = label)
}
