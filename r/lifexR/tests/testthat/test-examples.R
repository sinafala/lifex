# bayesLife's documented examples (examples-bayesLife/, written by tools/extract_examples.R) run
# through lifexR, each in its own R process in an empty working folder:
#
# * the examples that call one of lifexR's seven functions use bayesLife's default five-year
#   model (all are in \dontrun): as written they must stop with lifexR's annual-only message, and
#   with the one change below they must run;
# * the other examples (readers, plots and tables of bayesLife's bundled five-year run, options,
#   subnational projections) must do with lifexR attached what they do with bayesLife alone.
#
# The change: 'annual = TRUE' added to every run.e0.mcmc() call.  Two examples compute on
# bayesLife's bundled five-year run (convert.trajectories, joint.male.estimate): for them the
# change is the bundled run replaced by a short annual run.

ex_dir <- function() test_path("examples-bayesLife")

lifexR_calls <- c("run.e0.mcmc", "continue.e0.mcmc", "run.e0.mcmc.extra", "e0.predict",
                  "e0.predict.extra", "e0.jmale.estimate", "e0.jmale.predict")

calls_lifexR <- function(code) {
    code <- code[!grepl("^\\s*#", code)]
    any(vapply(lifexR_calls, function(f) any(grepl(paste0("(^|[^.[:alnum:]])", gsub(".", "[.]", f, fixed = TRUE), "\\("), code)), TRUE))
}

ex_data_line <- 'sim.dir <- file.path(find.package("bayesLife"), "ex-data", "bayesLife.output")'

# The one change of an example that calls lifexR's functions.
annual_version <- function(code) {
    if (any(trimws(code) == ex_data_line)) {
        code[trimws(code) == ex_data_line] <- paste0(
            "sim.dir <- tempfile(); invisible(run.e0.mcmc(nr.chains = 1, iter = 60, thin = 1, ",
            "annual = TRUE, output.dir = sim.dir, seed = 1, verbose.iter = 0))")
        return(code)
    }
    gsub("run.e0.mcmc(", "run.e0.mcmc(annual = TRUE, ", code, fixed = TRUE)
}

# Runs `code` in a new R session with `pkg` attached, in an empty folder; "ok" or the error.
run_example <- function(code, pkg) {
    callr::r(function(code, pkg) {
        suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        grDevices::pdf(NULL)
        f <- tempfile(fileext = ".R")
        writeLines(code, f)
        tryCatch({
            utils::capture.output(suppressWarnings(suppressMessages(source(f, echo = FALSE))))
            "ok"
        }, error = function(e) conditionMessage(e))
    }, list(code = code, pkg = pkg), libpath = .libPaths(),
    wd = { d <- tempfile(pattern = "ex"); dir.create(d); d })
}

test_that("bayesLife's examples run through lifexR", {
    skip_on_cran()
    skip_if_not_installed("callr")
    files <- list.files(ex_dir(), pattern = "[.]R$", full.names = TRUE)
    expect_gte(length(files), 29)
    n_compute <- 0
    for (f in files) {
        code <- readLines(f)
        name <- basename(f)
        if (calls_lifexR(code)) {
            n_compute <- n_compute + 1
            expect_match(run_example(code, "lifexR"),
                         "annual model only", label = paste(name, "as written"))
            expect_identical(run_example(annual_version(code), "lifexR"), "ok",
                             label = paste(name, "with annual = TRUE"))
        } else {
            expect_identical(run_example(code, "lifexR"), run_example(code, "bayesLife"),
                             label = paste(name, "with lifexR attached"))
        }
    }
    expect_identical(n_compute, 8)
})
