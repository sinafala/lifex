# run.e0.mcmc and continue.e0.mcmc: bayesLife's own, with lifex as the sampler.
#
# bayesLife calls the sampler named in mcmc.options$estimation.function for each chain (its
# e0.mcmc.sampling by default).  lifexR passes its own, lifexR.e0.mcmc.sampling, for the length
# of the call, and puts bayesLife's default back into the run's saved meta when the call ends
# (also after an error or an interrupt), so that the run folder is a plain bayesLife run that
# bayesLife alone can read and continue.

.lx_default_sampler <- "e0.mcmc.sampling"

.lx_meta_file <- function(dir) file.path(dir, "bayesLife.mcmc.meta.rda")

.lx_is_ours <- function(f) is.function(f) && identical(f, lifexR.e0.mcmc.sampling)

# Puts lifexR's sampler into the saved meta (`ours = TRUE`) or bayesLife's default back
# (`ours = FALSE`), saving as bayesLife's store.bayesLife.meta.object does.
.lx_set_meta_sampler <- function(dir, ours) {
    file <- .lx_meta_file(dir)
    if (!file.exists(file)) return(invisible(FALSE))
    env <- new.env()
    load(file, envir = env)
    bayesLife.mcmc.meta <- env$bayesLife.mcmc.meta
    f <- bayesLife.mcmc.meta$mcmc.options$estimation.function
    if (ours) {
        if (!identical(f, .lx_default_sampler) && !.lx_is_ours(f))
            stop("lifexR: this run uses its own estimation.function; call bayesLife's own ",
                 "functions for it.", call. = FALSE)
        bayesLife.mcmc.meta$mcmc.options$estimation.function <- lifexR.e0.mcmc.sampling
    } else {
        if (!.lx_is_ours(f)) return(invisible(FALSE))
        bayesLife.mcmc.meta$mcmc.options$estimation.function <- .lx_default_sampler
    }
    save(bayesLife.mcmc.meta, file = file)
    invisible(TRUE)
}

# bayesLife's default sampler in the returned object, as bayesLife's own run would hold it.
.lx_unhook <- function(mcmc.set) {
    fix <- function(meta) {
        if (!is.null(meta$mcmc.options) && .lx_is_ours(meta$mcmc.options$estimation.function))
            meta$mcmc.options$estimation.function <- .lx_default_sampler
        meta
    }
    if (is.null(mcmc.set)) return(mcmc.set)
    mcmc.set$meta <- fix(mcmc.set$meta)
    for (i in seq_along(mcmc.set$mcmc.list))
        mcmc.set$mcmc.list[[i]]$meta <- fix(mcmc.set$mcmc.list[[i]]$meta)
    mcmc.set
}

# After run.e0.mcmc: bayesLife puts its options back only when the run succeeds, so lifexR takes
# its sampler out of them in every case (the rest of the user's mcmc.options stay as bayesLife
# leaves them).
.lx_unhook_options <- function() {
    o <- bayesLife::e0mcmc.options(annual = TRUE)
    if (.lx_is_ours(o$estimation.function))
        bayesLife::e0mcmc.options(estimation.function = .lx_default_sampler, annual = TRUE)
    invisible()
}

run.e0.mcmc <- function(sex=c("Female", "Male"), nr.chains = 3, iter = 160000,
                        output.dir = file.path(getwd(), 'bayesLife.output'),
                        thin = 10, replace.output = FALSE, annual = FALSE,
                        start.year = 1873, present.year = 2020, wpp.year = 2019,
                        my.e0.file = NULL, my.locations.file = NULL, use.wpp.data = TRUE,
                        constant.variance = FALSE, seed = NULL, parallel = FALSE,
                        nr.nodes = nr.chains, compression.type = 'None',
                        verbose = FALSE, verbose.iter = 100, mcmc.options = NULL, ...) {
    if (.lx_use_bayesLife()) return(.lx_bayesLife("run.e0.mcmc", match.call(), parent.frame()))
    .lx_check_version("run.e0.mcmc")
    if (!isTRUE(annual)) .lx_annual_stop("run.e0.mcmc", argument = TRUE)
    ef <- mcmc.options$estimation.function
    if (!is.null(ef) && !identical(ef, .lx_default_sampler))
        stop("lifexR replaces bayesLife's sampler; with your own mcmc.options$estimation.function ",
             "call bayesLife::run.e0.mcmc().", call. = FALSE)
    cfg <- .lx_enter("run.e0.mcmc", parallel, nr.nodes, list(...))
    on.exit({
        .lx_set_meta_sampler(output.dir, ours = FALSE)
        .lx_unhook_options()
        .lx_leave(cfg)
    }, add = TRUE)
    mcmc.options <- as.list(mcmc.options)
    mcmc.options$estimation.function <- lifexR.e0.mcmc.sampling
    res <- bayesLife::run.e0.mcmc(sex = sex, nr.chains = nr.chains, iter = iter,
                                  output.dir = output.dir, thin = thin,
                                  replace.output = replace.output, annual = annual,
                                  start.year = start.year, present.year = present.year,
                                  wpp.year = wpp.year, my.e0.file = my.e0.file,
                                  my.locations.file = my.locations.file,
                                  use.wpp.data = use.wpp.data,
                                  constant.variance = constant.variance, seed = seed,
                                  parallel = FALSE, nr.nodes = nr.nodes,
                                  compression.type = compression.type, verbose = verbose,
                                  verbose.iter = verbose.iter, mcmc.options = mcmc.options, ...)
    res <- .lx_unhook(res)
    .lx_set_meta_sampler(output.dir, ours = FALSE)
    .lx_record(cfg, output.dir, list(nr.chains = length(res$mcmc.list), iter = iter, thin = thin,
                                     seed = seed))
    invisible(res)
}

continue.e0.mcmc <- function(iter, chain.ids = NULL,
                             output.dir = file.path(getwd(), 'bayesLife.output'),
                             parallel = FALSE, nr.nodes = NULL, auto.conf = NULL,
                             verbose = FALSE, verbose.iter=10, ...) {
    if (.lx_use_bayesLife())
        return(.lx_bayesLife("continue.e0.mcmc", match.call(), parent.frame()))
    .lx_check_version("continue.e0.mcmc")
    file <- .lx_meta_file(output.dir)
    if (file.exists(file)) {
        env <- new.env()
        load(file, envir = env)
        meta <- env$bayesLife.mcmc.meta
        if (is.null(meta$annual.simulation)) meta$annual.simulation <- FALSE
        .lx_check_annual(meta, "continue.e0.mcmc")
        if (is.null(nr.nodes)) nr.nodes <- if (is.null(chain.ids)) meta$nr.chains else length(chain.ids)
    }
    cfg <- .lx_enter("continue.e0.mcmc", parallel, nr.nodes, list(...))
    on.exit({
        .lx_set_meta_sampler(output.dir, ours = FALSE)
        .lx_leave(cfg)
    }, add = TRUE)
    .lx_set_meta_sampler(output.dir, ours = TRUE)
    res <- bayesLife::continue.e0.mcmc(iter = iter, chain.ids = chain.ids, output.dir = output.dir,
                                       parallel = FALSE, nr.nodes = nr.nodes,
                                       auto.conf = auto.conf, verbose = verbose,
                                       verbose.iter = verbose.iter, ...)
    res <- .lx_unhook(res)
    .lx_set_meta_sampler(output.dir, ours = FALSE)
    .lx_record(cfg, output.dir, list(iter = iter, chain.ids = chain.ids))
    invisible(res)
}

# The sampler lifexR gives bayesLife: bayesLife's e0.mcmc.sampling with its loop run by lifex.
# lifex runs a chunk of iterations (buffer.size stored draws); bayesLife's own store.e0.mcmc
# stores each draw where bayesLife's store.sample.to.disk stores one, so the trace files and the
# saved chain are written by bayesLife's code.  lifexR's run.e0.mcmc and continue.e0.mcmc pass it
# to bayesLife as mcmc.options$estimation.function (a function, so lifexR need not be attached).
lifexR.e0.mcmc.sampling <- function(mcmc, thin = 1, start.iter = 2, verbose = FALSE,
                                    verbose.iter = 10) {
    niter <- mcmc$iter
    if (start.iter > niter) return(mcmc)
    mcmc$thin <- thin
    meta <- mcmc$meta
    .lx_check_annual(meta, "run.e0.mcmc")
    cfg <- .lx_cfg()
    t0 <- proc.time()[["elapsed"]]
    C <- meta$nr.countries
    inp <- .lx_model_inputs(meta, seq_len(C))
    world <- c(mcmc$Triangle, mcmc$k, mcmc$z, mcmc$lambda, mcmc$lambda.k, mcmc$lambda.z, mcmc$omega)
    countries <- rbind(matrix(mcmc$Triangle.c, nrow = 4), mcmc$k.c, mcmc$z.c)
    codes <- meta$regions$country_code[seq_len(C)]
    streams <- .lx_chain_rng(cfg, meta, mcmc, start.iter, world, codes)
    rng <- streams$rng
    # R's generator as each draw stores it: lifex's streams do not use it, so a chain that goes on
    # with its streams keeps the one stored with them (where R's generator stood when they were
    # seeded), as one run without a stop does
    kept.rng.state <- if (streams$continued) mcmc$rng.state
    chain <- lx_chain_new(inp$e0, inp$dct, inp$loess, inp$n, inp$low, inp$up, inp$opt.names,
                          inp$opt.values, world, countries, start.iter - 1, thin, niter,
                          rng$mode, rng$seed, .lx_rng_in(rng), cfg$threads, cfg$kernel,
                          as.numeric(mcmc$id), streams$positions)
    # as bayesLife: the chain in an environment, so that storing a draw does not copy it
    mcenv <- as.environment(mcmc)
    chunk <- .lx_buffer_size(meta)
    events <- list(rnorm_trunc_maxit = 0, rgamma_ltrunc_maxit = 0)
    lifex.seconds <- 0
    iter <- start.iter - 1
    while (iter < niter) {
        end <- min(niter, (iter %/% thin + chunk) * thin)
        res <- lx_chain_advance(chain, end)
        lifex.seconds <- lifex.seconds + res$seconds
        nd <- length(res$iter)
        w <- matrix(res$world, nrow = 13)
        cs <- array(res$countries, c(6, C, max(nd, 1)))
        seeds <- if (rng$mode == "R") matrix(res$rseed, nrow = 626) else NULL
        for (d in seq_len(nd)) {
            it <- res$iter[d]
            mcenv$Triangle <- w[1:4, d]
            mcenv$k <- w[5, d]
            mcenv$z <- w[6, d]
            # bayesLife updates lambda element by element, so its names (T1..T4) stay
            mcenv$lambda[] <- w[7:10, d]
            mcenv$lambda.k <- w[11, d]
            mcenv$lambda.z <- w[12, d]
            mcenv$omega <- w[13, d]
            mcenv$Triangle.c <- matrix(cs[1:4, , d], nrow = 4)
            mcenv$k.c <- cs[5, , d]
            mcenv$z.c <- cs[6, , d]
            # bayesLife's store.sample.to.disk: the iteration, R's generator, one more draw
            mcenv$finished.iter <- it
            mcenv$rng.state <- if (!is.null(seeds)) seeds[, d]
                               else if (!is.null(kept.rng.state)) kept.rng.state
                               else .Random.seed
            mcenv$length <- mcenv$length + 1
            bayesLife:::store.e0.mcmc(mcenv, append = TRUE, flush.buffer = (it + 1 > niter),
                                      verbose = verbose)
        }
        .lx_rng_out(rng, res$rseed_end)
        if (verbose.iter > 0)
            for (i in seq(iter + 1, end)[seq(iter + 1, end) %% verbose.iter == 0])
                cat('\nIteration:', i, '--', date())
        .lx_warn_events(res$events, events)
        events <- res$events
        iter <- end
    }
    # after bayesLife has stored the last draw (and the chain): a call stopped before this leaves
    # the state of an earlier iteration, which no longer matches the chain and is not used
    if (rng$mode == "lifex") .lx_streams_save(chain, meta, mcmc$id, codes)
    cfg$stats$chains <- c(cfg$stats$chains, list(c(list(
        chain = mcmc$id, from = start.iter, to = niter, lifex.seconds = lifex.seconds,
        seconds = proc.time()[["elapsed"]] - t0), streams$record)))
    resmc <- as.list(mcenv)
    class(resmc) <- class(mcmc)
    resmc
}
