# lifexR's own machinery: its options, the checks every compute function makes, the bridge
# between bayesLife's objects and lifex's entry points (src/rust/src/lib.rs), and lifexR.json.

# The state of the lifexR call in progress (its configuration and timings), so that bayesLife's
# code, which lifexR calls, reaches lifex with the same settings.
.lx_state <- new.env(parent = emptyenv())
.lx_state$options <- list(engine = "lifex", rng = "lifex", threads = NULL, kernel = "fast",
                          fixes = list(), allow.untested = FALSE)

.lx_fix_names <- c("lower_bound", "stop_negative_e0", "gap_ref_year", "gap_min_e0d75",
                   "gap_eq2_sigma_fallback", "impute_male_beyond_projection")
.lx_fixes_elsewhere <- c("extra_from_all_chains", "raftery_skip_constant", "mortcast_ax",
                         "mortcast_unreachable")

# lifexR.options (documented in man/lifexR.options.Rd).
lifexR.options <- function(...) {
    args <- list(...)
    if (length(args) == 0) return(.lx_state$options)
    if (length(args) == 1 && is.null(names(args)) && is.list(args[[1]])) args <- args[[1]]
    old <- .lx_state$options
    new <- old
    for (name in names(args)) {
        v <- args[[name]]
        switch(name,
            engine = stopifnot(is.character(v), length(v) == 1, v %in% c("lifex", "bayesLife")),
            rng = stopifnot(is.character(v), length(v) == 1, v %in% c("lifex", "R")),
            threads = if (!is.null(v)) stopifnot(is.numeric(v), length(v) == 1, v >= 1, v == round(v)),
            kernel = stopifnot(is.character(v), length(v) == 1, v %in% c("fast", "exact")),
            fixes = .lx_check_fixes(v),
            allow.untested = stopifnot(is.logical(v), length(v) == 1, !is.na(v)),
            stop("lifexR.options: unknown option '", name, "'", call. = FALSE))
        if (is.null(v)) new[name] <- list(NULL) else new[[name]] <- v
    }
    .lx_state$options <- new
    invisible(old)
}

.lx_check_fixes <- function(fixes) {
    if (!is.list(fixes) || (length(fixes) > 0 && is.null(names(fixes))))
        stop("lifexR.options: fixes must be a named list", call. = FALSE)
    for (name in names(fixes)) {
        v <- fixes[[name]]
        if (name %in% .lx_fixes_elsewhere)
            stop("lifexR.options: the fix '", name, "' is lifex's, not lifexR's (lifexR leaves ",
                 "that step to bayesLife's own code)", call. = FALSE)
        ok <- switch(name,
            lower_bound = is.numeric(v) && length(v) == 2 && !anyNA(v) && v[2] >= 1,
            stop_negative_e0 = is.logical(v) && length(v) == 1 && !is.na(v),
            gap_ref_year = is.numeric(v) && length(v) == 1 && !is.na(v),
            gap_min_e0d75 = is.numeric(v) && length(v) == 1 && !is.na(v) && v >= 0,
            gap_eq2_sigma_fallback = is.numeric(v) && length(v) == 1 && !is.na(v) && v > 0,
            impute_male_beyond_projection = is.logical(v) && length(v) == 1 && !is.na(v),
            stop("lifexR.options: unknown fix '", name, "' (lifexR's fixes are ",
                 paste(.lx_fix_names, collapse = ", "), ")", call. = FALSE))
        if (!ok) stop("lifexR.options: the value of the fix '", name, "' is not valid (see ",
                      "?lifexR.options)", call. = FALSE)
    }
    invisible(TRUE)
}

.lx_opt <- function(name) .lx_state$options[[name]]

.lx_use_bayesLife <- function() identical(.lx_opt("engine"), "bayesLife")

# bayesLife's own function `fun`, called with the arguments of the call to lifexR's (the
# expressions are evaluated in the caller's frame, as if bayesLife's had been called).
.lx_bayesLife <- function(fun, call, env, why = NULL) {
    if (!is.null(why)) message("lifexR: ", why)
    call[[1]] <- getExportedValue("bayesLife", fun)
    eval(call, env)
}

.lx_tested <- c(bayesLife = "5.3.1", bayesTFR = "7.4.5")

.lx_installed_versions <- function()
    vapply(names(.lx_tested), function(p) as.character(utils::packageVersion(p)), "")

.lx_check_version <- function(fun) {
    if (isTRUE(.lx_opt("allow.untested"))) return(invisible())
    have <- .lx_installed_versions()
    if (any(have != .lx_tested))
        stop(sprintf(paste0(
            "lifexR %s was tested with bayesLife 5.3-1 and bayesTFR 7.4-5; bayesLife %s and ",
            "bayesTFR %s are installed. lifexR copies some of bayesLife's code and calls its ",
            "internal functions, so it may not work with them. Call bayesLife::%s() instead, ",
            "or set lifexR.options(allow.untested = TRUE) to try lifexR anyway."),
            utils::packageVersion("lifexR"), have[1], have[2], fun), call. = FALSE)
    invisible()
}

.lx_annual_stop <- function(fun, argument = FALSE) {
    msg <- if (argument)
        sprintf(paste0("lifexR implements bayesLife's annual model only. annual = FALSE ",
                       "(bayesLife's default, the five-year model) is not supported. Add ",
                       "annual = TRUE, or call bayesLife::%s() for the five-year model."), fun)
    else sprintf(paste0("lifexR implements bayesLife's annual model only, and this is a ",
                        "five-year simulation (meta$annual.simulation is not TRUE). Call ",
                        "bayesLife::%s() for it."), fun)
    stop(msg, call. = FALSE)
}

# A NULL meta is left to bayesLife's code, which fails on it as bayesLife does.
.lx_check_annual <- function(meta, fun) {
    if (!is.null(meta) && !isTRUE(meta$annual.simulation)) .lx_annual_stop(fun)
    invisible()
}

# ------------------------------------------------------------------------------------------
# The configuration of a call

.lx_default_kinds <- c("Mersenne-Twister", "Inversion", "Rejection")

# Starts a lifexR call: the options it runs with, kept until .lx_leave(), so that bayesLife's
# code (the sampler hook, the copies) reaches lifex with them.
.lx_enter <- function(step, parallel = FALSE, nr.nodes = NULL, dots = list()) {
    o <- .lx_state$options
    if (o$rng == "R") {
        if (isTRUE(parallel))
            stop("lifexR.options(rng = \"R\") reproduces bayesLife's sequential runs only: set ",
                 "parallel = FALSE, or use lifexR.options(rng = \"lifex\").", call. = FALSE)
        if (!identical(RNGkind(), .lx_default_kinds))
            stop("lifexR.options(rng = \"R\") needs R's default random-number kinds (",
                 paste(.lx_default_kinds, collapse = ", "), "); RNGkind() is ",
                 paste(RNGkind(), collapse = ", "), ".", call. = FALSE)
    }
    threads <- o$threads
    if (is.null(threads))
        threads <- if (isTRUE(parallel) && !is.null(nr.nodes)) nr.nodes else 1
    if (o$rng == "R") threads <- 1
    if (isTRUE(parallel) && length(dots) > 0 && !is.null(names(dots)))
        message("lifexR runs the chains in one process (", threads, " thread",
                if (threads > 1) "s", "); argument(s) for snowFT ignored: ",
                paste(names(dots), collapse = ", "))
    cfg <- list(step = step, rng = o$rng, threads = as.integer(threads),
                kernel = if (o$rng == "R") "exact" else o$kernel, fixes = o$fixes,
                started = Sys.time(), stats = new.env(parent = emptyenv()),
                prev = .lx_state$cfg)
    cfg$stats$chains <- list()
    .lx_state$cfg <- cfg
    cfg
}

.lx_leave <- function(cfg) {
    .lx_state$cfg <- cfg$prev
    invisible()
}

# The configuration of the call in progress; outside a lifexR call (bayesLife's own functions
# reaching lifexR's sampler through a saved meta), lifexR's options with one thread.
.lx_cfg <- function() {
    cfg <- .lx_state$cfg
    if (!is.null(cfg)) return(cfg)
    o <- .lx_state$options
    list(step = "(outside a lifexR call)", rng = o$rng, threads = 1L,
         kernel = if (o$rng == "R") "exact" else o$kernel, fixes = o$fixes,
         started = Sys.time(), stats = new.env(parent = emptyenv()))
}

.lx_fix <- function(name, default = NULL) {
    v <- .lx_cfg()$fixes[[name]]
    if (is.null(v)) default else v
}

# ------------------------------------------------------------------------------------------
# Random numbers

.lx_random_seed <- function() {
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
}

# The random source of a session of calls to lifex (a chain, a prediction): with rng = "lifex",
# a seed drawn from R's generator (so set.seed() makes it repeatable); with rng = "R", R's own
# generator, passed in and out at every call.
.lx_rng_session <- function(cfg = .lx_cfg()) {
    if (cfg$rng == "R") return(list(mode = "R", seed = c(0, 0)))
    list(mode = "lifex", seed = floor(stats::runif(2) * 4294967296))
}

.lx_rng_in <- function(rng) if (rng$mode == "R") .lx_random_seed() else integer(0)

.lx_rng_out <- function(rng, rseed_end) {
    if (rng$mode == "R") assign(".Random.seed", rseed_end, envir = globalenv())
    invisible()
}

# Where each chain's lifex streams stand (rng = "lifex"): lifexR's file beside bayesLife's, which
# bayesLife does not read.  A chain that lifexR stops keeps there its streams' positions after its
# last stored iteration, with its seed, iteration, world parameters and country codes.
.lx_streams_file <- function(meta) file.path(meta$output.dir, "lifexR-streams.json")

# The random source of a chain that starts at `start.iter`: with rng = "lifex", a chain that
# lifexR stopped goes on with its streams where they stood, so that a run continued in steps
# makes the draws of one run without a stop.  Without a state that matches the chain (a run that
# bayesLife made or advanced, an older lifexR, a step with rng = "R", an interrupted call), new
# streams seeded from R's generator, as for a new chain, without a message (bayesLife prints none
# there); lifexR.json records which (`streams`, and `streams.why` when a state did not match).
.lx_chain_rng <- function(cfg, meta, mcmc, start.iter, world, codes) {
    why <- NULL
    if (cfg$rng == "lifex" && start.iter > 2) {
        found <- tryCatch(lx_streams_find(.lx_streams_file(meta), as.numeric(mcmc$id),
                                          start.iter - 1, codes, world),
                          error = function(e) list(why = conditionMessage(e)))
        if (is.null(found$why))
            return(list(rng = list(mode = "lifex", seed = found$seed),
                        positions = found$positions, continued = TRUE,
                        record = list(streams = "continued")))
        why <- found$why
    }
    rng <- .lx_rng_session(cfg)
    list(rng = rng, positions = NULL, continued = FALSE,
         record = if (rng$mode == "lifex") c(list(streams = "new"),
                                             if (!is.null(why)) list(streams.why = why)))
}

# Keeps where a chain's lifex streams stand after its last iteration (rng = "lifex"), once
# bayesLife has stored that iteration's draw.  If the file cannot be written, the chain's next
# continuation starts new streams.
.lx_streams_save <- function(chain, meta, id, codes) {
    tryCatch(lx_streams_save(chain, .lx_streams_file(meta), as.numeric(id), codes),
             error = function(e) warning("lifexR: lifexR-streams.json not written (a ",
                                         "continuation will start new streams): ",
                                         conditionMessage(e), call. = FALSE))
    invisible()
}

# ------------------------------------------------------------------------------------------
# bayesLife's objects to lifex's inputs

# bayesLife's options flattened to lifex's names: nested names joined by '.', numeric and
# logical values only (functions and strings are not settings lifex reads); country.overwrites
# is in meta$country.bounds already.
.lx_flatten <- function(x, prefix = NULL) {
    res <- list()
    for (nm in names(x)) {
        v <- x[[nm]]
        key <- if (is.null(prefix)) nm else paste(prefix, nm, sep = ".")
        if (key == "country.overwrites") next
        if (is.list(v)) res <- c(res, .lx_flatten(v, key))
        else if (is.numeric(v) || is.logical(v)) res[[key]] <- as.numeric(v)
    }
    res
}

.lx_bound_names <- function(side)
    c(paste0("Triangle_", 1:4, ".c.prior.", side), paste0(c("k", "z"), ".c.prior.", side))

# The model of the countries `countries` (indices) of a run, as bayesLife's sampler sees it:
# get.DLdata.for.estimation's data, meta$country.bounds and meta$mcmc.options.
.lx_model_inputs <- function(meta, countries) {
    DLdata <- bayesLife:::get.DLdata.for.estimation(meta, countries)[countries]
    b <- meta$country.bounds
    bounds <- function(side)
        do.call(cbind, lapply(.lx_bound_names(side), function(nm) as.numeric(b[[nm]][countries])))
    opts <- .lx_flatten(meta$mcmc.options)
    list(e0 = unlist(lapply(DLdata, function(m) m["e0", ]), use.names = FALSE),
         dct = unlist(lapply(DLdata, function(m) m["dct", ]), use.names = FALSE),
         loess = unlist(lapply(DLdata, function(m) m["loess", ]), use.names = FALSE),
         n = vapply(DLdata, ncol, 1L),
         low = bounds("low"), up = bounds("up"),
         opt.names = names(opts), opt.values = unname(opts))
}

.lx_buffer_size <- function(meta) {
    b <- meta$mcmc.options$buffer.size
    if (is.null(b)) 10 else b
}

# R's warnings for the events lifex counted (bayesLife warns at each, with the values).
.lx_warn_events <- function(now, before) {
    n <- now$rnorm_trunc_maxit - before$rnorm_trunc_maxit
    if (n > 0) warning("Maximum iterations reached in rnorm.trunc: ", n, " time(s) (lifexR ",
                       "counts them; bayesLife warns at each, with the mean and sd)",
                       call. = FALSE, immediate. = TRUE)
    n <- now$rgamma_ltrunc_maxit - before$rgamma_ltrunc_maxit
    if (n > 0) warning("Maximum iterations reached in rgamma.ltrunc: ", n, " time(s) (lifexR ",
                       "counts them; bayesLife warns at each, with the shape and rate)",
                       call. = FALSE, immediate. = TRUE)
    invisible()
}

# ------------------------------------------------------------------------------------------
# The added countries (the copy of e0.mcmc.sampling.extra)

.lx_extra_start <- function(mcenv, countries) {
    cfg <- .lx_cfg()
    inp <- .lx_model_inputs(mcenv$meta, countries)
    init <- rbind(matrix(mcenv$Triangle.c[, countries], nrow = 4),
                  mcenv$k.c[countries], mcenv$z.c[countries])
    lx <- new.env(parent = emptyenv())
    lx$rng <- .lx_rng_session(cfg)
    lx$ptr <- lx_extra_new(inp$e0, inp$dct, inp$loess, inp$n, inp$low, inp$up, inp$opt.names,
                           inp$opt.values, init, lx$rng$mode, lx$rng$seed, .lx_rng_in(lx$rng),
                           cfg$kernel, as.numeric(mcenv$id))
    lx$n <- length(countries)
    lx$events <- list(rnorm_trunc_maxit = 0, rgamma_ltrunc_maxit = 0)
    lx
}

# The hyperparameters e0.mcmc.sampling.extra picked, one row per iteration, in lifex's order of
# the world parameters (Triangle_1..4, k, z, lambda_1..4, lambda.k, lambda.z, omega).
.lx_extra_worlds <- function(hp, niter) {
    col <- function(par, k) matrix(hp[[par]], nrow = niter, ncol = k)
    cbind(col("Triangle", 4), col("k", 1), col("z", 1), col("lambda", 4), col("lambda.k", 1),
          col("lambda.z", 1), col("omega", 1))
}

.lx_extra_advance <- function(lx, worlds) {
    res <- lx_extra_advance(lx$ptr, worlds)
    .lx_rng_out(lx$rng, res$rseed_end)
    .lx_warn_events(res$events, lx$events)
    lx$events <- res$events
    array(res$pars, c(6, lx$n, nrow(worlds)))
}

# ------------------------------------------------------------------------------------------
# The female trajectories (the copy of run.e0.projection.for.all.countries)

.lx_trajectories <- function(rng, index, country.obj, pars, omega, nr_simu, l.start, n.proj,
                             meta) {
    lb <- .lx_fix("lower_bound", c(NA_real_, 1))
    res <- lx_trajectories(country.obj$code, pars[seq_len(nr_simu), , drop = FALSE],
                           as.numeric(omega[seq_len(nr_simu)]), l.start, n.proj,
                           meta$mcmc.options$dl.p1, meta$mcmc.options$dl.p2,
                           isTRUE(meta$constant.variance), lb[1], lb[2],
                           isTRUE(.lx_fix("stop_negative_e0")), rng$mode, rng$seed,
                           .lx_rng_in(rng), index)
    .lx_rng_out(rng, res$rseed_end)
    # A trajectory below e0 0 in the year before its last is NaN in its last year, where
    # bayesLife's rnorm() warns once for each such year; the same warning, from the same call.
    for (i in seq_len(res$nan)) warning(.lx_nan_warning)
    matrix(res$traj, nrow = n.proj)
}

.lx_nan_warning <- simpleWarning(
    "NAs produced",
    quote(rnorm(1, mean = 0, sd = (kap * if (const.var) 1 else loess.lookup(proj[a - 1])))))

# ------------------------------------------------------------------------------------------
# The gap model (the copies of e0.jmale.estimate and .do.jmale.predict)

.lx_jmale_estimate_unported <- function(estDof.eq1, start.eq1, constant.gap.eq2) {
    if (!isTRUE(estDof.eq1))
        return("e0.jmale.estimate(estDof.eq1 = FALSE) is not ported to lifex; this step runs bayesLife's own code.")
    if (!(is.list(start.eq1) && identical(names(start.eq1), "dof") && is.numeric(start.eq1$dof)
          && length(start.eq1$dof) == 1))
        return("e0.jmale.estimate with start.eq1 other than list(dof = <number>) is not ported to lifex; this step runs bayesLife's own code.")
    if (!isTRUE(constant.gap.eq2))
        return("e0.jmale.estimate(constant.gap.eq2 = FALSE) is not ported to lifex; this step runs bayesLife's own code.")
    NULL
}

.lx_eq1_names <- c("(Intercept)", "e0.1953", "Gprev", "e0", "e0d75")

.lx_jmale_predict_unported <- function(adj.factors, resample.outrange, estimates) {
    if (!is.null(adj.factors))
        return("the male projection with adjustment factors is not ported to lifex; this step runs bayesLife's own code.")
    if (!isTRUE(resample.outrange))
        return("e0.jmale.predict(resample.outrange = FALSE) is not ported to lifex; this step runs bayesLife's own code.")
    c1 <- estimates$eq1$coefficients
    if (is.null(names(c1)) || anyNA(c1[.lx_eq1_names]) || is.na(estimates$eq2$coefficients["Gprev"]))
        return("the gap model's estimates are not in the form lifex reads; the male projection runs bayesLife's own code.")
    NULL
}

.lx_gap_ref_year <- function() .lx_fix("gap_ref_year", 1953)

.lx_gap_drop_e0d75 <- function(data.eq1) {
    k <- .lx_fix("gap_min_e0d75")
    if (is.null(k) || sum(data.eq1$e0d75 > 0) >= k) return(data.eq1)
    warning("Fewer than ", k, " data points with female e0 in (75, 83]: equation 1 is fitted ",
            "without its (e0 - 75)+ term (lifexR fix gap_min_e0d75).", call. = FALSE)
    data.eq1$e0d75 <- NULL
    data.eq1
}

.lx_gap_coef <- function(coef) {
    if (!is.null(.lx_fix("gap_min_e0d75")) && !"e0d75" %in% names(coef)) coef <- c(coef, e0d75 = 0)
    coef
}

.lx_gap_eq2_sigma <- function(sigma) {
    v <- .lx_fix("gap_eq2_sigma_fallback")
    if (!is.null(v) && !is.finite(sigma)) v else sigma
}

# The weights of the male years .do.jmale.predict fills before the present year: bayesLife's W,
# one per projected year (NA beyond them, which stops the male projection where a country has
# more years to fill); with the fix impute_male_beyond_projection, one for each of the n years.
.lx_male_weights <- function(W, n) {
    if (isTRUE(.lx_fix("impute_male_beyond_projection")) && length(W) < n)
        W <- c(W, rep(1, n - length(W)))
    W
}

# hett's tlm(G ~ ., estDof = TRUE, start = list(dof = ...)) as e0.jmale.estimate uses it: the
# design matrix by R's model.matrix, the fit by lifex; returns the parts of tlm's object that
# bayesLife reads.
.lx_tlm <- function(formula, data, start) {
    X <- stats::model.matrix(formula, data)
    y <- stats::model.response(stats::model.frame(formula, data))
    fit <- lx_tlm(X, as.numeric(y), start$dof)
    names(fit$coefficients) <- colnames(X)
    list(loc.fit = list(coefficients = fit$coefficients),
         scale.fit = list(coefficients = c("(Intercept)" = fit$lambda)),
         dof = fit$dof, iter = fit$iter, loglik = fit$loglik, n = nrow(X))
}

.lx_print_tlm <- function(fit) {
    cat("Equation 1 (hett's tlm, computed by lifex):\n")
    print(fit$loc.fit$coefficients)
    cat("scale (log):", fit$scale.fit$coefficients, " degrees of freedom:", fit$dof,
        " iterations:", fit$iter, "\n")
}

# One country's male trajectories, `.do.jmale.predict`'s loop over them.  At a NaN female year
# (a female trajectory below e0 0 the year before its last), lifex stops where bayesLife stops,
# with R's generator where bayesLife leaves it, and bayesLife's own step (`one.trajectory`, its
# predict.one.trajectory) raises R's error there, message and call.
.lx_male_trajectories <- function(rng, index, G1, ftraj, e53, estimates, gap.lim, maxe0,
                                  one.trajectory) {
    c1 <- estimates$eq1$coefficients
    dof2 <- estimates$eq2$dof
    res <- lx_male_trajectories(G1, e53, ftraj, nrow(ftraj),
                                as.numeric(c1[.lx_eq1_names]), estimates$eq1$sigma,
                                estimates$eq1$dof, as.numeric(estimates$eq2$coefficients["Gprev"]),
                                estimates$eq2$sigma, if (is.null(dof2)) NA_real_ else dof2,
                                gap.lim, maxe0, rng$mode, rng$seed, .lx_rng_in(rng), index)
    .lx_rng_out(rng, res$rseed_end)
    if (!is.null(res$nan_at)) {
        one.trajectory(G1, ftraj[res$nan_at[1], res$nan_at[2]])
        stop("lifexR: bayesLife's step did not stop at the NaN female year")
    }
    matrix(res$traj, nrow = nrow(ftraj))
}

# ------------------------------------------------------------------------------------------
# lifexR.json

.lx_versions <- function() {
    v <- lx_versions()
    list(lifexR = as.character(utils::packageVersion("lifexR")),
         lifex_core = v$lifex_core, lifex_commit = v$lifex_commit,
         bayesLife = as.character(utils::packageVersion("bayesLife")),
         bayesTFR = as.character(utils::packageVersion("bayesTFR")),
         R = R.version.string, platform = R.version$platform)
}

# Adds this call's record to lifexR.json in `dir` (bayesLife's own files are not touched).
.lx_record <- function(cfg, dir, extra = list()) {
    if (is.null(dir) || !dir.exists(dir)) return(invisible())
    step <- c(list(step = cfg$step,
                   started = format(cfg$started, "%Y-%m-%dT%H:%M:%S%z"),
                   seconds = as.numeric(difftime(Sys.time(), cfg$started, units = "secs")),
                   engine = "lifex", rng = cfg$rng, kernel = cfg$kernel, threads = cfg$threads,
                   fixes = cfg$fixes),
              extra,
              list(chains = cfg$stats$chains, versions = .lx_versions()))
    tryCatch(lx_record_step(file.path(dir, "lifexR.json"), step),
             error = function(e) warning("lifexR: lifexR.json not written: ", conditionMessage(e),
                                         call. = FALSE))
    invisible()
}
