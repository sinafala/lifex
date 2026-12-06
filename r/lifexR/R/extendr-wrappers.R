# The R functions that call lifexR's Rust code (src/rust/src/lib.rs, where each is documented).
# Internal: the functions users call are bayesLife's, in R/mcmc.R and R/bayesLife-copies.R.

lx_chain_new <- function(e0, dct, loess, n, low, up, opt_names, opt_values, world_now,
                         countries_now, finished_iter, thin, last, rng, seed, r_seed, threads,
                         kernel_name, chain_id, positions)
    .Call(wrap__lx_chain_new, e0, dct, loess, n, low, up, opt_names, opt_values, world_now,
          countries_now, finished_iter, thin, last, rng, seed, r_seed, threads, kernel_name,
          chain_id, positions)

lx_chain_advance <- function(chain, end) .Call(wrap__lx_chain_advance, chain, end)

lx_streams_save <- function(chain, path, chain_id, codes)
    .Call(wrap__lx_streams_save, chain, path, chain_id, codes)

lx_streams_find <- function(path, chain_id, iter, codes, world_now)
    .Call(wrap__lx_streams_find, path, chain_id, iter, codes, world_now)

lx_extra_new <- function(e0, dct, loess, n, low, up, opt_names, opt_values, init, rng, seed,
                         r_seed, kernel_name, chain_id)
    .Call(wrap__lx_extra_new, e0, dct, loess, n, low, up, opt_names, opt_values, init, rng, seed,
          r_seed, kernel_name, chain_id)

lx_extra_advance <- function(extra, worlds) .Call(wrap__lx_extra_advance, extra, worlds)

lx_trajectories <- function(code, pars, omega, l_start, n_proj, p1, p2, constant_variance,
                            lower, max_tries, stop_negative_e0, rng, seed, r_seed, stream_id)
    .Call(wrap__lx_trajectories, code, pars, omega, l_start, n_proj, p1, p2, constant_variance,
          lower, max_tries, stop_negative_e0, rng, seed, r_seed, stream_id)

lx_tlm <- function(x, y, start_dof) .Call(wrap__lx_tlm, x, y, start_dof)

lx_male_trajectories <- function(g1, e53, ftraj, n_years, coef, sigma1, dof1, gprev2, sigma2,
                                 dof2, gap_lim, max_e0, rng, seed, r_seed, stream_id)
    .Call(wrap__lx_male_trajectories, g1, e53, ftraj, n_years, coef, sigma1, dof1, gprev2,
          sigma2, dof2, gap_lim, max_e0, rng, seed, r_seed, stream_id)

lx_record_step <- function(path, step) .Call(wrap__lx_record_step, path, step)

lx_versions <- function() .Call(wrap__lx_versions)
