//! lifexR's Rust side: the entry points that lifexR's R code calls (through extendr) to run
//! lifex's loops on data, settings and states that bayesLife's own R code has prepared.
//!
//! Every function takes plain R vectors and returns a list of plain vectors, which the R side
//! puts back where bayesLife keeps them; none reads or writes a file of bayesLife's.  Random
//! numbers come from one of two sources:
//!
//! * `"lifex"`: lifex's own ChaCha20 streams, from a 64-bit seed that the R side draws from R's
//!   generator (two uniform draws), so that `set.seed()` makes a run repeatable;
//! * `"R"`: R's own generator (the replay mode), whose `.Random.seed` comes in and goes back out,
//!   so that the draws are the ones bayesLife would make with the same seed.
//!
//! The functions mirror bayesLife 5.3-1's loops: `e0.mcmc.sampling` ([`lx_chain_new`],
//! [`lx_chain_advance`], with [`lx_streams_find`] and [`lx_streams_save`] for a chain that goes
//! on with its streams where they stood), `e0.mcmc.sampling.extra` ([`lx_extra_new`],
//! [`lx_extra_advance`]),
//! the trajectory loop of `run.e0.projection.for.all.countries` ([`lx_trajectories`]), hett's
//! `tlm` as `e0.jmale.estimate` calls it ([`lx_tlm`]) and the trajectory loop of
//! `.do.jmale.predict` ([`lx_male_trajectories`]).

use extendr_api::Result;
use extendr_api::prelude::*;
use lifex_core::dl::{CountryData, DlPars, FastWork};
use lifex_core::extra::update_extra;
use lifex_core::gap::{GapError, GapEstimates, GapOptions, male_path, tlm};
use lifex_core::mcmc::{
    self, ChainRunner, Kernel, Model, State, StreamPositions, SweepConfig, World,
};
use lifex_core::options::{CountryBounds, Options};
use lifex_core::projection::{
    BoundCounts, LowerBound, ProjectionError, TrajectorySettings, country_trajectories,
};
use lifex_core::rng::{Slot, Stream, stream};
use lifex_core::rrng::RRng;
use lifex_core::samplers::{Events, SamplerError};
use std::collections::HashSet;

/// The number of values R keeps in `.Random.seed` for its Mersenne-Twister.
const R_SEED_LEN: usize = 626;

fn fail(msg: impl Into<String>) -> Error {
    Error::Other(format!("lifexR: {}", msg.into()))
}

fn err<T>(msg: impl Into<String>) -> Result<T> {
    Err(fail(msg))
}

/// A numeric vector (doubles, or integers and logicals with `NA` as NaN); `NULL` is empty.
fn reals(x: &Robj, what: &str) -> Result<Vec<f64>> {
    if x.is_null() {
        return Ok(Vec::new());
    }
    if let Some(s) = x.as_real_slice() {
        return Ok(s.to_vec());
    }
    if let Some(s) = x.as_integer_slice() {
        return Ok(s
            .iter()
            .map(|&v| if v == i32::MIN { f64::NAN } else { v as f64 })
            .collect());
    }
    if let Some(s) = x.as_logical_slice() {
        return Ok(s
            .iter()
            .map(|b| if b.is_na() { f64::NAN } else { b.0 as f64 })
            .collect());
    }
    err(format!("{what} must be numeric"))
}

fn real(x: &Robj, what: &str) -> Result<f64> {
    match reals(x, what)?.as_slice() {
        [v] => Ok(*v),
        v => err(format!("{what} must be one number, not {}", v.len())),
    }
}

fn count(x: &Robj, what: &str) -> Result<u64> {
    let v = real(x, what)?;
    if !(v.is_finite() && v >= 0.0 && v.fract() == 0.0) {
        return err(format!("{what} must be a whole number >= 0, not {v}"));
    }
    Ok(v as u64)
}

fn ints(x: &Robj, what: &str) -> Result<Vec<i32>> {
    if let Some(s) = x.as_integer_slice() {
        return Ok(s.to_vec());
    }
    reals(x, what)?
        .into_iter()
        .map(|v| {
            if v.fract() == 0.0 && v.abs() <= i32::MAX as f64 {
                Ok(v as i32)
            } else {
                err(format!("{what} must hold integers"))
            }
        })
        .collect()
}

fn string(x: &Robj, what: &str) -> Result<String> {
    match x.as_str() {
        Some(s) => Ok(s.to_string()),
        None => err(format!("{what} must be a string")),
    }
}

/// lifex's 64-bit seed from the two 32-bit halves the R side draws.
fn seed64(x: &Robj) -> Result<u64> {
    let v = reals(x, "seed")?;
    let half = |h: &f64| h.is_finite() && *h >= 0.0 && *h < 4294967296.0 && h.fract() == 0.0;
    if v.len() != 2 || !v.iter().all(half) {
        return err("the seed must be two whole numbers in [0, 2^32)");
    }
    Ok(((v[0] as u64) << 32) | (v[1] as u64))
}

/// R's generator from `.Random.seed`.
fn r_rng(x: &Robj) -> Result<RRng> {
    let s = ints(x, ".Random.seed")?;
    RRng::from_r_seed(&s).map_err(|e| fail(e.to_string()))
}

fn kernel(x: &Robj) -> Result<Kernel> {
    match string(x, "kernel")?.as_str() {
        "fast" => Ok(Kernel::Fast),
        "exact" => Ok(Kernel::Exact),
        k => err(format!("kernel must be \"fast\" or \"exact\", not \"{k}\"")),
    }
}

/// Where the random numbers of a call come from.
enum Source {
    Lifex(u64),
    R(Box<RRng>),
}

fn source(mode: &Robj, seed: &Robj, r_seed: &Robj) -> Result<Source> {
    match string(mode, "rng")?.as_str() {
        "lifex" => Ok(Source::Lifex(seed64(seed)?)),
        "R" => Ok(Source::R(Box::new(r_rng(r_seed)?))),
        m => err(format!("rng must be \"lifex\" or \"R\", not \"{m}\"")),
    }
}

/// Settings from bayesLife's `meta$mcmc.options` flattened (nested names joined by dots): the
/// settings lifex's sampler reads, each required, applied to bayesLife's annual defaults.
/// Starting values (`ini`) are not sampler settings (R draws the starting state), and the other
/// options (`buffer.size`, `auto.conf`, `world.parameters`, ...) are not lifex's.
fn options(names: &Robj, values: &Robj) -> Result<Options> {
    let Some(names) = names.as_str_vector() else {
        return err("option names must be strings");
    };
    let Some(values) = values.as_list() else {
        return err("option values must be a list");
    };
    if names.len() != values.len() {
        return err("as many option names as values are needed");
    }
    let wanted = |n: &str| Options::NAMES.contains(&n) && !Options::INI_NAMES.contains(&n);
    let mut opts = Options::annual();
    let mut seen = HashSet::new();
    for (name, v) in names.iter().zip(values.values()) {
        if !wanted(name) {
            continue;
        }
        let vals = reals(&v, name)?;
        opts.set(name, &vals)
            .map_err(|e| fail(format!("meta$mcmc.options: {e}")))?;
        seen.insert(*name);
    }
    let missing: Vec<&str> = Options::NAMES
        .iter()
        .copied()
        .filter(|n| wanted(n) && !seen.contains(n))
        .collect();
    if !missing.is_empty() {
        return err(format!(
            "meta$mcmc.options lacks the sampler's setting(s) {}",
            missing.join(", ")
        ));
    }
    Ok(opts)
}

/// Country data in `get.DLdata.for.estimation`'s order, concatenated: each country's e0, gains
/// and spreads, and how many each country has.
fn country_data(e0: &Robj, dct: &Robj, loess: &Robj, n: &Robj) -> Result<Vec<CountryData>> {
    let (e0, dct, loess) = (reals(e0, "e0")?, reals(dct, "dct")?, reals(loess, "loess")?);
    let n = ints(n, "counts")?;
    let total: i64 = n.iter().map(|&k| k as i64).sum();
    if n.iter().any(|&k| k < 0) || total as usize != e0.len() {
        return err("the country counts do not add up to the data's length");
    }
    if dct.len() != e0.len() || loess.len() != e0.len() {
        return err("e0, gains and spreads differ in length");
    }
    let mut out = Vec::with_capacity(n.len());
    let mut at = 0;
    for &k in &n {
        let k = k as usize;
        out.push(CountryData {
            years: vec![0; k],
            e0: e0[at..at + k].to_vec(),
            dct: dct[at..at + k].to_vec(),
            loess: loess[at..at + k].to_vec(),
        });
        at += k;
    }
    Ok(out)
}

/// Bounds from two C x 6 matrices (R's column order): the lower and upper bounds of D1..D4, k, z.
fn bounds(low: &Robj, up: &Robj, c: usize) -> Result<Vec<CountryBounds>> {
    let (low, up) = (reals(low, "lower bounds")?, reals(up, "upper bounds")?);
    if low.len() != 6 * c || up.len() != 6 * c {
        return err(format!("the bounds must be {c} x 6 matrices"));
    }
    Ok((0..c)
        .map(|j| CountryBounds {
            low: std::array::from_fn(|p| low[j + p * c]),
            up: std::array::from_fn(|p| up[j + p * c]),
        })
        .collect())
}

/// Countries' parameters from a 6 x C matrix (D1..D4, k, z in each column).
fn country_pars(x: &Robj, c: usize, what: &str) -> Result<Vec<DlPars>> {
    let v = reals(x, what)?;
    if v.len() != 6 * c {
        return err(format!("{what} must be a 6 x {c} matrix"));
    }
    Ok((0..c)
        .map(|j| std::array::from_fn(|p| v[6 * j + p]))
        .collect())
}

fn world(x: &[f64]) -> Result<World> {
    match <&[f64; 13]>::try_from(x) {
        Ok(a) => Ok(World::from_array(a)),
        Err(_) => err("the world parameters must be 13 numbers"),
    }
}

/// The inputs of a model, as the R side passes them.
struct ModelInputs<'a> {
    e0: &'a Robj,
    dct: &'a Robj,
    loess: &'a Robj,
    n: &'a Robj,
    low: &'a Robj,
    up: &'a Robj,
    opt_names: &'a Robj,
    opt_values: &'a Robj,
}

impl ModelInputs<'_> {
    fn build(&self) -> Result<Model> {
        let data = country_data(self.e0, self.dct, self.loess, self.n)?;
        let b = bounds(self.low, self.up, data.len())?;
        let opts = options(self.opt_names, self.opt_values)?;
        Model::from_parts(data, b, &opts).map_err(|e| fail(e.to_string()))
    }
}

fn events_robj(e: &Events) -> Robj {
    list!(
        rnorm_trunc_maxit = e.rnorm_trunc_maxit as f64,
        rgamma_ltrunc_maxit = e.rgamma_ltrunc_maxit as f64,
        world_delta_retries = e.world_delta_retries as f64,
        country_delta_retries = e.country_delta_retries as f64,
        delta_sweeps_exhausted = e.delta_sweeps_exhausted as f64
    )
    .into()
}

fn pool(threads: usize) -> Result<Option<rayon::ThreadPool>> {
    if threads <= 1 {
        return Ok(None);
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map(Some)
        .map_err(|e| fail(format!("threads: {e}")))
}

fn sampler_error(e: SamplerError) -> Error {
    fail(format!("the sampler stopped: {e}"))
}

// ------------------------------------------------------------------------------------------
// The sampler: e0.mcmc.sampling

/// A chain that bayesLife's `e0.mcmc.sampling` hands to lifex, advanced in chunks.
pub struct Chain {
    model: Model,
    thin: u64,
    last: u64,
    pool: Option<rayon::ThreadPool>,
    run: ChainRun,
}

enum ChainRun {
    /// lifex's streams: each country its own, so threads do not change the draws.  `seed` is the
    /// chain's, kept for lifexR-streams.json.
    Lifex { runner: Box<ChainRunner>, seed: u64 },
    /// R's generator, every step in R's sequential order (bayesLife with `parallel = FALSE`).
    R(Box<RChain>),
}

struct RChain {
    state: State,
    rng: RRng,
    work: Vec<FastWork>,
    events: Events,
    iter: u64,
    kernel: Kernel,
    /// the stored draws of the current chunk, with R's generator after each
    draws: Vec<(u64, State, Vec<i32>)>,
}

/// A chain at the state bayesLife's R code holds (`finished.iter` iterations done), to be run to
/// iteration `last` (`mcmc$iter`) with bayesLife's thinning.  `chain_id` (1-based) picks lifex's
/// streams; R's generator is the session's.  `positions` is `NULL` for the streams' start, or
/// (lifex's streams only) where they stood after `finished_iter`, from [`lx_streams_find`]: the
/// world stream's word position, then each country's, as decimal strings.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn lx_chain_new(
    e0: Robj,
    dct: Robj,
    loess: Robj,
    n: Robj,
    low: Robj,
    up: Robj,
    opt_names: Robj,
    opt_values: Robj,
    world_now: Robj,
    countries_now: Robj,
    finished_iter: Robj,
    thin: Robj,
    last: Robj,
    rng: Robj,
    seed: Robj,
    r_seed: Robj,
    threads: Robj,
    kernel_name: Robj,
    chain_id: Robj,
    positions: Robj,
) -> Result<Robj> {
    let inputs = ModelInputs {
        e0: &e0,
        dct: &dct,
        loess: &loess,
        n: &n,
        low: &low,
        up: &up,
        opt_names: &opt_names,
        opt_values: &opt_values,
    };
    let m = inputs.build()?;
    let c = m.n_countries();
    let positions = stream_positions(&positions)?;
    let state = State {
        world: world(&reals(&world_now, "world parameters")?)?,
        countries: country_pars(&countries_now, c, "country parameters")?,
    };
    let iter = count(&finished_iter, "finished.iter")?;
    let thin = count(&thin, "thin")?.max(1);
    let last = count(&last, "iter")?;
    let threads = count(&threads, "threads")? as usize;
    let k = kernel(&kernel_name)?;
    let run = match source(&rng, &seed, &r_seed)? {
        Source::Lifex(s) => {
            let id = count(&chain_id, "chain id")?.saturating_sub(1) as usize;
            let cfg = SweepConfig {
                kernel: k,
                parallel: threads > 1,
            };
            let runner = match &positions {
                None => ChainRunner::resume(&m, state, iter, thin, s, id, cfg),
                Some(p) => ChainRunner::resume_at(&m, state, iter, thin, s, id, cfg, p)
                    .map_err(|e| fail(e.to_string()))?,
            };
            ChainRun::Lifex {
                runner: Box::new(runner),
                seed: s,
            }
        }
        Source::R(_) if positions.is_some() => {
            return err("stream positions are for lifex's streams, not R's generator");
        }
        Source::R(r) => ChainRun::R(Box::new(RChain {
            state,
            rng: *r,
            work: vec![FastWork::default(); c],
            events: Events::default(),
            iter,
            kernel: k,
            draws: Vec::new(),
        })),
    };
    let chain = Chain {
        model: m,
        thin,
        last,
        pool: pool(threads)?,
        run,
    };
    Ok(ExternalPtr::new(chain).into())
}

/// Runs the chain to iteration `end` and returns the draws bayesLife stores in that stretch (at
/// multiples of `thin` and the chain's last iteration): their iterations, the world parameters
/// (13 x draws, in `mcmc::WORLD_NAMES`' order), the countries' parameters (6 x C x draws), R's
/// generator after each draw and at the end (rng = "R"), and the events R warns about.
#[extendr]
fn lx_chain_advance(mut chain: Robj, end: Robj) -> Result<Robj> {
    let ptr: &mut ExternalPtr<Chain> = (&mut chain).try_into()?;
    let ch = ptr.try_addr_mut()?;
    let end = count(&end, "end")?;
    if end > ch.last {
        return err(format!(
            "cannot run past the chain's last iteration {}",
            ch.last
        ));
    }
    let Chain {
        model,
        thin,
        last,
        pool,
        run,
    } = ch;
    let t0 = std::time::Instant::now();
    let mut go = || -> std::result::Result<(), SamplerError> {
        match run {
            ChainRun::Lifex { runner, .. } => runner.advance_to(model, end, *last),
            ChainRun::R(r) => {
                for it in r.iter + 1..=end {
                    mcmc::sweep_shared(
                        model,
                        &mut r.state,
                        &mut r.rng,
                        &mut r.work,
                        r.kernel,
                        &mut r.events,
                    )?;
                    r.iter = it;
                    if it % *thin == 0 || it == *last {
                        r.draws.push((it, r.state.clone(), r.rng.to_r_seed()));
                    }
                }
                Ok(())
            }
        }
    };
    match pool {
        Some(p) => p.install(go),
        None => go(),
    }
    .map_err(sampler_error)?;
    let seconds = t0.elapsed().as_secs_f64();
    let mut iters = Vec::new();
    let mut w = Vec::new();
    let mut cs = Vec::new();
    let (seeds, seed_end, events): (Robj, Robj, Events) = match run {
        ChainRun::Lifex { runner: r, .. } => {
            let d = r.take_draws();
            iters.extend(d.iters.iter().map(|&i| i as f64));
            for a in &d.world {
                w.extend_from_slice(a);
            }
            for p in &d.countries {
                cs.extend_from_slice(p);
            }
            (().into(), ().into(), r.events)
        }
        ChainRun::R(r) => {
            let mut s = Vec::with_capacity(r.draws.len() * R_SEED_LEN);
            for (it, st, rs) in r.draws.drain(..) {
                iters.push(it as f64);
                w.extend_from_slice(&st.world.to_array());
                for p in &st.countries {
                    cs.extend_from_slice(p);
                }
                s.extend(rs);
            }
            (s.into(), r.rng.to_r_seed().into(), r.events)
        }
    };
    Ok(list!(
        iter = iters,
        world = w,
        countries = cs,
        rseed = seeds,
        rseed_end = seed_end,
        events = events_robj(&events),
        seconds = seconds
    )
    .into())
}

// ------------------------------------------------------------------------------------------
// Where a chain's streams stand: lifexR-streams.json

/// Stream positions from R: `NULL`, or the world stream's and each country's as decimal strings.
fn stream_positions(x: &Robj) -> Result<Option<StreamPositions>> {
    if x.is_null() {
        return Ok(None);
    }
    let Some(v) = x.as_str_vector() else {
        return err("the stream positions must be strings");
    };
    let Some((world, countries)) = v.split_first() else {
        return err("the stream positions are empty");
    };
    StreamPositions::from_decimal(world, countries)
        .map(Some)
        .map_err(|e| fail(e.to_string()))
}

/// The layout of lifexR-streams.json.
const STREAMS_LAYOUT: u64 = 1;

/// The world parameters as their doubles' bits (16 hexadecimal digits each), so that they are
/// kept and compared exactly.
fn world_bits(w: &[f64]) -> Vec<String> {
    w.iter().map(|v| format!("{:016x}", v.to_bits())).collect()
}

fn streams_doc() -> serde_json::Value {
    serde_json::json!({
        "about": concat!(
            "lifexR's record of where each chain's lifex random streams stand after the ",
            "chain's last stored iteration (lifexR.options(rng = \"lifex\")), so that ",
            "continue.e0.mcmc goes on with the draws of one run without a stop. bayesLife ",
            "does not read this file; without it a continuation starts new streams seeded ",
            "from R's generator."
        ),
        "layout": STREAMS_LAYOUT,
        "chains": {}
    })
}

/// Keeps where a chain on lifex's streams stands after its last iteration: the entry `chain_id`
/// of the JSON file `path` (lifexR-streams.json), with the chain's seed, its iteration, its world
/// parameters (their bits) and the country codes, which [`lx_streams_find`] checks before it
/// gives the positions back.  The other chains' entries are kept.  The file is written whole to
/// a temporary file, then renamed, so it is never left half written.
#[extendr]
fn lx_streams_save(mut chain: Robj, path: Robj, chain_id: Robj, codes: Robj) -> Result<()> {
    let ptr: &mut ExternalPtr<Chain> = (&mut chain).try_into()?;
    let ch = ptr.try_addr_mut()?;
    let ChainRun::Lifex { runner, seed } = &ch.run else {
        return err("only a chain on lifex's streams has stream positions");
    };
    let path = string(&path, "path")?;
    let id = count(&chain_id, "chain id")?;
    let codes = ints(&codes, "country codes")?;
    if codes.len() != runner.state.countries.len() {
        return err("one country code per country of the chain is needed");
    }
    let (world_pos, country_pos) = runner.positions().to_decimal();
    let entry = serde_json::json!({
        "iter": runner.iter,
        "seed": seed.to_string(),
        "world": world_bits(&runner.state.world.to_array()),
        "country_codes": codes,
        "rng_world": world_pos,
        "rng_countries": country_pos,
    });
    // a file that cannot be read as this layout is replaced: none of its entries could be used
    let mut doc = std::fs::read_to_string(&path)
        .ok()
        .and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok())
        .filter(|d| {
            d.get("layout").and_then(serde_json::Value::as_u64) == Some(STREAMS_LAYOUT)
                && d.get("chains").is_some_and(serde_json::Value::is_object)
        })
        .unwrap_or_else(streams_doc);
    doc["chains"][id.to_string()] = entry;
    let text = serde_json::to_string_pretty(&doc).expect("JSON") + "\n";
    let tmp = format!("{path}.tmp");
    std::fs::write(&tmp, text).map_err(|e| fail(format!("{tmp}: {e}")))?;
    std::fs::rename(&tmp, &path).map_err(|e| fail(format!("{path}: {e}")))
}

/// The entry `chain_id` of lifexR-streams.json (`path`), if it is this chain's state: after
/// iteration `iter` (the chain's `finished.iter`), for the same countries (`codes`) and with the
/// same world parameters, bit for bit (`world_now`, from bayesLife's stored chain).  Returns the
/// chain's seed (two 32-bit halves, as the R side draws one) and its stream positions for
/// [`lx_chain_new`], with `why` `NULL`; otherwise `seed` and `positions` are `NULL` and `why`
/// says why, in a few words, for lifexR.json.
#[extendr]
fn lx_streams_find(
    path: Robj,
    chain_id: Robj,
    iter: Robj,
    codes: Robj,
    world_now: Robj,
) -> Result<Robj> {
    let path = string(&path, "path")?;
    let id = count(&chain_id, "chain id")?;
    let iter = count(&iter, "finished.iter")?;
    let codes = ints(&codes, "country codes")?;
    let world = reals(&world_now, "world parameters")?;
    Ok(match find_streams(&path, id, iter, &codes, &world) {
        Ok((seed, p)) => {
            let (w, c) = p.to_decimal();
            let mut positions = vec![w];
            positions.extend(c);
            let halves = vec![(seed >> 32) as f64, (seed & 0xffff_ffff) as f64];
            list!(seed = halves, positions = positions, why = ())
        }
        Err(why) => list!(seed = (), positions = (), why = why),
    }
    .into())
}

fn find_streams(
    path: &str,
    id: u64,
    iter: u64,
    codes: &[i32],
    world: &[f64],
) -> std::result::Result<(u64, StreamPositions), String> {
    use serde_json::Value;
    let text = std::fs::read_to_string(path).map_err(|_| "no lifexR-streams.json".to_string())?;
    let doc: Value = serde_json::from_str(&text)
        .map_err(|_| "lifexR-streams.json is not lifexR's JSON".to_string())?;
    if doc.get("layout").and_then(Value::as_u64) != Some(STREAMS_LAYOUT) {
        return Err("lifexR-streams.json has another layout".into());
    }
    let e = doc
        .get("chains")
        .and_then(|c| c.get(id.to_string()))
        .ok_or_else(|| format!("no state for chain {id}"))?;
    let bad = || format!("chain {id}'s state is incomplete");
    let at = e.get("iter").and_then(Value::as_u64).ok_or_else(bad)?;
    if at != iter {
        return Err(format!(
            "the state is after iteration {at}, the chain's stored draws end at {iter}"
        ));
    }
    let strings = |key: &str| -> Option<Vec<&str>> {
        e.get(key)?
            .as_array()?
            .iter()
            .map(Value::as_str)
            .collect::<Option<Vec<_>>>()
    };
    let stored_codes: Vec<i64> = e
        .get("country_codes")
        .and_then(Value::as_array)
        .and_then(|a| a.iter().map(Value::as_i64).collect())
        .ok_or_else(bad)?;
    if stored_codes != codes.iter().map(|&c| c as i64).collect::<Vec<_>>() {
        return Err("the state's countries are not the chain's".into());
    }
    if strings("world").ok_or_else(bad)? != world_bits(world) {
        return Err("the state's world parameters are not the chain's".into());
    }
    let seed = e
        .get("seed")
        .and_then(Value::as_str)
        .and_then(|s| s.parse::<u64>().ok())
        .ok_or_else(bad)?;
    let world_pos = e.get("rng_world").and_then(Value::as_str).ok_or_else(bad)?;
    let country_pos = strings("rng_countries").ok_or_else(bad)?;
    if country_pos.len() != codes.len() {
        return Err(bad());
    }
    let p = StreamPositions::from_decimal(world_pos, &country_pos).map_err(|_| bad())?;
    Ok((seed, p))
}

// ------------------------------------------------------------------------------------------
// The added populations: e0.mcmc.sampling.extra

/// The populations `run.e0.mcmc.extra` samples in one chain, given the world parameters
/// bayesLife's R code picks for each iteration.
pub struct Extra {
    model: Model,
    pars: Vec<DlPars>,
    kernel: Kernel,
    rng: ExtraRng,
    events: Events,
}

enum ExtraRng {
    Lifex(Box<Stream>),
    R(Box<RRng>),
}

/// The added populations' data, bounds and starting values (6 x C), and the random source.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn lx_extra_new(
    e0: Robj,
    dct: Robj,
    loess: Robj,
    n: Robj,
    low: Robj,
    up: Robj,
    opt_names: Robj,
    opt_values: Robj,
    init: Robj,
    rng: Robj,
    seed: Robj,
    r_seed: Robj,
    kernel_name: Robj,
    chain_id: Robj,
) -> Result<Robj> {
    let inputs = ModelInputs {
        e0: &e0,
        dct: &dct,
        loess: &loess,
        n: &n,
        low: &low,
        up: &up,
        opt_names: &opt_names,
        opt_values: &opt_values,
    };
    let m = inputs.build()?;
    let pars = country_pars(&init, m.n_countries(), "starting values")?;
    let src = match source(&rng, &seed, &r_seed)? {
        Source::Lifex(s) => {
            let id = count(&chain_id, "chain id")?.saturating_sub(1) as usize;
            ExtraRng::Lifex(Box::new(stream(s, id, Slot::Extra)))
        }
        Source::R(r) => ExtraRng::R(r),
    };
    Ok(ExternalPtr::new(Extra {
        model: m,
        pars,
        kernel: kernel(&kernel_name)?,
        rng: src,
        events: Events::default(),
    })
    .into())
}

/// One update of every added population per row of `worlds` (iterations x 13, in
/// `mcmc::WORLD_NAMES`' order); returns their parameters after each iteration (6 x C x
/// iterations) and R's generator at the end (rng = "R").
#[extendr]
fn lx_extra_advance(mut extra: Robj, worlds: Robj) -> Result<Robj> {
    let ptr: &mut ExternalPtr<Extra> = (&mut extra).try_into()?;
    let ex = ptr.try_addr_mut()?;
    let w = reals(&worlds, "worlds")?;
    if w.len() % 13 != 0 {
        return err("worlds must have 13 columns");
    }
    let n = w.len() / 13;
    let worlds: Vec<World> = (0..n)
        .map(|i| World::from_array(&std::array::from_fn(|p| w[i + p * n])))
        .collect();
    let idx: Vec<usize> = (0..ex.model.n_countries()).collect();
    let Extra {
        model,
        pars,
        kernel,
        rng,
        events,
    } = ex;
    let out = match rng {
        ExtraRng::Lifex(r) => update_extra(model, &idx, &worlds, pars, *kernel, r.as_mut(), events),
        ExtraRng::R(r) => update_extra(model, &idx, &worlds, pars, *kernel, r.as_mut(), events),
    }
    .map_err(sampler_error)?;
    if let Some(last) = out.last() {
        *pars = last.clone();
    }
    let mut v = Vec::with_capacity(out.len() * idx.len() * 6);
    for it in &out {
        for p in it {
            v.extend_from_slice(p);
        }
    }
    let seed_end: Robj = match rng {
        ExtraRng::R(r) => r.to_r_seed().into(),
        ExtraRng::Lifex(_) => ().into(),
    };
    Ok(list!(pars = v, rseed_end = seed_end, events = events_robj(events)).into())
}

// ------------------------------------------------------------------------------------------
// The female trajectories: run.e0.projection.for.all.countries

/// One country's trajectories, one per draw: `pars` (draws x 6, R's column order: D1..D4, k, z)
/// and `omega`, `n_proj` years from `l_start`.  `lower` (NaN: none) and `max_tries` are MDMx's
/// fix of bayesLife issue #9, `stop_negative_e0` the fix that stops where bayesLife leaves the
/// last year NaN.  Returns `traj` (n_proj x draws, R's column order), R's generator at the end
/// (rng = "R") and `nan`, the number of NaN years, for which R would have warned "NAs produced".
/// With rng = "lifex" the stream is the prediction's seed and `stream_id` (the country's index).
#[extendr]
#[allow(clippy::too_many_arguments)]
fn lx_trajectories(
    code: Robj,
    pars: Robj,
    omega: Robj,
    l_start: Robj,
    n_proj: Robj,
    p1: Robj,
    p2: Robj,
    constant_variance: Robj,
    lower: Robj,
    max_tries: Robj,
    stop_negative_e0: Robj,
    rng: Robj,
    seed: Robj,
    r_seed: Robj,
    stream_id: Robj,
) -> Result<Robj> {
    let omega = reals(&omega, "omega")?;
    let nd = omega.len();
    let p = reals(&pars, "parameters")?;
    if p.len() != 6 * nd {
        return err("the parameters must be a draws x 6 matrix with one row per omega");
    }
    let draws: Vec<DlPars> = (0..nd)
        .map(|j| std::array::from_fn(|k| p[j + k * nd]))
        .collect();
    let lower = real(&lower, "lower bound")?;
    let stop_negative_e0 = stop_negative_e0.as_bool().unwrap_or(false);
    let settings = TrajectorySettings {
        p1: real(&p1, "dl.p1")?,
        p2: real(&p2, "dl.p2")?,
        constant_variance: constant_variance.as_bool().unwrap_or(false),
        lower_bound: if lower.is_nan() {
            None
        } else {
            Some(LowerBound {
                lower,
                max_tries: count(&max_tries, "max_tries")?.max(1) as usize,
            })
        },
        stop_negative_e0,
    };
    let code = real(&code, "country code")? as i64;
    let l_start = real(&l_start, "l.start")?;
    let n_proj = count(&n_proj, "n.proj")? as usize;
    let mut counts = BoundCounts::default();
    let (traj, seed_end): (_, Robj) = match source(&rng, &seed, &r_seed)? {
        Source::Lifex(s) => {
            let mut r = stream(s, count(&stream_id, "stream id")? as usize, Slot::Predict);
            let t = country_trajectories(
                code,
                &draws,
                &omega,
                l_start,
                n_proj,
                &settings,
                &mut r,
                &mut counts,
            );
            (t, ().into())
        }
        Source::R(mut r) => {
            let t = country_trajectories(
                code,
                &draws,
                &omega,
                l_start,
                n_proj,
                &settings,
                r.as_mut(),
                &mut counts,
            );
            (t, r.to_r_seed().into())
        }
    };
    let traj = traj.map_err(|e| match e {
        ProjectionError::OutsideSpreadTable { code, value } => fail(format!(
            "country {code}: a trajectory reached e0 {value}, outside bayesLife's spread table, \
             {} (bayesLife issue #9; lifexR.options(fixes = list(lower_bound = ...)) bounds the \
             trajectories)",
            if stop_negative_e0 {
                "and the fix stop_negative_e0 stops here (bayesLife stops too unless this is the \
                 year before the last, where it leaves the last year NaN)"
            } else {
                "where bayesLife stops with 'NA/NaN/Inf in foreign function call'"
            }
        )),
        e => fail(e.to_string()),
    })?;
    // R's matrix is years x draws, column by column: draw j's years are contiguous
    let mut v = Vec::with_capacity(n_proj * nd);
    for j in 0..nd {
        for row in &traj {
            v.push(row[j]);
        }
    }
    Ok(list!(
        traj = v,
        rseed_end = seed_end,
        redraws = counts.redraws as f64,
        clamped = counts.clamped as f64,
        nan = counts.nan as f64
    )
    .into())
}

// ------------------------------------------------------------------------------------------
// The gap model: e0.jmale.estimate and .do.jmale.predict

/// hett's `tlm(G ~ ., estDof = TRUE, start = list(dof = start_dof))` on equation 1's rows as
/// `e0.jmale.estimate` builds them: `x` (rows x p, the intercept's column included) and `y`.
/// Returns the location coefficients, the log scale, the degrees of freedom and the iterations.
#[extendr]
fn lx_tlm(x: Robj, y: Robj, start_dof: Robj) -> Result<Robj> {
    let y = reals(&y, "y")?;
    let xv = reals(&x, "x")?;
    let n = y.len();
    if n == 0 || xv.len() % n != 0 {
        return err("x must have one row per value of y");
    }
    let p = xv.len() / n;
    let rows: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..p).map(|j| xv[i + j * n]).collect())
        .collect();
    let fit = tlm(&rows, &y, p, real(&start_dof, "start dof")?)
        .map_err(|e| fail(format!("the gap model: {e}")))?;
    Ok(list!(
        coefficients = fit.beta,
        lambda = fit.lambda,
        dof = fit.dof,
        iter = fit.iter as f64,
        loglik = fit.loglik
    )
    .into())
}

/// One country's male trajectories from its female ones (`ftraj`, years x trajectories in R's
/// column order, the present year's row excluded), from the present year's gap `g1`:
/// `.do.jmale.predict`'s loop over trajectories.  `coef` is equation 1's (intercept, e0.1953,
/// Gprev, e0, e0d75); `dof2` NaN means equation 2's errors are normal (bayesLife's constant gap).
///
/// Where a female year is NaN, bayesLife stops (its `if` on a missing value) after drawing the
/// trajectories before it and the years before it in its own trajectory, and draws nothing in
/// that year.  This function stops there too and returns `nan_at`, the year and the trajectory
/// (1-based), with R's generator where bayesLife leaves it, so that the R side lets bayesLife's
/// own step raise R's error, message and call; otherwise `nan_at` is `NULL`.
#[extendr]
#[allow(clippy::too_many_arguments)]
fn lx_male_trajectories(
    g1: Robj,
    e53: Robj,
    ftraj: Robj,
    n_years: Robj,
    coef: Robj,
    sigma1: Robj,
    dof1: Robj,
    gprev2: Robj,
    sigma2: Robj,
    dof2: Robj,
    gap_lim: Robj,
    max_e0: Robj,
    rng: Robj,
    seed: Robj,
    r_seed: Robj,
    stream_id: Robj,
) -> Result<Robj> {
    let f = reals(&ftraj, "female trajectories")?;
    let ny = count(&n_years, "years")? as usize;
    if ny == 0 || f.len() % ny != 0 {
        return err("the female trajectories must be a years x trajectories matrix");
    }
    let c = reals(&coef, "equation 1's coefficients")?;
    let Ok(coef) = <[f64; 5]>::try_from(c.as_slice()) else {
        return err("equation 1 needs five coefficients");
    };
    let lim = reals(&gap_lim, "gap.lim")?;
    let Ok(gap_lim) = <[f64; 2]>::try_from(lim.as_slice()) else {
        return err("gap.lim must be two numbers");
    };
    let dof2 = real(&dof2, "equation 2's dof")?;
    let est = GapEstimates {
        eq1_coef: coef,
        eq1_sigma: real(&sigma1, "sigma1")?,
        eq1_dof: real(&dof1, "dof1")?,
        eq2_gprev: real(&gprev2, "equation 2's coefficient")?,
        eq2_sigma: real(&sigma2, "sigma2")?,
        eq2_dof: (!dof2.is_nan()).then_some(dof2),
        n_eq1: 0,
        n_eq2: 0,
        e0d75_dropped: false,
        eq2_sigma_substituted: false,
        tlm_iterations: 0,
    };
    let opts = GapOptions {
        gap_lim,
        max_e0_eq1_pred: real(&max_e0, "max.e0.eq1.pred")?,
        ..GapOptions::default()
    };
    let (g1, e53) = (real(&g1, "G1")?, real(&e53, "e0.1953")?);
    type Path<'a> = dyn FnMut(&[f64]) -> std::result::Result<Vec<f64>, GapError> + 'a;
    // the trajectories in bayesLife's order, to the first NaN female year (male_path stops at a
    // trajectory's first NaN year, before drawing in it)
    let all = |one: &mut Path| {
        let mut out = Vec::with_capacity(f.len());
        for (j, col) in f.chunks(ny).enumerate() {
            match one(col) {
                Ok(m) => out.extend(m),
                Err(GapError::FemaleNaN(_)) => {
                    let i = col.iter().position(|v| v.is_nan()).unwrap_or(0);
                    return Ok((out, Some([i + 1, j + 1])));
                }
                Err(e) => return Err(e),
            }
        }
        Ok::<_, GapError>((out, None))
    };
    let (m, seed_end): (_, Robj) = match source(&rng, &seed, &r_seed)? {
        Source::Lifex(s) => {
            let mut r = stream(s, count(&stream_id, "stream id")? as usize, Slot::Predict);
            let m = all(&mut |col| male_path(g1, e53, col, false, &est, &opts, &mut r));
            (m, ().into())
        }
        Source::R(mut r) => {
            let m = all(&mut |col| male_path(g1, e53, col, false, &est, &opts, r.as_mut()));
            (m, r.to_r_seed().into())
        }
    };
    let (m, nan_at) = m.map_err(|e| fail(format!("the male projection: {e}")))?;
    let nan_at: Robj = match nan_at {
        Some(at) => at.iter().map(|&k| k as i32).collect::<Vec<_>>().into(),
        None => ().into(),
    };
    Ok(list!(traj = m, nan_at = nan_at, rseed_end = seed_end).into())
}

// ------------------------------------------------------------------------------------------
// lifexR.json and versions

/// An R value as JSON: `NULL` null, a vector of length 1 a scalar, a longer vector an array, a
/// named list an object, an unnamed list an array; NA and NaN are null.
fn to_json(x: &Robj) -> serde_json::Value {
    use serde_json::Value;
    let one = |v: Vec<Value>| -> Value {
        if v.len() == 1 {
            v.into_iter().next().expect("one value")
        } else {
            Value::Array(v)
        }
    };
    let num = |v: f64| {
        serde_json::Number::from_f64(v)
            .map(Value::Number)
            .unwrap_or(Value::Null)
    };
    match x.rtype() {
        Rtype::Null => Value::Null,
        Rtype::Logicals => one(x
            .as_logical_slice()
            .unwrap_or(&[])
            .iter()
            .map(|b| {
                if b.is_na() {
                    Value::Null
                } else {
                    Value::Bool(b.is_true())
                }
            })
            .collect()),
        Rtype::Integers => one(x
            .as_integer_slice()
            .unwrap_or(&[])
            .iter()
            .map(|&v| {
                if v == i32::MIN {
                    Value::Null
                } else {
                    Value::from(v)
                }
            })
            .collect()),
        Rtype::Doubles => one(x
            .as_real_slice()
            .unwrap_or(&[])
            .iter()
            .map(|&v| num(v))
            .collect()),
        Rtype::Strings => one(x
            .as_str_vector()
            .unwrap_or_default()
            .into_iter()
            .map(|s| Value::String(s.to_string()))
            .collect()),
        Rtype::List => {
            let l = x.as_list().expect("a list");
            let named = l.names().is_some_and(|mut n| n.all(|s| !s.is_empty()));
            if named && !l.is_empty() {
                Value::Object(
                    l.iter()
                        .map(|(k, v)| (k.to_string(), to_json(&v)))
                        .collect(),
                )
            } else {
                Value::Array(l.values().map(|v| to_json(&v)).collect())
            }
        }
        t => Value::String(format!("<{t:?}>")),
    }
}

/// Adds one step's record to the run's `lifexR.json` (created if missing): lifexR's own file,
/// beside bayesLife's, so that bayesLife's objects stay exactly bayesLife's.
#[extendr]
fn lx_record_step(path: Robj, step: Robj) -> Result<()> {
    use serde_json::{Value, json};
    let path = string(&path, "path")?;
    let mut doc: Value = match std::fs::read_to_string(&path) {
        Ok(text) => serde_json::from_str(&text)
            .map_err(|e| fail(format!("{path} is not lifexR's JSON: {e}")))?,
        Err(_) => json!({
            "about": "lifexR's record of the steps it ran on this folder: the engine, the \
                      random numbers, threads and fixes, the versions and the times. \
                      bayesLife's own files in this folder are bayesLife's.",
            "steps": []
        }),
    };
    match doc.get_mut("steps").and_then(Value::as_array_mut) {
        Some(steps) => steps.push(to_json(&step)),
        None => return err(format!("{path} has no 'steps' array")),
    }
    let text = serde_json::to_string_pretty(&doc).expect("JSON");
    std::fs::write(&path, text + "\n").map_err(|e| fail(format!("{path}: {e}")))
}

/// lifex's version and commit, and the versions of R's packages it mirrors.
#[extendr]
fn lx_versions() -> Robj {
    list!(
        lifexR_crate = env!("CARGO_PKG_VERSION"),
        lifex_core = lifex_core::VERSION,
        lifex_commit = env!("LIFEX_COMMIT"),
        mirrors = "bayesLife 5.3-1, bayesTFR 7.4-5"
    )
    .into()
}

extendr_module! {
    mod lifexR;
    fn lx_chain_new;
    fn lx_chain_advance;
    fn lx_streams_save;
    fn lx_streams_find;
    fn lx_extra_new;
    fn lx_extra_advance;
    fn lx_trajectories;
    fn lx_tlm;
    fn lx_male_trajectories;
    fn lx_record_step;
    fn lx_versions;
}
