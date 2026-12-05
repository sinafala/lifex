//! A run's own settings against R bayesLife 5.3-1 (`fixtures/make_fixtures_settings.R`):
//!
//! * the options: every value of `e0mcmc.options(annual = TRUE)` under lifex's names, before and
//!   after `mcmc.options` changes every setting lifex reads;
//! * per-country bounds (`country.overwrites`), in the world fit and in `run.e0.mcmc.extra`;
//! * `constant.variance`, in the estimation and in the trajectories;
//! * supplemental data, prepared by bayesLife's own functions from a synthetic table.
//!
//! The data preparation and the bounds are compared bit for bit on every system.  The chains are
//! replayed with R's generators and compared draw by draw (R writes 15 digits); like the other
//! replay tests they run on Apple Silicon, where R's reference was computed.

use lifex_core::data::{DataSettings, Prepared, prepare_data};
use lifex_core::dl::CountryData;
use lifex_core::options::{CountryBounds, CountryOverwrite, Options, Side, merge_overwrites};
use lifex_io::{parse_r_number, read_country_overwrites, read_e0_table};
use std::collections::HashMap;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

fn num(s: &str) -> f64 {
    parse_r_number(s).unwrap()
}

/// A fixture's header and rows.
fn rows(name: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let mut r = csv::Reader::from_path(fixture(name)).unwrap();
    let h = r.headers().unwrap().iter().map(String::from).collect();
    let rows = r
        .records()
        .map(|x| x.unwrap().iter().map(String::from).collect())
        .collect();
    (h, rows)
}

/// A flattened options fixture: each name with its values (`;`-separated in the file).
fn flat(name: &str) -> Vec<(String, Vec<f64>)> {
    rows(name)
        .1
        .into_iter()
        .map(|r| (r[0].clone(), r[1].split(';').map(num).collect()))
        .collect()
}

/// bayesLife's options that are not sampler settings (`Options::NAMES` says why).
const NOT_SETTINGS: [&str; 10] = [
    "world.parameters",
    "country.parameters",
    "buffer.size",
    "auto.conf.max.loops",
    "auto.conf.iter",
    "auto.conf.iter.incr",
    "auto.conf.nr.chains",
    "auto.conf.thin",
    "auto.conf.burnin",
    "include.hiv.countries",
];

/// Every value R lists is lifex's, bit for bit, or a name that is not a sampler setting; every
/// setting lifex takes is in R's list (starting values only when given).
fn options_equal_rs(opts: &Options, name: &str) {
    let r = flat(name);
    let mut compared = 0;
    for (n, values) in &r {
        match opts.get(n) {
            Some(ours) => {
                let same = ours.len() == values.len()
                    && ours
                        .iter()
                        .zip(values)
                        .all(|(a, b)| a.to_bits() == b.to_bits());
                assert!(same, "{name}: {n}: lifex {ours:?}, R {values:?}");
                compared += 1;
            }
            None => assert!(
                NOT_SETTINGS.contains(&n.as_str()),
                "{name}: R's option {n} is neither a lifex setting nor a known other option"
            ),
        }
    }
    for n in Options::NAMES {
        let in_r = r.iter().any(|(rn, _)| rn == n);
        if Options::INI_NAMES.contains(n) {
            // bayesLife lists a starting value only when one is given
            assert_eq!(in_r, !opts.get(n).unwrap().is_empty(), "{name}: {n}");
        } else {
            assert!(in_r, "{name}: lifex's setting {n} is not in R's options");
        }
    }
    eprintln!("{name}: {compared} settings identical to R's");
}

/// Case O's options: bayesLife's annual defaults with every change of the R run applied by name.
fn changed_options() -> Options {
    let changes = flat("settings_opt_changes.csv");
    let mut opts = Options::annual();
    opts.apply(changes.iter().map(|(n, v)| (n.as_str(), v.as_slice())))
        .unwrap();
    opts
}

/// The prepared data against R's `get.DLdata.for.estimation`, bit for bit: the countries and
/// their order, each gain's year, level, value and spread, which gains are supplemental (they
/// follow the country's other gains), and omega's shape.
fn data_equal_rs(p: &Prepared, prefix: &str) {
    let (h, d) = rows(&format!("settings_{prefix}_dldata.csv"));
    let col = |n: &str| h.iter().position(|x| x == n).unwrap();
    let (cc, cy, cs, ce, cd, cl) = (
        col("country_code"),
        col("year"),
        col("supplemental"),
        col("e0"),
        col("dct"),
        col("loess"),
    );
    let mut k = 0;
    for (j, code) in p.codes.iter().enumerate() {
        let data: &CountryData = &p.data[j];
        let n_sup = p.supplemental.as_ref().map_or(0, |s| s.n_gains[j]);
        for t in 0..data.len() {
            let r = &d[k];
            assert_eq!(num(&r[cc]) as i64, *code, "{prefix} row {k}");
            assert_eq!(num(&r[cy]) as i32, data.years[t], "{prefix} row {k}");
            let supplemental = t >= data.len() - n_sup;
            assert_eq!(num(&r[cs]) == 1.0, supplemental, "{prefix} row {k}");
            for (ours, c, what) in [
                (data.e0[t], ce, "e0"),
                (data.dct[t], cd, "dct"),
                (data.loess[t], cl, "loess"),
            ] {
                assert_eq!(
                    ours.to_bits(),
                    num(&r[c]).to_bits(),
                    "{prefix} row {k} {what}"
                );
            }
            k += 1;
        }
    }
    assert_eq!(k, d.len(), "{prefix}: R has more gains than lifex");
    let (_, s) = rows(&format!("settings_{prefix}_summary.csv"));
    let smry: HashMap<String, f64> = s.iter().map(|r| (r[0].clone(), num(&r[1]))).collect();
    assert_eq!(p.n_countries() as f64, smry["nr_countries"]);
    assert_eq!(p.n_estimation as f64, smry["nr_countries_estimation"]);
    assert_eq!(p.n_observations() as f64, smry["observations"]);
    assert_eq!(p.psi_shape.to_bits(), smry["psi_shape"].to_bits());
    eprintln!(
        "{prefix}: {k} gains of {} countries identical to bayesLife's ({} supplemental)",
        p.n_countries(),
        p.supplemental
            .as_ref()
            .map_or(0, |s| s.n_gains.iter().sum::<usize>())
    );
}

/// R's `meta$country.bounds`, by country code.
fn r_bounds(name: &str) -> Vec<(i64, CountryBounds)> {
    let (h, b) = rows(name);
    b.iter()
        .map(|r| {
            let mut cb = Options::annual().country_bounds();
            for (c, n) in h.iter().enumerate().skip(1) {
                let (par, side) = CountryBounds::parse_r_name(n).unwrap();
                cb.set(par, side, num(&r[c]));
            }
            (num(&r[0]) as i64, cb)
        })
        .collect()
}

fn bounds_equal_rs(codes: &[i64], bounds: &[CountryBounds], name: &str) {
    let r = r_bounds(name);
    assert_eq!(r.len(), codes.len(), "{name}");
    for (j, (code, rb)) in r.iter().enumerate() {
        assert_eq!(*code, codes[j], "{name}: country order");
        for par in 0..6 {
            for side in [Side::Low, Side::Up] {
                let (a, b) = (bounds[j].get(par, side), rb.get(par, side));
                assert_eq!(
                    a.to_bits(),
                    b.to_bits(),
                    "{name}: {code} {}: lifex {a}, R {b}",
                    CountryBounds::r_name(par, side)
                );
            }
        }
    }
}

fn synth_table() -> lifex_core::data::E0Table {
    read_e0_table(&fixture("synth_e0.csv")).unwrap()
}

#[test]
fn options_have_bayeslifes_names_and_values() {
    options_equal_rs(&Options::annual(), "settings_default_options.csv");
    options_equal_rs(&changed_options(), "settings_opt_options.csv");
}

#[test]
fn options_and_per_country_bounds_prepare_as_r() {
    let mut opts = changed_options();
    opts.country_overwrites =
        read_country_overwrites(&fixture("settings_opt_overwrites.csv")).unwrap();
    let p = prepare_data(&synth_table(), &DataSettings::new(1905, 1958), &opts).unwrap();
    data_equal_rs(&p, "opt");
    bounds_equal_rs(&p.codes, &p.bounds, "settings_opt_bounds.csv");
}

#[test]
fn constant_variance_prepares_as_r() {
    let settings = DataSettings {
        constant_variance: true,
        ..DataSettings::new(1905, 1958)
    };
    let p = prepare_data(&synth_table(), &settings, &Options::annual()).unwrap();
    assert!(p.data.iter().all(|d| d.loess.iter().all(|&s| s == 1.0)));
    data_equal_rs(&p, "cv");
}

#[test]
fn supplemental_data_prepare_as_r() {
    let sup = read_e0_table(&fixture("settings_suppl_e0.csv")).unwrap();
    let settings = DataSettings {
        supplemental: Some(&sup),
        ..DataSettings::new(1880, 1958)
    };
    let p = prepare_data(&synth_table(), &settings, &Options::annual()).unwrap();
    let s = p.supplemental.as_ref().unwrap();
    assert_eq!(s.years, (1880..=1899).collect::<Vec<_>>());
    // bayesTFR keeps the rows of the run's countries with an observed value, in the table's order
    let kept: Vec<i64> = s.rows.iter().map(|(c, _)| p.codes[*c]).collect();
    assert_eq!(kept, [90006, 90001, 90002, 90003]);
    data_equal_rs(&p, "suppl");
}

#[test]
fn added_populations_bounds_merge_as_r() {
    let (fit, extra) = extra_overwrites();
    let mut opts = Options::annual();
    opts.country_overwrites = merge_overwrites(&fit, &extra);
    let p =
        lifex_core::data::prepare_with_extra(&synth_table(), 1905, 1958, &opts, &[90005]).unwrap();
    bounds_equal_rs(&p.codes, &p.bounds, "settings_extra_bounds.csv");
}

/// Case X's overwrites: the world fit's and run.e0.mcmc.extra's.
fn extra_overwrites() -> (Vec<CountryOverwrite>, Vec<CountryOverwrite>) {
    let (h, r) = rows("settings_extra_overwrites.csv");
    let (mut fit, mut extra) = (Vec::new(), Vec::new());
    for row in &r {
        let code = num(&row[h.iter().position(|x| x == "country_code").unwrap()]) as i64;
        let cols = h
            .iter()
            .zip(row)
            .filter(|(n, _)| *n != "step" && *n != "country_code")
            .map(|(n, v)| (n.as_str(), num(v)));
        let ow = CountryOverwrite::from_r_columns(code, cols).unwrap();
        match row[0].as_str() {
            "fit" => fit.push(ow),
            "extra" => extra.push(ow),
            s => panic!("step {s}"),
        }
    }
    (fit, extra)
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
mod replay {
    use super::*;
    use lifex_core::dl::DlPars;
    use lifex_core::extra::{extra_indices, initial_extra, sample_extra_chain};
    use lifex_core::mcmc::{
        COUNTRY_NAMES, ChainOutput, Kernel, Model, WORLD_NAMES, World, run_chain_replay,
    };
    use lifex_core::projection::{
        BoundCounts, ChainDraws, project_female, select_draws, thinned_burnin,
    };
    use lifex_core::rrng::RRng;
    use lifex_core::samplers::Events;

    /// One R chain from a fixture: world draws and each country's draws, by code.
    struct RChain {
        world: Vec<[f64; 13]>,
        countries: HashMap<i64, Vec<DlPars>>,
    }

    fn r_chain(name: &str, chain: usize) -> RChain {
        let (h, r) = rows(name);
        let col = |n: &str| h.iter().position(|x| x == n).unwrap();
        let (cch, cd, cc, cn, cv) = (
            col("chain"),
            col("draw"),
            col("country_code"),
            col("name"),
            col("value"),
        );
        let mut out = RChain {
            world: Vec::new(),
            countries: HashMap::new(),
        };
        for row in &r {
            if num(&row[cch]) as usize != chain {
                continue;
            }
            let d = num(&row[cd]) as usize - 1;
            let v = num(&row[cv]);
            let code = num(&row[cc]);
            if code.is_nan() {
                if out.world.len() <= d {
                    out.world.resize(d + 1, [0.0; 13]);
                }
                out.world[d][WORLD_NAMES.iter().position(|w| *w == row[cn]).unwrap()] = v;
            } else {
                let x = out.countries.entry(code as i64).or_default();
                if x.len() <= d {
                    x.resize(d + 1, [0.0; 6]);
                }
                x[d][COUNTRY_NAMES.iter().position(|w| *w == row[cn]).unwrap()] = v;
            }
        }
        out
    }

    fn rel(a: f64, b: f64) -> f64 {
        if b == 0.0 {
            a.abs()
        } else {
            ((a - b) / b).abs()
        }
    }

    /// Every stored draw of a replayed chain against R's: the first draw that leaves R's chain by
    /// more than R's 15 printed digits allow, if any, and the largest relative difference.
    fn follows(out: &ChainOutput, r: &RChain, codes: &[i64]) -> (Option<String>, f64) {
        assert_eq!(out.draws.len(), r.world.len(), "number of draws");
        let c = codes.len();
        let mut worst = 0.0f64;
        for d in 0..r.world.len() {
            for j in 0..13 {
                let e = rel(out.draws.world[d][j], r.world[d][j]);
                worst = worst.max(e);
                if e > 1e-13 {
                    let w = WORLD_NAMES[j];
                    return (Some(format!("draw {}: {w}", d + 1)), worst);
                }
            }
            for (k, code) in codes.iter().enumerate() {
                for j in 0..6 {
                    let e = rel(out.draws.countries[d * c + k][j], r.countries[code][d][j]);
                    worst = worst.max(e);
                    if e > 1e-13 {
                        let n = COUNTRY_NAMES[j];
                        return (Some(format!("draw {}: {code} {n}", d + 1)), worst);
                    }
                }
            }
        }
        (None, worst)
    }

    /// Replays R's single chain (seed `seed`, 200 iterations) with both kernels; the exact kernel
    /// must follow it to the end.
    fn replay(model: &Model, codes: &[i64], seed: i32, fixture_name: &str, what: &str) {
        let r = r_chain(fixture_name, 1);
        for kernel in [Kernel::Exact, Kernel::Fast] {
            let out = run_chain_replay(model, seed, 200, 1, kernel, None).unwrap();
            let (bad, worst) = follows(&out, &r, codes);
            eprintln!(
                "{what}, {kernel:?} kernel: {}, largest relative difference {worst:.1e}",
                bad.as_deref().unwrap_or("every draw R's")
            );
            if kernel == Kernel::Exact {
                assert!(
                    bad.is_none(),
                    "{what}: the replay leaves R's chain at {bad:?}"
                );
            }
        }
    }

    /// The model as lifexR will build it from bayesLife's meta: R's prepared data and bounds.
    fn model_from_r(prefix: &str, opts: &Options) -> (Model, Vec<i64>) {
        let (h, d) = rows(&format!("settings_{prefix}_dldata.csv"));
        let col = |n: &str| h.iter().position(|x| x == n).unwrap();
        let bounds = r_bounds(&format!("settings_{prefix}_bounds.csv"));
        let codes: Vec<i64> = bounds.iter().map(|(c, _)| *c).collect();
        let mut data = vec![CountryData::default(); codes.len()];
        for r in &d {
            let c = codes
                .iter()
                .position(|&x| x == num(&r[col("country_code")]) as i64)
                .unwrap();
            data[c].years.push(num(&r[col("year")]) as i32);
            data[c].e0.push(num(&r[col("e0")]));
            data[c].dct.push(num(&r[col("dct")]));
            data[c].loess.push(num(&r[col("loess")]));
        }
        let b = bounds.into_iter().map(|(_, b)| b).collect();
        (Model::from_parts(data, b, opts).unwrap(), codes)
    }

    #[test]
    fn options_and_per_country_bounds_replay_r() {
        let mut opts = changed_options();
        opts.country_overwrites =
            read_country_overwrites(&fixture("settings_opt_overwrites.csv")).unwrap();
        let p = prepare_data(&synth_table(), &DataSettings::new(1905, 1958), &opts).unwrap();
        let model = Model::new(&p, &opts);
        replay(&model, &p.codes, 11, "settings_opt_chain.csv", "options");
        let (m, codes) = model_from_r("opt", &opts);
        replay(
            &m,
            &codes,
            11,
            "settings_opt_chain.csv",
            "options, R's meta",
        );
    }

    #[test]
    fn supplemental_data_replay_r() {
        let sup = read_e0_table(&fixture("settings_suppl_e0.csv")).unwrap();
        let settings = DataSettings {
            supplemental: Some(&sup),
            ..DataSettings::new(1880, 1958)
        };
        let opts = Options::annual();
        let p = prepare_data(&synth_table(), &settings, &opts).unwrap();
        replay(
            &Model::new(&p, &opts),
            &p.codes,
            13,
            "settings_suppl_chain.csv",
            "supplemental",
        );
        let (m, codes) = model_from_r("suppl", &opts);
        replay(
            &m,
            &codes,
            13,
            "settings_suppl_chain.csv",
            "supplemental, R's meta",
        );
    }

    #[test]
    fn constant_variance_replays_r_and_predicts_as_r() {
        let settings = DataSettings {
            constant_variance: true,
            ..DataSettings::new(1905, 1958)
        };
        let opts = Options::annual();
        let p = prepare_data(&synth_table(), &settings, &opts).unwrap();
        replay(
            &Model::new(&p, &opts),
            &p.codes,
            12,
            "settings_cv_chain.csv",
            "constant variance",
        );
        // e0.predict(seed = 9) from R's chain, as R read it back
        let r = r_chain("settings_cv_chain.csv", 1);
        let omega: Vec<f64> = r.world.iter().map(|w| w[12]).collect();
        let countries: Vec<Vec<DlPars>> = p.codes.iter().map(|c| r.countries[c].clone()).collect();
        let chains = [ChainDraws {
            thin: 1,
            omega: &omega,
            countries: countries.iter().map(|v| v.as_slice()).collect(),
        }];
        let draws = select_draws(&chains, 100, Some(40)).unwrap();
        let mut rng = RRng::set_seed(9);
        let mut counts = BoundCounts::default();
        let out = project_female(
            &p,
            &chains,
            &draws,
            1988,
            opts.dl_p1,
            opts.dl_p2,
            None,
            &mut rng,
            &mut counts,
        )
        .unwrap();
        let ours: HashMap<(i64, i32, usize), f64> = out
            .iter()
            .flat_map(|c| {
                c.traj.iter().enumerate().flat_map(move |(t, row)| {
                    row.iter()
                        .enumerate()
                        .map(move |(j, &v)| ((c.code, c.years[t], j + 1), v))
                })
            })
            .collect();
        let (_, pr) = rows("settings_cv_predict.csv");
        let (mut identical, mut worst) = (0, 0.0f64);
        for row in &pr {
            let key = (
                num(&row[0]) as i64,
                num(&row[1]) as i32,
                num(&row[2]) as usize,
            );
            let (o, v) = (ours[&key], num(&row[3]));
            identical += usize::from(o.to_bits() == v.to_bits());
            worst = worst.max(rel(o, v));
        }
        assert_eq!(pr.len(), ours.len());
        eprintln!(
            "constant variance, e0.predict: {} trajectory values, {identical} bit-identical to R's, \
             largest relative difference {worst:.1e}",
            pr.len()
        );
        assert!(worst < 1e-12, "largest relative difference {worst}");
        let (_, rec) = rows("settings_cv_predict_reconstructed.csv");
        let mut checked = 0;
        for row in &rec {
            let (code, year, v) = (num(&row[0]) as i64, num(&row[1]) as i32, num(&row[2]));
            let c = out.iter().find(|c| c.code == code).unwrap();
            if let Some(&(_, m)) = c.reconstructed.iter().find(|(y, _)| *y == year) {
                assert!(rel(m, v) < 1e-12, "{code} {year}: lifex {m}, R {v}");
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    #[test]
    fn added_populations_with_their_own_bounds_replay_r() {
        let (fit, extra) = extra_overwrites();
        let mut opts = Options::annual();
        opts.country_overwrites = merge_overwrites(&fit, &extra);
        let table = synth_table();
        let main = lifex_core::data::prepare(&table, 1905, 1958, &opts).unwrap();
        let p = lifex_core::data::prepare_with_extra(&table, 1905, 1958, &opts, &[90005]).unwrap();
        let model = Model::new(&p, &opts);
        let (replace, new) = extra_indices(main.n_estimation, main.n_countries(), p.n_countries());
        let countries: Vec<usize> = replace.iter().chain(&new).copied().collect();
        let chains = [
            r_chain("settings_extra_chain.csv", 1),
            r_chain("settings_extra_chain.csv", 2),
        ];
        let tb = thinned_burnin(1, 10);
        let pool: Vec<World> = chains
            .iter()
            .flat_map(|c| c.world[tb..].iter().map(World::from_array))
            .collect();
        let pick_from = chains[0].world.len() - tb;
        let mut rng = RRng::set_seed(31);
        let inits: Vec<_> = (0..2)
            .map(|_| initial_extra(&model, &replace, &new, &mut rng))
            .collect();
        // 90003's k.c.prior.up is 0.3: its starting value, within the options' bounds, is not
        let k3 = countries.iter().position(|&c| p.codes[c] == 90003).unwrap();
        assert!(inits.iter().any(|i| i[k3][4] > 0.3));
        let mut ev = Events::default();
        let (mut n, mut worst) = (0, 0.0f64);
        for (ch, r) in chains.iter().enumerate() {
            let out = sample_extra_chain(
                &model,
                &countries,
                &pool,
                pick_from,
                60,
                &inits[ch],
                Kernel::Exact,
                &mut rng,
                &mut ev,
            )
            .unwrap();
            for (k, &c) in countries.iter().enumerate() {
                let code = p.codes[c];
                for d in 0..60 {
                    for j in 0..6 {
                        let (a, b) = (out[d][k][j], r.countries[&code][d][j]);
                        let e = rel(a, b);
                        assert!(
                            e < 1e-13,
                            "chain {}, draw {}, {code} {}: lifex {a}, R {b}",
                            ch + 1,
                            d + 1,
                            COUNTRY_NAMES[j]
                        );
                        worst = worst.max(e);
                        n += 1;
                    }
                }
            }
        }
        eprintln!(
            "run.e0.mcmc.extra with per-country bounds: {n} values of the processed populations \
             agree with R within {worst:.1e}"
        );
    }
}
