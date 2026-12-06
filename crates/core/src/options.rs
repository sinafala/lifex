//! The annual model's priors, bounds and sampler settings: bayesLife 5.3-1's
//! `e0mcmc1y.options()` defaults (`e0.mcmc1y.options.default()`), which are the five-year
//! defaults with prior option B of `DLpriors` and k and z rescaled to single years.
//!
//! Each value is written with the arithmetic bayesLife uses to derive it, so that it is the same
//! double; a test compares every value with R's.
//!
//! A run's own settings change these defaults as bayesLife's `mcmc.options` argument does:
//! [`Options::set`] takes bayesLife's names, nested names joined by dots (`"Triangle.c.prior.low"`
//! for `mcmc.options = list(Triangle.c = list(prior.low = ...))`), and replaces that value only.
//! As in bayesLife, nothing derived from a default is recomputed: changing `z.ini.up` does not
//! change `z.c.ini.norm`.  Per-country bounds (bayesLife's `country.overwrites`) are
//! [`CountryOverwrite`]s, applied in order when the data are prepared.

use thiserror::Error;

/// Settings of a block of four parameters (D1..D4 or their precisions).
#[derive(Clone, Debug, PartialEq)]
pub struct Block4 {
    /// Starting values given by the user (bayesLife's `ini`, `T1` to `T4`): one per chain, or one
    /// for every chain; `None`: drawn from `ini_low`..`ini_up` (their midpoint for one chain).
    pub ini: [Option<Vec<f64>>; 4],
    pub ini_low: [f64; 4],
    pub ini_up: [f64; 4],
    pub prior_low: [f64; 4],
    pub prior_up: [f64; 4],
    pub slice_width: [f64; 4],
}

/// Settings of a scalar world parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct Scalar {
    /// Starting values given by the user (bayesLife's `ini`), as for [`Block4::ini`].
    pub ini: Option<Vec<f64>>,
    pub ini_low: f64,
    pub ini_up: f64,
    pub prior_low: f64,
    pub prior_up: f64,
    pub slice_width: f64,
}

/// Settings of country parameters: starting values from N(ini_mean, ini_sd), clamped to the
/// prior bounds.
#[derive(Clone, Debug, PartialEq)]
pub struct CountryBlock<const N: usize> {
    pub ini_mean: [f64; N],
    pub ini_sd: [f64; N],
    pub prior_low: [f64; N],
    pub prior_up: [f64; N],
    pub slice_width: [f64; N],
}

/// `e0mcmc1y.options()`: everything the annual model's sampler reads.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Prior means of the world parameters (D1..D4, k, z).
    pub a: [f64; 6],
    /// Prior standard deviations of the world parameters.
    pub delta: [f64; 6],
    /// Prior scales of the precisions: lambda ~ Gamma(nu / 2, rate tau^2).
    pub tau: [f64; 6],
    pub triangle: Block4,
    pub k: Scalar,
    pub z: Scalar,
    /// The precisions of D1..D4 (only `ini_*` and `slice_width` are used).
    pub lambda: Block4,
    pub lambda_k: Scalar,
    pub lambda_z: Scalar,
    pub omega: Scalar,
    pub triangle_c: CountryBlock<4>,
    pub k_c: CountryBlock<1>,
    pub z_c: CountryBlock<1>,
    pub nu: f64,
    pub dl_p1: f64,
    pub dl_p2: f64,
    /// Bounds on the sum D1 + D2 + D3 + D4 (world and country).
    pub sum_triangle_lim: [f64; 2],
    /// Annual gains outside these bounds are treated as missing.
    pub outliers: [f64; 2],
    /// Per-country bounds (bayesLife's `country.overwrites`), applied in order by
    /// [`Options::bounds_for`] when the data are prepared.
    pub country_overwrites: Vec<CountryOverwrite>,
}

impl Options {
    /// bayesLife 5.3-1's annual defaults.
    pub fn annual() -> Self {
        // DLpriors, option B (the five-year values; bayesLife rescales k and z below)
        let a5 = [13.2183, 40.9121, 9.4620, 22.1044, 2.7478, 0.6270];
        let delta5 = [12.2311, 7.8385, 13.7835, 5.6280, 2.7677, 0.0714];
        let tau5 = [19.1568, 22.4103, 14.8666, 21.5181, 2.7678, 0.2650];
        let uz5 = 0.653;
        let sa = 86.0;
        let div = [1.0, 1.0, 1.0, 1.0, 5.0, 5.0];
        let scale = |v: [f64; 6]| -> [f64; 6] { std::array::from_fn(|i| v[i] / div[i]) };

        // five-year starting ranges, as e0.mcmc.options.default() sets them
        let tri_ini_low = [10.0, 30.0, 0.1, 10.0];
        let tri_ini_up = [30.0, 50.0, 10.0, 30.0];
        let (k_ini_low5, k_ini_up5) = (3.0_f64, 5.0_f64);
        let z_ini_low5 = 0.0001_f64;
        let z_ini_up5 = uz5;
        // round(low + (up - low) / 2), as R's round() (half to even)
        let tri_c_mean: [f64; 4] = std::array::from_fn(|i| {
            r_round(tri_ini_low[i] + (tri_ini_up[i] - tri_ini_low[i]) / 2.0, 0)
        });
        let k_c_mean5 = r_round(k_ini_low5 + (k_ini_up5 - k_ini_low5) / 2.0, 0);
        let z_c_mean5 = r_round(z_ini_low5 + (z_ini_up5 - z_ini_low5) / 2.0, 2);

        Options {
            a: scale(a5),
            delta: scale(delta5),
            tau: scale(tau5),
            triangle: Block4 {
                ini: Default::default(),
                ini_low: tri_ini_low,
                ini_up: tri_ini_up,
                prior_low: [0.0; 4],
                prior_up: [100.0, 100.0, 50.0, 100.0],
                slice_width: [10.0; 4],
            },
            k: Scalar {
                ini: None,
                ini_low: k_ini_low5 / 5.0,
                ini_up: k_ini_up5 / 5.0,
                prior_low: 0.0,
                prior_up: 10.0 / 5.0,
                slice_width: f64::NAN, // k is updated by Metropolis-Hastings
            },
            z: Scalar {
                ini: None,
                ini_low: z_ini_low5,
                ini_up: z_ini_up5 / 5.0,
                prior_low: 0.0,
                prior_up: uz5 / 5.0,
                slice_width: 1.0,
            },
            lambda: Block4 {
                ini: Default::default(),
                ini_low: [0.01; 4],
                ini_up: [0.1; 4],
                prior_low: [0.0; 4],
                prior_up: [f64::INFINITY; 4],
                slice_width: [0.1; 4],
            },
            lambda_k: Scalar {
                ini: None,
                ini_low: 0.3,
                ini_up: 1.0,
                prior_low: 0.0,
                prior_up: f64::INFINITY,
                slice_width: f64::NAN, // lambda_k is updated by Metropolis-Hastings
            },
            lambda_z: Scalar {
                ini: None,
                ini_low: 1.0,
                ini_up: 40.0,
                prior_low: 0.0,
                prior_up: f64::INFINITY,
                slice_width: 10.0,
            },
            omega: Scalar {
                ini: None,
                ini_low: 0.1,
                ini_up: 5.0,
                prior_low: 0.0,
                prior_up: 10.0,
                slice_width: 1.0,
            },
            triangle_c: CountryBlock {
                ini_mean: tri_c_mean,
                ini_sd: [2.0; 4],
                prior_low: [0.0; 4],
                prior_up: [100.0, 100.0, 50.0, 100.0],
                slice_width: [10.0; 4],
            },
            k_c: CountryBlock {
                ini_mean: [k_c_mean5 / 5.0],
                ini_sd: [2.0 / 5.0],
                prior_low: [0.0],
                prior_up: [10.0 / 5.0],
                slice_width: [2.0],
            },
            z_c: CountryBlock {
                ini_mean: [z_c_mean5 / 5.0],
                ini_sd: [0.2 / 5.0],
                prior_low: [0.0],
                prior_up: [uz5 / 5.0],
                slice_width: [1.0],
            },
            nu: 4.0,
            dl_p1: 9.0,
            dl_p2: 9.0,
            sum_triangle_lim: [30.0, sa],
            outliers: [-5.0, 10.0 / 2.0],
            country_overwrites: Vec::new(),
        }
    }

    /// The country bounds of every parameter, in bayesLife's order (D1..D4, k, z), as
    /// `.do.country.specific.ini` sets them without `country.overwrites`.  bayesLife also uses
    /// these, not a country's own bounds, in the world parameters' conditionals and for the
    /// starting values of the populations that `run.e0.mcmc.extra` processes again.
    pub fn country_bounds(&self) -> CountryBounds {
        CountryBounds {
            low: [
                self.triangle_c.prior_low[0],
                self.triangle_c.prior_low[1],
                self.triangle_c.prior_low[2],
                self.triangle_c.prior_low[3],
                self.k_c.prior_low[0],
                self.z_c.prior_low[0],
            ],
            up: [
                self.triangle_c.prior_up[0],
                self.triangle_c.prior_up[1],
                self.triangle_c.prior_up[2],
                self.triangle_c.prior_up[3],
                self.k_c.prior_up[0],
                self.z_c.prior_up[0],
            ],
        }
    }

    /// Country `code`'s bounds: [`Options::country_bounds`] with every row of
    /// [`Options::country_overwrites`] for that country applied in order, a later row replacing
    /// an earlier one, as `.do.country.specific.ini` applies them.  Rows of other countries are
    /// ignored, as bayesLife ignores rows of countries that are not in the run.
    pub fn bounds_for(&self, code: i64) -> CountryBounds {
        let mut b = self.country_bounds();
        for ow in self.country_overwrites.iter().filter(|o| o.code == code) {
            ow.apply(&mut b);
        }
        b
    }

    /// The settings [`Options::set`] takes, named as bayesLife's `e0mcmc.options()` names them
    /// (nested names joined by dots) and in its order.  `set` also takes `k.c.ini.norm.mean`,
    /// `k.c.ini.norm.sd`, `z.c.ini.norm.mean` and `z.c.ini.norm.sd`, the two halves of
    /// `k.c.ini.norm` and `z.c.ini.norm`.
    ///
    /// bayesLife's other options are not sampler settings: `buffer.size` (how R stores draws),
    /// `auto.conf` (the convergence rule of `iter = "auto"`), `world.parameters` and
    /// `country.parameters` (the model's structure), `include.hiv.countries` (which countries
    /// WPP's tables include), and the R functions.  `country.overwrites` is
    /// [`Options::country_overwrites`].
    pub const NAMES: &'static [&'static str] = &[
        "a",
        "delta",
        "tau",
        "Triangle.ini.T1",
        "Triangle.ini.T2",
        "Triangle.ini.T3",
        "Triangle.ini.T4",
        "Triangle.ini.low",
        "Triangle.ini.up",
        "Triangle.prior.low",
        "Triangle.prior.up",
        "Triangle.slice.width",
        "k.ini",
        "k.ini.low",
        "k.ini.up",
        "k.prior.low",
        "k.prior.up",
        "z.ini",
        "z.ini.low",
        "z.ini.up",
        "z.prior.low",
        "z.prior.up",
        "z.slice.width",
        "lambda.ini.T1",
        "lambda.ini.T2",
        "lambda.ini.T3",
        "lambda.ini.T4",
        "lambda.ini.low",
        "lambda.ini.up",
        "lambda.slice.width",
        "lambda.k.ini",
        "lambda.k.ini.low",
        "lambda.k.ini.up",
        "lambda.z.ini",
        "lambda.z.ini.low",
        "lambda.z.ini.up",
        "lambda.z.slice.width",
        "omega.ini",
        "omega.ini.low",
        "omega.ini.up",
        "omega.slice.width",
        "Triangle.c.ini.norm.mean",
        "Triangle.c.ini.norm.sd",
        "Triangle.c.prior.low",
        "Triangle.c.prior.up",
        "Triangle.c.slice.width",
        "k.c.ini.norm",
        "k.c.prior.low",
        "k.c.prior.up",
        "k.c.slice.width",
        "z.c.ini.norm",
        "z.c.prior.low",
        "z.c.prior.up",
        "z.c.slice.width",
        "nu",
        "dl.p1",
        "dl.p2",
        "sumTriangle.lim",
        "outliers",
    ];

    /// The starting-value settings among [`Options::NAMES`]: any number of values, one per
    /// chain or one for every chain; none means bayesLife draws the value.
    pub const INI_NAMES: &'static [&'static str] = &[
        "Triangle.ini.T1",
        "Triangle.ini.T2",
        "Triangle.ini.T3",
        "Triangle.ini.T4",
        "k.ini",
        "z.ini",
        "lambda.ini.T1",
        "lambda.ini.T2",
        "lambda.ini.T3",
        "lambda.ini.T4",
        "lambda.k.ini",
        "lambda.z.ini",
        "omega.ini",
    ];

    /// Sets one setting by bayesLife's name, as `mcmc.options = list(...)` replaces one value of
    /// `e0mcmc.options()`.  A setting takes as many values as bayesLife's (6 for `a`, `delta` and
    /// `tau`, 4 for a block of D's or lambdas, 2 for `sumTriangle.lim`, `outliers` and
    /// `k.c.ini.norm` (mean, sd), 1 otherwise); a starting value takes one per chain or one for
    /// all, and no values remove it.  Infinite values are allowed (bounds); NaN is not.
    pub fn set(&mut self, name: &str, values: &[f64]) -> Result<(), OptionError> {
        if values.iter().any(|v| v.is_nan()) {
            return Err(OptionError::Missing(name.to_string()));
        }
        let length = |expected: usize| OptionError::Length {
            name: name.to_string(),
            expected,
            got: values.len(),
        };
        match self
            .field(name)
            .ok_or_else(|| OptionError::Unknown(name.to_string()))?
        {
            Field::Values(slot) => {
                if values.len() != slot.len() {
                    return Err(length(slot.len()));
                }
                slot.copy_from_slice(values);
            }
            Field::Pair(a, b) => {
                if values.len() != 2 {
                    return Err(length(2));
                }
                (*a, *b) = (values[0], values[1]);
            }
            Field::Ini(slot) => {
                *slot = (!values.is_empty()).then(|| values.to_vec());
            }
        }
        Ok(())
    }

    /// Sets several settings in turn (a run's settings file, or bayesLife's `meta$mcmc.options`
    /// flattened), stopping at the first that [`Options::set`] refuses.
    pub fn apply<'a, I>(&mut self, settings: I) -> Result<(), OptionError>
    where
        I: IntoIterator<Item = (&'a str, &'a [f64])>,
    {
        for (name, values) in settings {
            self.set(name, values)?;
        }
        Ok(())
    }

    /// The values of one setting by bayesLife's name (empty for a starting value that is not
    /// set); `None` for a name [`Options::set`] does not take.
    pub fn get(&self, name: &str) -> Option<Vec<f64>> {
        let mut copy = self.clone();
        let values = match copy.field(name)? {
            Field::Values(slot) => slot.to_vec(),
            Field::Pair(a, b) => vec![*a, *b],
            Field::Ini(slot) => slot.clone().unwrap_or_default(),
        };
        Some(values)
    }

    /// bayesLife's warnings for starting values whose length is neither 1 nor the number of
    /// chains (`.match.length.to.nr.chains`); the first value is then used for every chain.
    pub fn ini_warnings(&self, nr_chains: usize) -> Vec<String> {
        Self::INI_NAMES
            .iter()
            .filter_map(|name| {
                let v = self.get(name)?;
                (v.len() > 1 && v.len() < nr_chains).then(|| {
                    format!(
                        "{name} has the wrong length. Either 1 or {nr_chains} is allowed. \
                         Value set to {} for all chains.",
                        v[0]
                    )
                })
            })
            .collect()
    }

    fn field(&mut self, name: &str) -> Option<Field<'_>> {
        use Field::{Ini, Pair, Values};
        use std::slice::from_mut as one;
        Some(match name {
            "a" => Values(&mut self.a),
            "delta" => Values(&mut self.delta),
            "tau" => Values(&mut self.tau),
            "Triangle.ini.T1" => Ini(&mut self.triangle.ini[0]),
            "Triangle.ini.T2" => Ini(&mut self.triangle.ini[1]),
            "Triangle.ini.T3" => Ini(&mut self.triangle.ini[2]),
            "Triangle.ini.T4" => Ini(&mut self.triangle.ini[3]),
            "Triangle.ini.low" => Values(&mut self.triangle.ini_low),
            "Triangle.ini.up" => Values(&mut self.triangle.ini_up),
            "Triangle.prior.low" => Values(&mut self.triangle.prior_low),
            "Triangle.prior.up" => Values(&mut self.triangle.prior_up),
            "Triangle.slice.width" => Values(&mut self.triangle.slice_width),
            "k.ini" => Ini(&mut self.k.ini),
            "k.ini.low" => Values(one(&mut self.k.ini_low)),
            "k.ini.up" => Values(one(&mut self.k.ini_up)),
            "k.prior.low" => Values(one(&mut self.k.prior_low)),
            "k.prior.up" => Values(one(&mut self.k.prior_up)),
            "z.ini" => Ini(&mut self.z.ini),
            "z.ini.low" => Values(one(&mut self.z.ini_low)),
            "z.ini.up" => Values(one(&mut self.z.ini_up)),
            "z.prior.low" => Values(one(&mut self.z.prior_low)),
            "z.prior.up" => Values(one(&mut self.z.prior_up)),
            "z.slice.width" => Values(one(&mut self.z.slice_width)),
            "lambda.ini.T1" => Ini(&mut self.lambda.ini[0]),
            "lambda.ini.T2" => Ini(&mut self.lambda.ini[1]),
            "lambda.ini.T3" => Ini(&mut self.lambda.ini[2]),
            "lambda.ini.T4" => Ini(&mut self.lambda.ini[3]),
            "lambda.ini.low" => Values(&mut self.lambda.ini_low),
            "lambda.ini.up" => Values(&mut self.lambda.ini_up),
            "lambda.slice.width" => Values(&mut self.lambda.slice_width),
            "lambda.k.ini" => Ini(&mut self.lambda_k.ini),
            "lambda.k.ini.low" => Values(one(&mut self.lambda_k.ini_low)),
            "lambda.k.ini.up" => Values(one(&mut self.lambda_k.ini_up)),
            "lambda.z.ini" => Ini(&mut self.lambda_z.ini),
            "lambda.z.ini.low" => Values(one(&mut self.lambda_z.ini_low)),
            "lambda.z.ini.up" => Values(one(&mut self.lambda_z.ini_up)),
            "lambda.z.slice.width" => Values(one(&mut self.lambda_z.slice_width)),
            "omega.ini" => Ini(&mut self.omega.ini),
            "omega.ini.low" => Values(one(&mut self.omega.ini_low)),
            "omega.ini.up" => Values(one(&mut self.omega.ini_up)),
            // omega is a Gibbs step in bayesLife 5.3-1; its slice width is kept but not used
            "omega.slice.width" => Values(one(&mut self.omega.slice_width)),
            "Triangle.c.ini.norm.mean" => Values(&mut self.triangle_c.ini_mean),
            "Triangle.c.ini.norm.sd" => Values(&mut self.triangle_c.ini_sd),
            "Triangle.c.prior.low" => Values(&mut self.triangle_c.prior_low),
            "Triangle.c.prior.up" => Values(&mut self.triangle_c.prior_up),
            "Triangle.c.slice.width" => Values(&mut self.triangle_c.slice_width),
            // bayesLife reads k.c's and z.c's ini.norm by position: mean, then sd
            "k.c.ini.norm" => Pair(&mut self.k_c.ini_mean[0], &mut self.k_c.ini_sd[0]),
            "k.c.ini.norm.mean" => Values(&mut self.k_c.ini_mean),
            "k.c.ini.norm.sd" => Values(&mut self.k_c.ini_sd),
            "k.c.prior.low" => Values(&mut self.k_c.prior_low),
            "k.c.prior.up" => Values(&mut self.k_c.prior_up),
            "k.c.slice.width" => Values(&mut self.k_c.slice_width),
            "z.c.ini.norm" => Pair(&mut self.z_c.ini_mean[0], &mut self.z_c.ini_sd[0]),
            "z.c.ini.norm.mean" => Values(&mut self.z_c.ini_mean),
            "z.c.ini.norm.sd" => Values(&mut self.z_c.ini_sd),
            "z.c.prior.low" => Values(&mut self.z_c.prior_low),
            "z.c.prior.up" => Values(&mut self.z_c.prior_up),
            "z.c.slice.width" => Values(&mut self.z_c.slice_width),
            "nu" => Values(one(&mut self.nu)),
            "dl.p1" => Values(one(&mut self.dl_p1)),
            "dl.p2" => Values(one(&mut self.dl_p2)),
            "sumTriangle.lim" => Values(&mut self.sum_triangle_lim),
            "outliers" => Values(&mut self.outliers),
            _ => return None,
        })
    }
}

/// Where a setting lives in [`Options`].
enum Field<'a> {
    /// a fixed number of values
    Values(&'a mut [f64]),
    /// two values kept in two places (k.c's and z.c's `ini.norm`: mean, sd)
    Pair(&'a mut f64, &'a mut f64),
    /// starting values (none: drawn)
    Ini(&'a mut Option<Vec<f64>>),
}

/// The starting value of chain `chain` (0-based) of `nr_chains` from user-given values, as
/// bayesLife's `.match.length.to.nr.chains` picks it: the chain's own value when there are at
/// least as many values as chains, otherwise the first value (bayesLife warns when there are more
/// than one; see [`Options::ini_warnings`]).  `None` when no value is given.
pub fn ini_value(ini: &Option<Vec<f64>>, chain: usize, nr_chains: usize) -> Option<f64> {
    let v = ini.as_ref().filter(|v| !v.is_empty())?;
    Some(if v.len() >= nr_chains { v[chain] } else { v[0] })
}

/// A setting that [`Options::set`] or [`CountryOverwrite::from_r_columns`] refuses.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum OptionError {
    #[error(
        "unknown setting '{0}' (the 59 names lifex reads are listed in docs/formats.md, section 1.4)"
    )]
    Unknown(String),
    #[error("setting '{name}' takes {expected} value(s), not {got}")]
    Length {
        name: String,
        expected: usize,
        got: usize,
    },
    #[error("setting '{0}': a value is missing (NA or NaN)")]
    Missing(String),
    #[error(
        "unknown per-country bound '{0}' (bayesLife's names are Triangle_1.c.prior.low to \
         Triangle_4.c.prior.up, k.c.prior.low, k.c.prior.up, z.c.prior.low and z.c.prior.up)"
    )]
    UnknownBound(String),
}

/// One end of a bound.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Low,
    Up,
}

/// One country's bounds on (D1..D4, k, z) (bayesLife's `meta$country.bounds`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CountryBounds {
    pub low: [f64; 6],
    pub up: [f64; 6],
}

impl CountryBounds {
    /// bayesLife's name of a bound (`meta$country.bounds` and the columns of
    /// `country.overwrites`): `Triangle_1.c.prior.low` to `Triangle_4.c.prior.up`, then
    /// `k.c.prior.low`, `k.c.prior.up`, `z.c.prior.low`, `z.c.prior.up`.  `par` is 0-based
    /// (D1..D4, k, z).
    pub fn r_name(par: usize, side: Side) -> String {
        let end = match side {
            Side::Low => "low",
            Side::Up => "up",
        };
        match par {
            0..=3 => format!("Triangle_{}.c.prior.{end}", par + 1),
            4 => format!("k.c.prior.{end}"),
            5 => format!("z.c.prior.{end}"),
            _ => panic!("parameter index {par} is not 0 to 5"),
        }
    }

    /// The parameter (0-based) and side of a bound named as bayesLife names it.
    pub fn parse_r_name(name: &str) -> Option<(usize, Side)> {
        (0..6)
            .flat_map(|p| [(p, Side::Low), (p, Side::Up)])
            .find(|&(p, s)| Self::r_name(p, s) == name)
    }

    pub fn get(&self, par: usize, side: Side) -> f64 {
        match side {
            Side::Low => self.low[par],
            Side::Up => self.up[par],
        }
    }

    pub fn set(&mut self, par: usize, side: Side, value: f64) {
        match side {
            Side::Low => self.low[par] = value,
            Side::Up => self.up[par] = value,
        }
    }
}

/// One row of bayesLife's `country.overwrites`: bounds that replace the options' bounds for one
/// country.  `None` (R's `NA`) leaves a bound as it is.
#[derive(Clone, Debug, PartialEq)]
pub struct CountryOverwrite {
    pub code: i64,
    pub low: [Option<f64>; 6],
    pub up: [Option<f64>; 6],
}

impl CountryOverwrite {
    /// A row that changes nothing.
    pub fn new(code: i64) -> Self {
        CountryOverwrite {
            code,
            low: [None; 6],
            up: [None; 6],
        }
    }

    /// A row from bayesLife's column names and their values; NaN (R's `NA`) sets nothing and a
    /// `country_code` column is skipped.  bayesLife skips a column it does not know (its code
    /// means to warn, but calls `warnings()`, which does not); lifex refuses one, which is most
    /// likely a misspelt bound.
    pub fn from_r_columns<'a, I>(code: i64, columns: I) -> Result<Self, OptionError>
    where
        I: IntoIterator<Item = (&'a str, f64)>,
    {
        let mut row = CountryOverwrite::new(code);
        for (name, value) in columns {
            if name == "country_code" {
                continue;
            }
            let (par, side) = CountryBounds::parse_r_name(name)
                .ok_or_else(|| OptionError::UnknownBound(name.to_string()))?;
            let v = (!value.is_nan()).then_some(value);
            match side {
                Side::Low => row.low[par] = v,
                Side::Up => row.up[par] = v,
            }
        }
        Ok(row)
    }

    /// Replaces the bounds this row sets.
    pub fn apply(&self, bounds: &mut CountryBounds) {
        for p in 0..6 {
            if let Some(v) = self.low[p] {
                bounds.low[p] = v;
            }
            if let Some(v) = self.up[p] {
                bounds.up[p] = v;
            }
        }
    }
}

/// The overwrites of a run after `run.e0.mcmc.extra(country.overwrites = new)`, as
/// `e0.mcmc.meta.ini.extra` merges them: the existing rows of the countries that `new` does not
/// name, then the rows of `new` (`rbindlist(fill = TRUE)`, the missing columns `NA`).
pub fn merge_overwrites(
    existing: &[CountryOverwrite],
    new: &[CountryOverwrite],
) -> Vec<CountryOverwrite> {
    existing
        .iter()
        .filter(|e| !new.iter().any(|n| n.code == e.code))
        .chain(new)
        .cloned()
        .collect()
}

/// R's `round(x, digits)` for the small non-negative values used here (R 4's algorithm picks the
/// closer of the two candidates; ties go to even).
fn r_round(x: f64, digits: i32) -> f64 {
    if digits == 0 {
        return x.round_ties_even();
    }
    let p = 10f64.powi(digits);
    let lo = (x * p).floor() / p;
    let hi = (x * p).ceil() / p;
    let (dl, dh) = (x - lo, hi - x);
    if dl < dh {
        lo
    } else if dh < dl {
        hi
    } else if ((x * p).floor() as i64) % 2 == 0 {
        lo
    } else {
        hi
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_setting_reads_back_and_sets_without_change() {
        let base = Options::annual();
        for name in Options::NAMES {
            let v = base
                .get(name)
                .unwrap_or_else(|| panic!("{name} is not readable"));
            let mut o = base.clone();
            o.set(name, &v).unwrap();
            // Options hold NaN (k's and lambda_k's unused slice widths), so compare the printouts
            assert_eq!(format!("{o:?}"), format!("{base:?}"), "{name}");
        }
        // the halves of k.c.ini.norm
        let mut o = base.clone();
        o.set("k.c.ini.norm.sd", &[0.3]).unwrap();
        assert_eq!(
            o.get("k.c.ini.norm").unwrap(),
            vec![base.k_c.ini_mean[0], 0.3]
        );
    }

    #[test]
    fn a_setting_changes_only_its_own_value() {
        let mut o = Options::annual();
        o.set("Triangle.c.prior.up", &[90.0, 95.0, 45.0, 95.0])
            .unwrap();
        o.set("z.ini.up", &[0.12]).unwrap();
        let base = Options::annual();
        assert_eq!(o.triangle_c.prior_up, [90.0, 95.0, 45.0, 95.0]);
        // as in bayesLife, what was derived from z.ini.up is not recomputed
        assert_eq!(o.z_c.ini_mean, base.z_c.ini_mean);
        assert_eq!(o.triangle.prior_up, base.triangle.prior_up);
    }

    #[test]
    fn settings_are_checked() {
        let mut o = Options::annual();
        assert_eq!(
            o.set("Triangle.c.prior.lwo", &[0.0; 4]),
            Err(OptionError::Unknown("Triangle.c.prior.lwo".into()))
        );
        assert_eq!(
            o.set("a", &[1.0; 4]),
            Err(OptionError::Length {
                name: "a".into(),
                expected: 6,
                got: 4
            })
        );
        assert_eq!(
            o.set("k.c.ini.norm", &[0.8]),
            Err(OptionError::Length {
                name: "k.c.ini.norm".into(),
                expected: 2,
                got: 1
            })
        );
        assert_eq!(
            o.set("nu", &[f64::NAN]),
            Err(OptionError::Missing("nu".into()))
        );
        // not sampler settings
        for name in ["buffer.size", "auto.conf.iter", "country.overwrites"] {
            assert!(o.get(name).is_none() && o.set(name, &[1.0]).is_err());
        }
        // infinite bounds are allowed, and a starting value can be removed again
        o.set("Triangle.prior.up", &[f64::INFINITY; 4]).unwrap();
        o.set("k.ini", &[0.5, 0.6]).unwrap();
        o.set("k.ini", &[]).unwrap();
        assert_eq!(o.k.ini, None);
        assert!(o.apply([("nu", &[5.0][..]), ("dl.p1", &[8.0][..])]).is_ok());
        assert_eq!((o.nu, o.dl_p1), (5.0, 8.0));
    }

    #[test]
    fn starting_values_follow_match_length_to_nr_chains() {
        let v = |x: &[f64]| Some(x.to_vec());
        assert_eq!(ini_value(&None, 0, 3), None);
        assert_eq!(ini_value(&v(&[]), 0, 3), None);
        assert_eq!(ini_value(&v(&[5.0]), 2, 3), Some(5.0));
        assert_eq!(ini_value(&v(&[1.0, 2.0, 3.0]), 1, 3), Some(2.0));
        assert_eq!(ini_value(&v(&[1.0, 2.0, 3.0, 4.0]), 2, 3), Some(3.0));
        // the wrong length: the first value for every chain, with bayesLife's warning
        assert_eq!(ini_value(&v(&[1.0, 2.0]), 2, 3), Some(1.0));
        let mut o = Options::annual();
        o.set("lambda.ini.T3", &[1.0, 2.0]).unwrap();
        o.set("omega.ini", &[1.0, 2.0, 3.0]).unwrap();
        let w = o.ini_warnings(3);
        assert_eq!(w.len(), 1);
        assert!(
            w[0].starts_with("lambda.ini.T3 has the wrong length"),
            "{}",
            w[0]
        );
        assert!(o.ini_warnings(2).is_empty());
    }

    #[test]
    fn bound_names_are_bayeslifes() {
        assert_eq!(
            CountryBounds::r_name(0, Side::Low),
            "Triangle_1.c.prior.low"
        );
        assert_eq!(CountryBounds::r_name(3, Side::Up), "Triangle_4.c.prior.up");
        assert_eq!(CountryBounds::r_name(4, Side::Up), "k.c.prior.up");
        assert_eq!(CountryBounds::r_name(5, Side::Low), "z.c.prior.low");
        for par in 0..6 {
            for side in [Side::Low, Side::Up] {
                let n = CountryBounds::r_name(par, side);
                assert_eq!(CountryBounds::parse_r_name(&n), Some((par, side)));
            }
        }
        assert_eq!(CountryBounds::parse_r_name("Triangle_5.c.prior.low"), None);
        assert_eq!(CountryBounds::parse_r_name("k.prior.up"), None);
    }

    #[test]
    fn overwrites_apply_in_order_to_their_country() {
        let row = |code, cols: &[(&str, f64)]| {
            CountryOverwrite::from_r_columns(code, cols.iter().copied()).unwrap()
        };
        let mut o = Options::annual();
        o.country_overwrites = vec![
            row(
                7,
                &[
                    ("country_code", 7.0),
                    ("Triangle_1.c.prior.low", 5.0),
                    ("k.c.prior.up", 1.2),
                ],
            ),
            row(8, &[("Triangle_1.c.prior.low", 50.0)]),
            // NA sets nothing; the later row replaces the earlier one
            row(
                7,
                &[("Triangle_1.c.prior.low", f64::NAN), ("k.c.prior.up", 1.1)],
            ),
        ];
        let b = o.bounds_for(7);
        let d = o.country_bounds();
        assert_eq!((b.low[0], b.up[4]), (5.0, 1.1));
        assert_eq!(b.low[1..], d.low[1..]);
        assert_eq!(o.bounds_for(9), d);
        assert_eq!(
            CountryOverwrite::from_r_columns(1, [("k.c.prior.upp", 1.0)]),
            Err(OptionError::UnknownBound("k.c.prior.upp".into()))
        );
    }

    #[test]
    fn overwrites_merge_as_run_e0_mcmc_extra_merges_them() {
        let row = |code, up: f64| {
            let mut r = CountryOverwrite::new(code);
            r.up[4] = Some(up);
            r
        };
        let existing = [row(1, 1.0), row(2, 1.0), row(3, 1.0)];
        let new = [row(3, 0.5), row(4, 0.5)];
        let merged = merge_overwrites(&existing, &new);
        let got: Vec<(i64, f64)> = merged.iter().map(|r| (r.code, r.up[4].unwrap())).collect();
        assert_eq!(got, [(1, 1.0), (2, 1.0), (3, 0.5), (4, 0.5)]);
    }
}
