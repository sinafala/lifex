//! The annual model's priors, bounds and sampler settings: bayesLife 5.3-1's
//! `e0mcmc1y.options()` defaults (`e0.mcmc1y.options.default()`), which are the five-year
//! defaults with prior option B of `DLpriors` and k and z rescaled to single years.
//!
//! Each value is written with the arithmetic bayesLife uses to derive it, so that it is the same
//! double; a test compares every value with R's.

/// Settings of a block of four parameters (D1..D4 or their precisions).
#[derive(Clone, Debug, PartialEq)]
pub struct Block4 {
    pub ini_low: [f64; 4],
    pub ini_up: [f64; 4],
    pub prior_low: [f64; 4],
    pub prior_up: [f64; 4],
    pub slice_width: [f64; 4],
}

/// Settings of a scalar world parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct Scalar {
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
                ini_low: tri_ini_low,
                ini_up: tri_ini_up,
                prior_low: [0.0; 4],
                prior_up: [100.0, 100.0, 50.0, 100.0],
                slice_width: [10.0; 4],
            },
            k: Scalar {
                ini_low: k_ini_low5 / 5.0,
                ini_up: k_ini_up5 / 5.0,
                prior_low: 0.0,
                prior_up: 10.0 / 5.0,
                slice_width: f64::NAN, // k is updated by Metropolis-Hastings
            },
            z: Scalar {
                ini_low: z_ini_low5,
                ini_up: z_ini_up5 / 5.0,
                prior_low: 0.0,
                prior_up: uz5 / 5.0,
                slice_width: 1.0,
            },
            lambda: Block4 {
                ini_low: [0.01; 4],
                ini_up: [0.1; 4],
                prior_low: [0.0; 4],
                prior_up: [f64::INFINITY; 4],
                slice_width: [0.1; 4],
            },
            lambda_k: Scalar {
                ini_low: 0.3,
                ini_up: 1.0,
                prior_low: 0.0,
                prior_up: f64::INFINITY,
                slice_width: f64::NAN, // lambda_k is updated by Metropolis-Hastings
            },
            lambda_z: Scalar {
                ini_low: 1.0,
                ini_up: 40.0,
                prior_low: 0.0,
                prior_up: f64::INFINITY,
                slice_width: 10.0,
            },
            omega: Scalar {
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
        }
    }

    /// The country bounds of every parameter, in bayesLife's order (D1..D4, k, z), as
    /// `.do.country.specific.ini` sets them without `country.overwrites`.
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
}

/// One country's bounds on (D1..D4, k, z) (bayesLife's `meta$country.bounds`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CountryBounds {
    pub low: [f64; 6],
    pub up: [f64; 6],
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
