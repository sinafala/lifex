//! Normal and gamma distribution functions, ported from R 4.5.3's `nmath` library
//! (`src/nmath/pnorm.c`, `dnorm.c`, `dgamma.c`; R Core Team, GPL >= 2).
//!
//! bayesLife evaluates its densities with R's `dnorm`, `pnorm` and `dgamma`; following R's
//! algorithms keeps lifex's deterministic results equal to R's to rounding.  Only the cases that
//! bayesLife uses are ported: densities on the natural scale, the lower tail of `pnorm`.
//!
//! The constants are copied digit for digit from R's sources, which is why they carry more
//! digits than a double holds.
#![allow(clippy::excessive_precision)]

use std::f64::consts::LN_2;

/// 1 / sqrt(2 pi)
pub const M_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934;
/// log(sqrt(2 pi))
pub const M_LN_SQRT_2PI: f64 = 0.918_938_533_204_672_741_780_329_736_406;
/// sqrt(32)
const M_SQRT_32: f64 = 5.656_854_249_492_380_195_206_754_896_838;

/// R's `dnorm(x, mu, sigma)` (`dnorm4` with `give_log = 0`).
///
/// For |x - mu| / sigma >= 5 it splits the standardised value as R does, so that the result keeps
/// full accuracy in the tails (R's PR#15620).
pub fn dnorm(x: f64, mu: f64, sigma: f64) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if !sigma.is_finite() {
        return 0.0;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN;
    }
    if sigma == 0.0 {
        return if x == mu { f64::INFINITY } else { 0.0 };
    }
    let z = (x - mu) / sigma;
    if !z.is_finite() {
        return 0.0;
    }
    let z = z.abs();
    if z >= 2.0 * f64::MAX.sqrt() {
        return 0.0;
    }
    if z < 5.0 {
        return M_1_SQRT_2PI * (-0.5 * z * z).exp() / sigma;
    }
    // DBL_MIN_EXP + 1 - DBL_MANT_DIG = -1021 + 1 - 53
    if z > (-2.0 * LN_2 * (-1073.0_f64)).sqrt() {
        return 0.0;
    }
    let z1 = (z * 65536.0).round_ties_even() / 65536.0;
    let z2 = z - z1;
    M_1_SQRT_2PI / sigma * ((-0.5 * z1 * z1).exp() * ((-0.5 * z2 - z1) * z2).exp())
}

/// R's `dnorm(x, mu, sigma, log = TRUE)`.
pub fn dnorm_log(x: f64, mu: f64, sigma: f64) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if sigma < 0.0 {
        return f64::NAN;
    }
    if !sigma.is_finite() {
        return f64::NEG_INFINITY;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN;
    }
    if sigma == 0.0 {
        return if x == mu {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        };
    }
    let z = (x - mu) / sigma;
    if !z.is_finite() {
        return f64::NEG_INFINITY;
    }
    let z = z.abs();
    if z >= 2.0 * f64::MAX.sqrt() {
        return f64::NEG_INFINITY;
    }
    -(M_LN_SQRT_2PI + 0.5 * z * z + sigma.ln())
}

/// R's `pnorm(x, mu, sigma)`: the lower tail, not on the log scale (`pnorm5`).
pub fn pnorm(x: f64, mu: f64, sigma: f64) -> f64 {
    if x.is_nan() || mu.is_nan() || sigma.is_nan() {
        return x + mu + sigma;
    }
    if !x.is_finite() && mu == x {
        return f64::NAN;
    }
    if sigma <= 0.0 {
        if sigma < 0.0 {
            return f64::NAN;
        }
        return if x < mu { 0.0 } else { 1.0 };
    }
    let p = (x - mu) / sigma;
    if !p.is_finite() {
        return if x < mu { 0.0 } else { 1.0 };
    }
    pnorm_lower(p)
}

/// The lower tail of the standard normal: R's `pnorm_both(x, &cum, &ccum, 0, 0)`, which uses
/// Cody's (1969, 1993) rational Chebyshev approximations.
fn pnorm_lower(x: f64) -> f64 {
    const A: [f64; 5] = [
        2.235_252_035_460_683_928_7,
        161.028_231_068_555_878_81,
        1_067.689_485_460_370_958_2,
        18_154.981_253_343_561_249,
        0.065_682_337_918_207_449_113,
    ];
    const B: [f64; 4] = [
        47.202_581_904_688_241_87,
        976.098_551_737_776_693_22,
        10_260.932_208_618_978_205,
        45_507.789_335_026_729_956,
    ];
    const C: [f64; 9] = [
        0.398_941_512_088_134_667_64,
        8.883_149_794_388_375_941_2,
        93.506_656_132_177_855_979,
        597.270_276_394_800_262_26,
        2_494.537_585_290_372_671_1,
        6_848.190_450_536_282_332_6,
        11_602.651_437_647_350_124,
        9_842.714_838_383_978_021_8,
        1.076_557_677_372_019_231_7e-8,
    ];
    const D: [f64; 8] = [
        22.266_688_044_328_115_691,
        235.387_901_782_624_998_61,
        1_519.377_599_407_554_805,
        6_485.558_298_266_760_755,
        18_615.571_640_885_098_091,
        34_900.952_721_145_977_266,
        38_912.003_286_093_271_411,
        19_685.429_676_859_990_727,
    ];
    const P: [f64; 6] = [
        0.215_898_534_057_956_99,
        0.127_401_161_160_247_363_9,
        0.022_235_277_870_649_807,
        0.001_421_619_193_227_893_466,
        2.911_287_495_116_879_2e-5,
        0.023_073_441_764_940_173_03,
    ];
    const Q: [f64; 5] = [
        1.284_260_096_144_911_21,
        0.468_238_212_480_865_118,
        0.065_988_137_868_928_551_5,
        0.003_782_396_332_027_582_44,
        7.297_515_550_839_662_05e-5,
    ];

    if x.is_nan() {
        return x;
    }
    let eps = f64::EPSILON * 0.5;
    let y = x.abs();
    // the tail on the side of x, as R's do_del() computes it
    let do_del = |xx: f64, temp: f64| -> f64 {
        let xsq = (xx * 16.0).trunc() / 16.0;
        let del = (xx - xsq) * (xx + xsq);
        (-xsq * (xsq * 0.5)).exp() * (-(del * 0.5)).exp() * temp
    };
    if y <= 0.674_489_75 {
        let (xnum, xden) = if y > eps {
            let xsq = x * x;
            let mut xnum = A[4] * xsq;
            let mut xden = xsq;
            for i in 0..3 {
                xnum = (xnum + A[i]) * xsq;
                xden = (xden + B[i]) * xsq;
            }
            (xnum, xden)
        } else {
            (0.0, 0.0)
        };
        let temp = x * (xnum + A[3]) / (xden + B[3]);
        0.5 + temp
    } else if y <= M_SQRT_32 {
        let mut xnum = C[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        let temp = (xnum + C[7]) / (xden + D[7]);
        let cum = do_del(y, temp);
        // swap_tail: for x > 0 the lower tail is the complement
        if x > 0.0 { 1.0 - cum } else { cum }
    } else if -38.4674 < x && x < 8.2924 {
        let xsq = 1.0 / (x * x);
        let mut xnum = P[5] * xsq;
        let mut xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        let mut temp = xsq * (xnum + P[4]) / (xden + Q[4]);
        temp = (M_1_SQRT_2PI - temp) / y;
        let cum = do_del(x, temp);
        if x > 0.0 { 1.0 - cum } else { cum }
    } else if x > 0.0 {
        1.0
    } else {
        0.0
    }
}

/// log Gamma(a) for a > 0 (Lanczos approximation, g = 7, n = 9), exact at a = 1 and a = 2.
///
/// R computes `dgamma` through `dpois_raw()`; for the shapes bayesLife uses (nu / 2 = 2) the log
/// Gamma term is exactly zero, so this approximation only enters other shapes, to about 1e-15.
pub fn ln_gamma(a: f64) -> f64 {
    if a == 1.0 || a == 2.0 {
        return 0.0;
    }
    const G: f64 = 7.0;
    const COEF: [f64; 9] = [
        0.999_999_999_999_809_93,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_13,
        -176.615_029_162_140_59,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_571_6e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if a < 0.5 {
        // reflection
        let pi = std::f64::consts::PI;
        return (pi / (pi * a).sin()).ln() - ln_gamma(1.0 - a);
    }
    let x = a - 1.0;
    let mut s = COEF[0];
    for (i, c) in COEF.iter().enumerate().skip(1) {
        s += c / (x + i as f64);
    }
    let t = x + G + 0.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + s.ln()
}

/// R's `dgamma(x, shape, rate = rate)`, not on the log scale.
///
/// R passes `scale = 1 / rate` to C and computes `dpois_raw(shape - 1, x / scale) / scale`; this
/// follows the same scaling and evaluates the Poisson term on the log scale.  It underflows to 0
/// where R's does (to within rounding at the boundary).
pub fn dgamma(x: f64, shape: f64, rate: f64) -> f64 {
    let scale = 1.0 / rate;
    if x.is_nan() || shape.is_nan() || scale.is_nan() {
        return x + shape + scale;
    }
    if shape < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    if x < 0.0 {
        return 0.0;
    }
    if shape == 0.0 {
        return if x == 0.0 { f64::INFINITY } else { 0.0 };
    }
    if x == 0.0 {
        if shape < 1.0 {
            return f64::INFINITY;
        }
        if shape > 1.0 {
            return 0.0;
        }
        return 1.0 / scale;
    }
    let lam = x / scale;
    if shape < 1.0 {
        let pr = poisson_raw(shape, lam);
        return pr * shape / x;
    }
    poisson_raw(shape - 1.0, lam) / scale
}

/// lam^k exp(-lam) / Gamma(k + 1), for real k >= 0 (R's `dpois_raw`, natural scale).
fn poisson_raw(k: f64, lam: f64) -> f64 {
    if lam == 0.0 {
        return if k == 0.0 { 1.0 } else { 0.0 };
    }
    if !lam.is_finite() || k < 0.0 {
        return 0.0;
    }
    if k == 0.0 {
        return (-lam).exp();
    }
    (k * lam.ln() - lam - ln_gamma(k + 1.0)).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ln_gamma_known_values() {
        assert_eq!(ln_gamma(1.0), 0.0);
        assert_eq!(ln_gamma(2.0), 0.0);
        let half = 0.5 * std::f64::consts::PI.ln();
        assert!((ln_gamma(0.5) - half).abs() < 1e-14);
        // log(10!) = log Gamma(11)
        assert!((ln_gamma(11.0) - 3_628_800.0_f64.ln()).abs() < 1e-12);
    }

    #[test]
    fn pnorm_symmetry_and_centre() {
        assert_eq!(pnorm(0.0, 0.0, 1.0), 0.5);
        for &x in &[0.3, 1.0, 2.0, 4.0, 6.0, 9.0] {
            let s = pnorm(x, 0.0, 1.0) + pnorm(-x, 0.0, 1.0);
            assert!((s - 1.0).abs() < 1e-15, "x = {x}: {s}");
        }
    }
}
