//! R's random number generators, for the replay mode (scoping plan, section 6.4): with R's
//! default kinds (`RNGkind("Mersenne-Twister", "Inversion")`), the same seed gives the same
//! uniform, normal, exponential and gamma draws as R, so that one chain run sequentially in R
//! (`run.e0.mcmc(parallel = FALSE)`) and in lifex can be compared draw by draw.
//!
//! Ported from R 4.5.3 (R Core Team, GPL >= 2): `src/main/RNG.c` (`set.seed`'s scrambling,
//! `MT_genrand`, `fixup`), `src/nmath/snorm.c` (`norm_rand`, inversion), `qnorm.c` (AS 241),
//! `sexp.c` (`exp_rand`, Ahrens and Dieter 1972) and `rgamma.c` (Ahrens and Dieter 1974/1982:
//! GD for shape >= 1, GS below).
#![allow(clippy::excessive_precision, clippy::approx_constant)]

const N: usize = 624;
const M: usize = 397;
const MATRIX_A: u32 = 0x9908_b0df;
const UPPER_MASK: u32 = 0x8000_0000;
const LOWER_MASK: u32 = 0x7fff_ffff;
/// 1 / (2^32 - 1)
const I2_32M1: f64 = 2.328306437080797e-10;

/// R's Mersenne-Twister stream with its derived draws.
#[derive(Clone)]
pub struct RRng {
    mt: [u32; N],
    mti: usize,
    // rgamma's cached constants (R keeps them in static variables; they depend only on the shape)
    aa: f64,
    aaa: f64,
    s: f64,
    s2: f64,
    d: f64,
    q0: f64,
    b: f64,
    si: f64,
    c: f64,
}

/// R's code of its default kinds in `.Random.seed[1]`: Mersenne-Twister (3), Inversion (4 x 100)
/// and `sample.kind = "Rejection"` (1 x 10,000).
pub const R_DEFAULT_KINDS: i32 = 10403;

/// A `.Random.seed` that [`RRng::from_r_seed`] cannot use.
#[derive(Debug, thiserror::Error, Clone, PartialEq, Eq)]
pub enum RSeedError {
    #[error(".Random.seed has {0} values; R's Mersenne-Twister has 626")]
    Length(usize),
    #[error(
        "the random-number kinds are not R's defaults (.Random.seed[1] is {0}, not 10403: \
         Mersenne-Twister, Inversion, Rejection)"
    )]
    Kinds(i32),
    #[error("the Mersenne-Twister state in .Random.seed has not been seeded")]
    Unseeded,
}

impl RRng {
    /// The generator in the state R keeps in `.Random.seed` (626 integers: the kinds, the
    /// position in the state, then the 624 words), so that lifex draws exactly what R would draw
    /// next.  As R's `FixupSeeds` does, a position of 0 or below is read as 624 (a new block),
    /// and a state of zeros is refused.
    pub fn from_r_seed(seed: &[i32]) -> Result<Self, RSeedError> {
        if seed.len() != N + 2 {
            return Err(RSeedError::Length(seed.len()));
        }
        if seed[0] != R_DEFAULT_KINDS {
            return Err(RSeedError::Kinds(seed[0]));
        }
        let mut mti = seed[1];
        if mti == (N + 1) as i32 || seed[2..].iter().all(|&w| w == 0) {
            return Err(RSeedError::Unseeded);
        }
        if mti <= 0 || mti > N as i32 {
            mti = N as i32;
        }
        let mut rng = RRng::set_seed(0);
        for (m, &w) in rng.mt.iter_mut().zip(&seed[2..]) {
            *m = w as u32;
        }
        rng.mti = mti as usize;
        Ok(rng)
    }

    /// The generator's state as R's `.Random.seed` (see [`RRng::from_r_seed`]).
    pub fn to_r_seed(&self) -> Vec<i32> {
        let mut out = Vec::with_capacity(N + 2);
        out.push(R_DEFAULT_KINDS);
        out.push(self.mti as i32);
        out.extend(self.mt.iter().map(|&w| w as i32));
        out
    }

    /// `set.seed(seed)` with R's default kinds.
    pub fn set_seed(seed: i32) -> Self {
        let mut s = seed as u32;
        // initial scrambling
        for _ in 0..50 {
            s = s.wrapping_mul(69069).wrapping_add(1);
        }
        // i_seed[0] (the position, later reset to 624) and then the 624 words of the state
        let mut seeds = [0u32; N + 1];
        for v in seeds.iter_mut() {
            s = s.wrapping_mul(69069).wrapping_add(1);
            *v = s;
        }
        let mut mt = [0u32; N];
        mt.copy_from_slice(&seeds[1..]);
        RRng {
            mt,
            mti: N, // FixupSeeds(initial = 1) sets the position to 624
            aa: 0.0,
            aaa: 0.0,
            s: 0.0,
            s2: 0.0,
            d: 0.0,
            q0: 0.0,
            b: 0.0,
            si: 0.0,
            c: 0.0,
        }
    }

    fn mt_genrand(&mut self) -> f64 {
        const MAG01: [u32; 2] = [0, MATRIX_A];
        if self.mti >= N {
            let mt = &mut self.mt;
            let mut kk = 0;
            while kk < N - M {
                let y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
                kk += 1;
            }
            while kk < N - 1 {
                let y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
                kk += 1;
            }
            let y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        (y as f64) * 2.3283064365386963e-10
    }

    /// `unif_rand()`: in (0, 1), never 0 or 1 (R's `fixup`).
    pub fn unif_rand(&mut self) -> f64 {
        let x = self.mt_genrand();
        if x <= 0.0 {
            return 0.5 * I2_32M1;
        }
        if 1.0 - x <= 0.0 {
            return 1.0 - 0.5 * I2_32M1;
        }
        x
    }

    /// `R_unif_index(dn)` with R's default `sample.kind = "Rejection"`: an integer in 0..dn by
    /// rejection from the integers below the next power of two, built 16 bits at a time.
    pub fn r_unif_index(&mut self, dn: f64) -> f64 {
        if dn <= 0.0 {
            return 0.0;
        }
        let bits = dn.log2().ceil() as i32;
        loop {
            let mut v: i64 = 0;
            let mut n = 0;
            while n <= bits {
                let v1 = (self.unif_rand() * 65536.0).floor() as i64;
                v = 65536 * v + v1;
                n += 16;
            }
            let dv = (v & ((1i64 << bits) - 1)) as f64;
            if dn > dv {
                return dv;
            }
        }
    }

    /// `norm_rand()` by inversion, from two uniforms.
    pub fn norm_rand(&mut self) -> f64 {
        const BIG: f64 = 134_217_728.0; // 2^27
        let u1 = self.unif_rand();
        let u1 = ((BIG * u1) as i32) as f64 + self.unif_rand();
        qnorm_std(u1 / BIG)
    }

    /// `exp_rand()`: Ahrens and Dieter's (1972) algorithm SA.
    pub fn exp_rand(&mut self) -> f64 {
        const Q: [f64; 16] = [
            0.6931471805599453,
            0.9333736875190459,
            0.9888777961838675,
            0.9984959252914960,
            0.9998292811061389,
            0.9999833164100727,
            0.9999985691438767,
            0.9999998906925558,
            0.9999999924734159,
            0.9999999995283275,
            0.9999999999728814,
            0.9999999999985598,
            0.9999999999999289,
            0.9999999999999968,
            0.9999999999999999,
            1.0000000000000000,
        ];
        let mut a = 0.0;
        let mut u = self.unif_rand();
        while u <= 0.0 || u >= 1.0 {
            u = self.unif_rand();
        }
        loop {
            u += u;
            if u > 1.0 {
                break;
            }
            a += Q[0];
        }
        u -= 1.0;
        if u <= Q[0] {
            return a + u;
        }
        let mut i = 0;
        let mut ustar = self.unif_rand();
        let mut umin = ustar;
        loop {
            ustar = self.unif_rand();
            if umin > ustar {
                umin = ustar;
            }
            i += 1;
            if u <= Q[i] {
                break;
            }
        }
        // a + umin * q[0], contracted
        umin.mul_add(Q[0], a)
    }

    /// `rgamma(a, scale)` in C (R's `rgamma(1, shape = a, scale = scale)`), with the fused
    /// multiply-adds of R's build on Apple Silicon.
    pub fn rgamma(&mut self, a: f64, scale: f64) -> f64 {
        const SQRT32: f64 = 5.656854;
        const EXP_M1: f64 = 0.36787944117144232159;
        const Q1: f64 = 0.04166669;
        const Q2: f64 = 0.02083148;
        const Q3: f64 = 0.00801191;
        const Q4: f64 = 0.00144121;
        const Q5: f64 = -7.388e-5;
        const Q6: f64 = 2.4511e-4;
        const Q7: f64 = 2.424e-4;
        const A1: f64 = 0.3333333;
        const A2: f64 = -0.250003;
        const A3: f64 = 0.2000062;
        const A4: f64 = -0.1662921;
        const A5: f64 = 0.1423657;
        const A6: f64 = -0.1367177;
        const A7: f64 = 0.1233795;

        if a.is_nan() || scale.is_nan() {
            return f64::NAN;
        }
        if a <= 0.0 || scale <= 0.0 {
            if scale == 0.0 || a == 0.0 {
                return 0.0;
            }
            return f64::NAN;
        }
        if !a.is_finite() || !scale.is_finite() {
            return f64::INFINITY;
        }
        if a < 1.0 {
            // GS algorithm
            let e = EXP_M1.mul_add(a, 1.0);
            let x;
            loop {
                let p = e * self.unif_rand();
                if p >= 1.0 {
                    let xx = -((e - p) / a).ln();
                    if self.exp_rand() >= (1.0 - a) * xx.ln() {
                        x = xx;
                        break;
                    }
                } else {
                    let xx = (p.ln() / a).exp();
                    if self.exp_rand() >= xx {
                        x = xx;
                        break;
                    }
                }
            }
            return scale * x;
        }
        // GD algorithm
        if a != self.aa {
            self.aa = a;
            self.s2 = a - 0.5;
            self.s = self.s2.sqrt();
            self.d = (-self.s).mul_add(12.0, SQRT32);
        }
        let (s, s2, d) = (self.s, self.s2, self.d);
        let mut t = self.norm_rand();
        let mut x = s + 0.5 * t;
        let ret_val = x * x;
        if t >= 0.0 {
            return scale * ret_val;
        }
        let mut u = self.unif_rand();
        if d * u <= t * t * t {
            return scale * ret_val;
        }
        if a != self.aaa {
            self.aaa = a;
            let r = 1.0 / a;
            self.q0 = horner_fma(r, &[Q7, Q6, Q5, Q4, Q3, Q2, Q1]) * r;
            if a <= 3.686 {
                self.b = 0.178f64.mul_add(s2, 0.463 + s);
                self.si = 1.235;
                self.c = 0.16f64.mul_add(s, 0.195 / s - 0.079);
            } else if a <= 13.022 {
                self.b = 0.0076f64.mul_add(s2, 1.654);
                self.si = 1.68 / s + 0.275;
                self.c = 0.062 / s + 0.024;
            } else {
                self.b = 1.77;
                self.si = 0.75;
                self.c = 0.1515 / s;
            }
        }
        let (q0, b, si, c) = (self.q0, self.b, self.si, self.c);
        let quotient = |t: f64| -> f64 {
            let v = t / (s + s);
            if v.abs() <= 0.25 {
                (0.5 * t * t * horner_fma(v, &[A7, A6, A5, A4, A3, A2, A1])).mul_add(v, q0)
            } else {
                let a = (-s).mul_add(t, q0);
                let b = (0.25 * t).mul_add(t, a);
                (s2 + s2).mul_add((1.0 + v).ln(), b)
            }
        };
        if x > 0.0 {
            let q = quotient(t);
            if (1.0 - u).ln() <= q {
                return scale * ret_val;
            }
        }
        loop {
            let e = self.exp_rand();
            u = self.unif_rand();
            u = u + u - 1.0;
            t = if u < 0.0 {
                (-si).mul_add(e, b)
            } else {
                si.mul_add(e, b)
            };
            if t >= -0.71874483771719 {
                let q = quotient(t);
                if q > 0.0 {
                    let w = q.exp_m1();
                    if c * u.abs() <= w * (-(0.5 * t)).mul_add(t, e).exp() {
                        break;
                    }
                }
            }
        }
        x = s + 0.5 * t;
        scale * x * x
    }
}

/// `c0 + c1 r + c2 r^2 + ...` evaluated as R's compiled C evaluates `((c_n r + c_{n-1}) r + ...)`:
/// clang contracts each `x * r + c` into one fused multiply-add on Apple Silicon, so the replay
/// does the same (`coef` from the highest power down).
#[inline]
fn horner_fma(r: f64, coef: &[f64]) -> f64 {
    let mut v = coef[0];
    for &c in &coef[1..] {
        v = v.mul_add(r, c);
    }
    v
}

/// R's `qnorm(p, 0, 1)` (lower tail, not on the log scale): Wichura's AS 241, with the fused
/// multiply-adds of R's build on Apple Silicon.
pub fn qnorm_std(p: f64) -> f64 {
    if p.is_nan() {
        return p;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    let q = p - 0.5;
    let mut val;
    if q.abs() <= 0.425 {
        // .180625 - q * q, contracted
        let r = (-q).mul_add(q, 0.180625);
        let num = horner_fma(
            r,
            &[
                2509.0809287301226727,
                33430.575583588128105,
                67265.770927008700853,
                45921.953931549871457,
                13731.693765509461125,
                1971.5909503065514427,
                133.14166789178437745,
                3.387132872796366608,
            ],
        );
        let den = horner_fma(
            r,
            &[
                5226.495278852854561,
                28729.085735721942674,
                39307.89580009271061,
                21213.794301586595867,
                5394.1960214247511077,
                687.1870074920579083,
                42.313330701600911252,
                1.0,
            ],
        );
        return q * num / den;
    }
    // r = sqrt(-log(min(p, 1 - p))); R computes 1 - p as 0.5 - p + 0.5
    let lp = if q > 0.0 {
        (0.5 - p + 0.5).ln()
    } else {
        p.ln()
    };
    let mut r = (-lp).sqrt();
    if r <= 5.0 {
        r += -1.6;
        let num = horner_fma(
            r,
            &[
                7.7454501427834140764e-4,
                0.0227238449892691845833,
                0.24178072517745061177,
                1.27045825245236838258,
                3.64784832476320460504,
                5.7694972214606914055,
                4.6303378461565452959,
                1.42343711074968357734,
            ],
        );
        let den = horner_fma(
            r,
            &[
                1.05075007164441684324e-9,
                5.475938084995344946e-4,
                0.0151986665636164571966,
                0.14810397642748007459,
                0.68976733498510000455,
                1.6763848301838038494,
                2.05319162663775882187,
                1.0,
            ],
        );
        val = num / den;
    } else if r <= 27.0 {
        r += -5.0;
        let num = horner_fma(
            r,
            &[
                2.01033439929228813265e-7,
                2.71155556874348757815e-5,
                0.0012426609473880784386,
                0.026532189526576123093,
                0.29656057182850489123,
                1.7848265399172913358,
                5.4637849111641143699,
                6.6579046435011037772,
            ],
        );
        let den = horner_fma(
            r,
            &[
                2.04426310338993978564e-15,
                1.4215117583164458887e-7,
                1.8463183175100546818e-5,
                7.868691311456132591e-4,
                0.0148753612908506148525,
                0.13692988092273580531,
                0.59983220655588793769,
                1.0,
            ],
        );
        val = num / den;
    } else {
        // not reached by norm_rand (p >= about 1e-18 there); R's asymptotic expansion
        let two_pi = 2.0 * std::f64::consts::PI;
        if r >= 6.4e8 {
            val = r * std::f64::consts::SQRT_2;
        } else {
            let s2 = -(lp * 2.0);
            let mut x2 = s2 - (two_pi * s2).ln();
            if r < 36000.0 {
                x2 = s2 - (two_pi * x2).ln() - 2.0 / (2.0 + x2);
                if r < 840.0 {
                    x2 = s2 - (two_pi * x2).ln()
                        + 2.0 * (-(1.0 - 1.0 / (4.0 + x2)) / (2.0 + x2)).ln_1p();
                    if r < 109.0 {
                        x2 = s2 - (two_pi * x2).ln()
                            + 2.0
                                * (-(1.0 - (1.0 - 5.0 / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2))
                                    .ln_1p();
                        if r < 55.0 {
                            x2 = s2 - (two_pi * x2).ln()
                                + 2.0
                                    * (-(1.0
                                        - (1.0 - (5.0 - 9.0 / (8.0 + x2)) / (6.0 + x2))
                                            / (4.0 + x2))
                                        / (2.0 + x2))
                                        .ln_1p();
                        }
                    }
                }
            }
            val = x2.sqrt();
        }
    }
    if q < 0.0 {
        val = -val;
    }
    val
}
