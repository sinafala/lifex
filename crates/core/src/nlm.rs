//! R's `nlm` (R 4.5.3: `src/library/stats/R/nlm.R`, `src/library/stats/src/optimize.c` and the
//! Dennis–Schnabel `uncmin` code in `src/appl/uncmin.c`), for an objective without analytic
//! derivatives: a line search on quasi-Newton steps from a factored BFGS secant update, with a
//! forward-difference gradient that switches to central differences when the line search fails.
//!
//! This is what `nlm(f, p)` runs when `f` returns a plain number, which is how hett's `tlm`
//! estimates the t distribution's degrees of freedom in bayesLife's gap model.  The port keeps
//! uncmin's order of operations, and the multiply-adds that clang fuses in R's arm64 build, so
//! that the iterates equal R's bit for bit on Apple Silicon.  As in R:
//! * a non-finite objective is replaced by the largest double (`-Inf` by its negative), which
//!   makes the line search step back (R warns "NA/NaN replaced by maximum positive value";
//!   lifex counts the replacements in [`NlmResult::replaced`]);
//! * the last five evaluations are cached, so a point is never evaluated twice in a row;
//! * the objective is evaluated once at the start before the optimiser starts (R does it to look
//!   for gradient attributes).
//!
//! Not ported: analytic gradients and Hessians, `hessian = TRUE`, printing, and uncmin's other
//! methods (double dogleg, More-Hebdon), which `nlm` never selects.

use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum NlmError {
    #[error("non-finite value supplied by 'nlm'")]
    NonFiniteParameter,
    #[error("non-positive number of parameters in nlm")]
    NoParameters,
    #[error("invalid gradient tolerance in nlm")]
    GradTol,
    #[error("invalid iteration limit in nlm")]
    IterLimit,
    #[error("minimization function has no good digits in nlm")]
    NoDigits,
}

/// `nlm`'s arguments, with R's defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct NlmOptions {
    /// `typsize` (default: ones)
    pub typsize: Option<Vec<f64>>,
    pub fscale: f64,
    pub ndigit: i32,
    pub gradtol: f64,
    /// `stepmax` (default: `max(1000 * sqrt(sum((p/typsize)^2)), 1000)`)
    pub stepmax: Option<f64>,
    pub steptol: f64,
    pub iterlim: i32,
}

impl Default for NlmOptions {
    fn default() -> Self {
        NlmOptions {
            typsize: None,
            fscale: 1.0,
            ndigit: 12,
            gradtol: 1e-6,
            stepmax: None,
            steptol: 1e-6,
            iterlim: 100,
        }
    }
}

/// `nlm`'s value.
#[derive(Clone, Debug, PartialEq)]
pub struct NlmResult {
    pub minimum: f64,
    pub estimate: Vec<f64>,
    pub gradient: Vec<f64>,
    /// 1: relative gradient close to zero; 2: successive iterates within tolerance; 3: the last
    /// global step failed to find a point lower than the estimate; 4: iteration limit; 5: five
    /// consecutive steps of `stepmax`
    pub code: i32,
    pub iterations: i32,
    /// evaluations whose non-finite value was replaced (R warns about each)
    pub replaced: usize,
    /// calls of the objective
    pub evaluations: usize,
}

const FT_SIZE: usize = 5;

/// The objective as uncmin sees it: R's `fcn` in `optimize.c`, with its table of the last five
/// values.
struct Objective<'a, F: FnMut(&[f64]) -> f64> {
    f: &'a mut F,
    table: Vec<(Vec<f64>, f64)>,
    last: usize,
    replaced: usize,
    evaluations: usize,
}

impl<F: FnMut(&[f64]) -> f64> Objective<'_, F> {
    fn eval(&mut self, x: &[f64]) -> Result<f64, NlmError> {
        // FT_lookup: newest first
        for i in 0..FT_SIZE {
            let ind = (self.last + FT_SIZE - i) % FT_SIZE;
            let (tx, tf) = &self.table[ind];
            if tx.as_slice() == x {
                return Ok(*tf);
            }
        }
        if x.iter().any(|v| !v.is_finite()) {
            return Err(NlmError::NonFiniteParameter);
        }
        self.evaluations += 1;
        let mut v = (self.f)(x);
        if !v.is_finite() {
            self.replaced += 1;
            v = if v == f64::NEG_INFINITY {
                -f64::MAX
            } else {
                f64::MAX
            };
        }
        self.last = (self.last + 1) % FT_SIZE;
        self.table[self.last] = (x.to_vec(), v);
        Ok(v)
    }
}

fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y { y } else { x }
}

/// R's `nlm(f, p, ...)` with the options given and no derivatives.
pub fn nlm<F: FnMut(&[f64]) -> f64>(
    f: &mut F,
    p: &[f64],
    opts: &NlmOptions,
) -> Result<NlmResult, NlmError> {
    let n = p.len();
    if n == 0 {
        return Err(NlmError::NoParameters);
    }
    let mut typsiz = opts.typsize.clone().unwrap_or_else(|| vec![1.0; n]);
    // nlm.R: stepmax = max(1000 * sqrt(sum((p/typsize)^2)), 1000)
    let mut stepmx = opts.stepmax.unwrap_or_else(|| {
        let mut s = 0.0f64;
        for (pi, ti) in p.iter().zip(&typsiz) {
            let q = pi / ti;
            s += q * q;
        }
        let v = 1000.0 * s.sqrt();
        if v.is_nan() { v } else { v.max(1000.0) }
    });
    // do_nlm evaluates f once, outside the table, before the optimiser
    let evaluations = 1;
    let _ = f(p);
    let mut obj = Objective {
        f,
        table: vec![(vec![f64::MAX; n], 0.0); FT_SIZE],
        last: FT_SIZE - 1,
        replaced: 0,
        evaluations: 0,
    };

    // optchk
    let mut sx = vec![0.0f64; n];
    for i in 0..n {
        if typsiz[i] == 0.0 {
            typsiz[i] = 1.0;
        } else if typsiz[i] < 0.0 {
            typsiz[i] = -typsiz[i];
        }
        sx[i] = 1.0 / typsiz[i];
    }
    if stepmx <= 0.0 {
        let mut stpsiz = 0.0f64;
        for i in 0..n {
            stpsiz = (p[i] * p[i] * sx[i]).mul_add(sx[i], stpsiz);
        }
        stepmx = 1000.0 * fmax2(stpsiz.sqrt(), 1.0);
    }
    let mut fscale = opts.fscale;
    if fscale == 0.0 {
        fscale = 1.0;
    } else if fscale < 0.0 {
        fscale = -fscale;
    }
    if opts.gradtol < 0.0 {
        return Err(NlmError::GradTol);
    }
    if opts.iterlim <= 0 {
        return Err(NlmError::IterLimit);
    }
    let ndigit = match opts.ndigit {
        0 => return Err(NlmError::NoDigits),
        d if d < 0 => (-f64::EPSILON.log10()) as i32,
        d => d,
    };
    let gradtl = opts.gradtol;
    let steptl = opts.steptol;
    let itnlim = opts.iterlim;
    let epsm = f64::EPSILON;

    // optdrv (method 1, iexp 1, no analytic derivatives)
    let mut x = p.to_vec();
    let mut itncnt = 0i32;
    let mut icscmx = 0i32;
    let rnf = fmax2(10f64.powf(-f64::from(ndigit)), epsm);
    let mut f0 = obj.eval(&x)?;
    let mut g = vec![0.0f64; n];
    fstofd(&mut obj, &mut x, f0, &mut g, &sx, rnf)?;
    let mut iagflg = 0i32;
    let itrmcd = opt_stop(
        &x,
        f0,
        &g,
        &x,
        itncnt,
        &mut icscmx,
        gradtl,
        steptl,
        &sx,
        fscale,
        itnlim,
        -1,
        false,
    );
    let finish = |obj: Objective<'_, F>, xpls, fpls, gpls, code, itncnt| NlmResult {
        minimum: fpls,
        estimate: xpls,
        gradient: gpls,
        code,
        iterations: itncnt,
        replaced: obj.replaced,
        evaluations: evaluations + obj.evaluations,
    };
    if itrmcd != 0 {
        return Ok(finish(obj, x, f0, g, itrmcd, itncnt));
    }
    // hsnint: the initial Hessian's Cholesky factor, diag(sx)
    let mut a = vec![0.0f64; n * n];
    for i in 0..n {
        a[i + i * n] = sx[i];
    }
    let mut pstep = vec![0.0f64; n];
    let mut xpls = vec![0.0f64; n];
    let mut gpls = vec![0.0f64; n];
    let mut fpls;
    let itrmcd;
    loop {
        itncnt += 1;
        let (mxtake, iretcd) = loop {
            // solve for the Newton step: L L' p = -g
            let wrk1: Vec<f64> = g.iter().map(|v| -v).collect();
            lltslv(&a, n, &mut pstep, &wrk1);
            let (fp, mxtake, iretcd) = lnsrch(
                &mut obj, &x, f0, &g, &mut pstep, &mut xpls, stepmx, steptl, &sx,
            )?;
            fpls = fp;
            if iretcd == 1 && iagflg == 0 {
                // retry with a central-difference gradient
                iagflg = -1;
                fstocd(&mut obj, &mut x, &sx, rnf, &mut g)?;
                continue;
            }
            break (mxtake, iretcd);
        };
        for i in 0..n {
            pstep[i] = xpls[i] - x[i];
        }
        if iagflg == -1 {
            fstocd(&mut obj, &mut xpls, &sx, rnf, &mut gpls)?;
        } else {
            fstofd(&mut obj, &mut xpls, fpls, &mut gpls, &sx, rnf)?;
        }
        let code = opt_stop(
            &xpls,
            fpls,
            &gpls,
            &x,
            itncnt,
            &mut icscmx,
            gradtl,
            steptl,
            &sx,
            fscale,
            itnlim,
            iretcd,
            mxtake,
        );
        if code != 0 {
            itrmcd = code;
            break;
        }
        secfac(&x, &g, &mut a, n, &xpls, &gpls, epsm, itncnt, rnf, iagflg);
        f0 = fpls;
        x.copy_from_slice(&xpls);
        g.copy_from_slice(&gpls);
    }
    // optdrv_end: after a failed global step, the previous iterate is the answer
    if itrmcd == 3 {
        fpls = f0;
        xpls.copy_from_slice(&x);
        gpls.copy_from_slice(&g);
    }
    Ok(finish(obj, xpls, fpls, gpls, itrmcd, itncnt))
}

/// uncmin's `fstofd` for a gradient (m = 1): forward differences with step sqrt(rnf) times
/// max(|x_j|, 1/sx_j).
fn fstofd<F: FnMut(&[f64]) -> f64>(
    obj: &mut Objective<'_, F>,
    xpls: &mut [f64],
    fpls: f64,
    g: &mut [f64],
    sx: &[f64],
    rnoise: f64,
) -> Result<(), NlmError> {
    for j in 0..xpls.len() {
        let stepsz = rnoise.sqrt() * fmax2(xpls[j].abs(), 1.0 / sx[j]);
        let xtmpj = xpls[j];
        xpls[j] = xtmpj + stepsz;
        let fhat = obj.eval(xpls);
        xpls[j] = xtmpj;
        g[j] = (fhat? - fpls) / stepsz;
    }
    Ok(())
}

/// uncmin's `fstocd`: central differences with step rnf^(1/3) times max(|x_i|, 1/sx_i).
fn fstocd<F: FnMut(&[f64]) -> f64>(
    obj: &mut Objective<'_, F>,
    x: &mut [f64],
    sx: &[f64],
    rnoise: f64,
    g: &mut [f64],
) -> Result<(), NlmError> {
    for i in 0..x.len() {
        let xtempi = x[i];
        let stepi = rnoise.powf(1.0 / 3.0) * fmax2(xtempi.abs(), 1.0 / sx[i]);
        x[i] = xtempi + stepi;
        let fplus = obj.eval(x);
        x[i] = xtempi - stepi;
        let fminus = obj.eval(x);
        x[i] = xtempi;
        g[i] = (fplus? - fminus?) / (stepi * 2.0);
    }
    Ok(())
}

/// uncmin's `opt_stop`: the termination code, 0 to go on.
#[allow(clippy::too_many_arguments)]
fn opt_stop(
    xpls: &[f64],
    fpls: f64,
    gpls: &[f64],
    x: &[f64],
    itncnt: i32,
    icscmx: &mut i32,
    gradtl: f64,
    steptl: f64,
    sx: &[f64],
    fscale: f64,
    itnlim: i32,
    iretcd: i32,
    mxtake: bool,
) -> i32 {
    if iretcd == 1 {
        return 3;
    }
    let d = fmax2(fpls.abs(), fscale);
    let mut rgx = 0.0f64;
    for i in 0..xpls.len() {
        let relgrd = gpls[i].abs() * fmax2(xpls[i].abs(), 1.0 / sx[i]) / d;
        if rgx < relgrd {
            rgx = relgrd;
        }
    }
    let mut jtrmcd = 1;
    if rgx > gradtl {
        if itncnt == 0 {
            return 0;
        }
        let mut rsx = 0.0f64;
        for i in 0..xpls.len() {
            let relstp = (xpls[i] - x[i]).abs() / fmax2(xpls[i].abs(), 1.0 / sx[i]);
            if rsx < relstp {
                rsx = relstp;
            }
        }
        jtrmcd = 2;
        if rsx > steptl {
            jtrmcd = 4;
            if itncnt < itnlim {
                if !mxtake {
                    *icscmx = 0;
                    return 0;
                } else {
                    *icscmx += 1;
                    if *icscmx < 5 {
                        return 0;
                    }
                    jtrmcd = 5;
                }
            }
        }
    }
    jtrmcd
}

/// uncmin's `lltslv`: solves L L' x = b with LINPACK's `dtrsl` (jobs 00 and 10) on the lower
/// triangle of `a`.  If L has a zero on its diagonal, `dtrsl` returns at once and x is b.
fn lltslv(a: &[f64], n: usize, x: &mut [f64], b: &[f64]) {
    x.copy_from_slice(b);
    if (0..n).any(|i| a[i + i * n] == 0.0) {
        return;
    }
    // job 00: L y = b
    x[0] /= a[0];
    for j in 1..n {
        let temp = -x[j - 1];
        let col = &a[(j - 1) * n + j..j * n];
        crate::rlinalg::daxpy(temp, col, &mut x[j..]);
        x[j] /= a[j + j * n];
    }
    // job 10: L' x = y
    x[n - 1] /= a[(n - 1) + (n - 1) * n];
    for jj in 2..=n {
        let j = n - jj;
        let col = &a[j * n + j + 1..(j + 1) * n];
        let d = crate::rlinalg::ddot(col, &x[j + 1..]);
        x[j] -= d;
        x[j] /= a[j + j * n];
    }
}

/// uncmin's `lnsrch`: backtracking along p (quadratic, then cubic interpolation) until the
/// Armijo condition holds.  Returns f(xpls), whether a maximal step was taken, and the return
/// code (0 found, 1 no point distinct enough from x).
#[allow(clippy::too_many_arguments)]
fn lnsrch<F: FnMut(&[f64]) -> f64>(
    obj: &mut Objective<'_, F>,
    x: &[f64],
    f: f64,
    g: &[f64],
    p: &mut [f64],
    xpls: &mut [f64],
    stepmx: f64,
    steptl: f64,
    sx: &[f64],
) -> Result<(f64, bool, i32), NlmError> {
    let n = x.len();
    let mut firstback = true;
    let mut temp1 = 0.0f64;
    for i in 0..n {
        temp1 = (sx[i] * sx[i] * p[i]).mul_add(p[i], temp1);
    }
    let mut sln = temp1.sqrt();
    if sln > stepmx {
        let scl = stepmx / sln;
        crate::rlinalg::dscal(scl, p);
        sln = stepmx;
    }
    let slp = crate::rlinalg::ddot(g, p);
    let mut rln = 0.0f64;
    for i in 0..n {
        let t = p[i].abs() / fmax2(x[i].abs(), 1.0 / sx[i]);
        if rln < t {
            rln = t;
        }
    }
    let rmnlmb = steptl / rln;
    let mut lambda = 1.0f64;
    let (mut pfpls, mut plmbda) = (0.0f64, 0.0f64);
    loop {
        for i in 0..n {
            xpls[i] = lambda.mul_add(p[i], x[i]);
        }
        let fpls = obj.eval(xpls)?;
        if fpls <= (slp * 1e-4).mul_add(lambda, f) {
            let mxtake = lambda == 1.0 && sln > stepmx * 0.99;
            return Ok((fpls, mxtake, 0));
        }
        if lambda < rmnlmb {
            return Ok((fpls, false, 1));
        }
        if fpls >= f64::MAX {
            lambda *= 0.1;
            firstback = true;
        } else {
            let mut tlmbda;
            if firstback {
                tlmbda = -lambda * slp / ((fpls - f - slp) * 2.0);
                firstback = false;
            } else {
                let t1 = (-lambda).mul_add(slp, fpls - f);
                let t2 = (-plmbda).mul_add(slp, pfpls - f);
                let t3 = 1.0 / (lambda - plmbda);
                let a3 = 3.0 * t3 * (t1 / (lambda * lambda) - t2 / (plmbda * plmbda));
                let b = t3 * (t2 * lambda / (plmbda * plmbda) - t1 * plmbda / (lambda * lambda));
                let disc = b.mul_add(b, -(a3 * slp));
                let sq = disc.sqrt();
                tlmbda = if disc > b * b {
                    (-b + if a3 < 0.0 { -sq } else { sq }) / a3
                } else {
                    (-b + if a3 < 0.0 { sq } else { -sq }) / a3
                };
                if tlmbda > lambda * 0.5 {
                    tlmbda = lambda * 0.5;
                }
            }
            plmbda = lambda;
            pfpls = fpls;
            if tlmbda < lambda * 0.1 {
                lambda *= 0.1;
            } else {
                lambda = tlmbda;
            }
        }
    }
}

/// uncmin's `secfac`: the BFGS update of the Hessian's Cholesky factor (lower triangle of `a`).
#[allow(clippy::too_many_arguments)]
fn secfac(
    x: &[f64],
    g: &[f64],
    a: &mut [f64],
    n: usize,
    xpls: &[f64],
    gpls: &[f64],
    epsm: f64,
    itncnt: i32,
    rnf: f64,
    iagflg: i32,
) {
    use crate::rlinalg::{ddot, dnrm2};
    let noupdt = itncnt == 1;
    let s: Vec<f64> = (0..n).map(|i| xpls[i] - x[i]).collect();
    let y: Vec<f64> = (0..n).map(|i| gpls[i] - g[i]).collect();
    let den1 = ddot(&s, &y);
    let snorm2 = dnrm2(&s);
    let ynrm2 = dnrm2(&y);
    if den1 < epsm.sqrt() * snorm2 * ynrm2 {
        return;
    }
    // u = L' s (mvmltu)
    let mut u: Vec<f64> = (0..n)
        .map(|i| ddot(&a[i + i * n..(i + 1) * n], &s[i..]))
        .collect();
    let mut den2 = ddot(&u, &u);
    let mut alp = (den1 / den2).sqrt();
    if noupdt {
        for j in 0..n {
            u[j] *= alp;
            for i in j..n {
                a[i + j * n] *= alp;
            }
        }
        den2 = den1;
        alp = 1.0;
    }
    let _ = den2;
    // w = L u (mvmltl)
    let mut w: Vec<f64> = (0..n)
        .map(|i| {
            let mut sum = 0.0f64;
            for j in 0..=i {
                sum = a[i + j * n].mul_add(u[j], sum);
            }
            sum
        })
        .collect();
    let reltol = if iagflg == 0 { rnf.sqrt() } else { rnf };
    let mut skpupd = true;
    for i in 0..n {
        skpupd = (y[i] - w[i]).abs() < reltol * fmax2(g[i].abs(), gpls[i].abs());
        if !skpupd {
            break;
        }
    }
    if skpupd {
        return;
    }
    for i in 0..n {
        w[i] = (-alp).mul_add(w[i], y[i]);
    }
    alp /= den1;
    for v in u.iter_mut() {
        *v *= alp;
    }
    // copy L into the upper triangle, zero the lower
    for i in 1..n {
        for j in 0..i {
            a[j + i * n] = a[i + j * n];
            a[i + j * n] = 0.0;
        }
    }
    qrupdt(a, n, &mut u, &w);
    for i in 1..n {
        for j in 0..i {
            a[i + j * n] = a[j + i * n];
        }
    }
}

/// uncmin's `qrupdt`: R* upper triangular with Q* R* = R + u v'.
fn qrupdt(a: &mut [f64], n: usize, u: &mut [f64], v: &[f64]) {
    let mut k = n - 1;
    while k > 0 && u[k] == 0.0 {
        k -= 1;
    }
    if k > 0 {
        let mut ii = k;
        while ii > 0 {
            let i = ii - 1;
            if u[i] == 0.0 {
                qraux1(a, n, i);
                u[i] = u[ii];
            } else {
                qraux2(a, n, i, u[i], -u[ii]);
                u[i] = u[i].hypot(u[ii]);
            }
            ii = i;
        }
    }
    for j in 0..n {
        a[j * n] = u[0].mul_add(v[j], a[j * n]);
    }
    for i in 0..k {
        if a[i + i * n] == 0.0 {
            qraux1(a, n, i);
        } else {
            let t1 = a[i + i * n];
            let t2 = -a[i + 1 + i * n];
            qraux2(a, n, i, t1, t2);
        }
    }
}

/// uncmin's `qraux1`: swaps rows i and i + 1 of the upper Hessenberg matrix, columns i to n.
fn qraux1(r: &mut [f64], n: usize, i: usize) {
    for col in i..n {
        r.swap(i + col * n, i + 1 + col * n);
    }
}

/// uncmin's `qraux2`: pre-multiplies by the Jacobi rotation J(i, i + 1, a, b).
fn qraux2(r: &mut [f64], n: usize, i: usize, a: f64, b: f64) {
    let den = a.hypot(b);
    let c = a / den;
    let s = b / den;
    for col in i..n {
        let y = r[i + col * n];
        let z = r[i + 1 + col * n];
        r[i + col * n] = c.mul_add(y, -(s * z));
        r[i + 1 + col * n] = s.mul_add(y, c * z);
    }
}
