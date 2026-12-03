//! R's least squares as `lm.fit` and `lm.wfit` compute them (R 4.5.3): LINPACK's `dqrls`,
//! `dqrdc2` and `dqrsl` (`src/appl`, with Ross Ihaka's limited pivoting) on R's reference BLAS
//! (`src/extra/blas`: `ddot`, `daxpy`, `dscal` and LAPACK 3.10's `dnrm2`), and the
//! matrix-vector products of R's `%*%` and `crossprod` (BLAS `dgemv`).
//!
//! R's arm64 build compiles the Fortran with gfortran, which fuses `a * b + c` into one
//! multiply-add wherever it can; the functions here fuse the same operations (`f64::mul_add`), so
//! that the results equal R's bit for bit on Apple Silicon.  Matrices are column-major, as in R:
//! element (i, j) of an n-row matrix is `x[i + j * n]`.

use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum LmError {
    #[error("NA/NaN/Inf in '{0}'")]
    NonFinite(&'static str),
    #[error("incompatible dimensions")]
    Dimensions,
    #[error("missing or negative weights not allowed")]
    Weights,
    #[error("zero weights are not supported (lm.wfit would drop those rows)")]
    ZeroWeights,
}

/// BLAS `ddot` with unit strides: the products accumulated in order, each one fused.
pub fn ddot(x: &[f64], y: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for (a, b) in x.iter().zip(y) {
        s = a.mul_add(*b, s);
    }
    s
}

/// BLAS `daxpy` with unit strides: y <- y + a x, fused.
pub fn daxpy(a: f64, x: &[f64], y: &mut [f64]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi = a.mul_add(*xi, *yi);
    }
}

/// BLAS `dscal` with unit stride: x <- a x.
pub fn dscal(a: f64, x: &mut [f64]) {
    for v in x.iter_mut() {
        *v *= a;
    }
}

/// LAPACK 3.10's `dnrm2` (Blue's algorithm, in R's `blas2.f90`): the Euclidean norm, with
/// sums of squares accumulated in three ranges to avoid overflow and underflow.
pub fn dnrm2(x: &[f64]) -> f64 {
    // radix 2, minexponent -1021, maxexponent 1024, digits 53
    let tsml = 2f64.powi(-511);
    let tbig = 2f64.powi(486);
    let ssml = 2f64.powi(537);
    let sbig = 2f64.powi(-538);
    if x.is_empty() {
        return 0.0;
    }
    let (mut asml, mut amed, mut abig) = (0.0f64, 0.0f64, 0.0f64);
    let mut notbig = true;
    for &v in x {
        let ax = v.abs();
        if ax > tbig {
            let t = ax * sbig;
            abig = t.mul_add(t, abig);
            notbig = false;
        } else if ax < tsml {
            if notbig {
                let t = ax * ssml;
                asml = t.mul_add(t, asml);
            }
        } else {
            amed = ax.mul_add(ax, amed);
        }
    }
    let (scl, sumsq);
    if abig > 0.0 {
        if amed > 0.0 || amed > f64::MAX || amed.is_nan() {
            abig = (amed * sbig).mul_add(sbig, abig);
        }
        scl = 1.0 / sbig;
        sumsq = abig;
    } else if asml > 0.0 {
        if amed > 0.0 || amed > f64::MAX || amed.is_nan() {
            let amed = amed.sqrt();
            let asml = asml.sqrt() / ssml;
            let (ymin, ymax) = if asml > amed {
                (amed, asml)
            } else {
                (asml, amed)
            };
            scl = 1.0;
            let r = ymin / ymax;
            sumsq = (ymax * ymax) * r.mul_add(r, 1.0);
        } else {
            scl = 1.0 / ssml;
            sumsq = asml;
        }
    } else {
        scl = 1.0;
        sumsq = amed;
    }
    scl * sumsq.sqrt()
}

/// R's `x %*% b` (and `crossprod(t(x), b)`, which gives the same numbers) for an n x p matrix and
/// a p-vector: BLAS `dgemv`, each row's products accumulated in column order, fused.
pub fn mat_vec(x: &[f64], n: usize, b: &[f64]) -> Vec<f64> {
    let p = b.len();
    debug_assert_eq!(x.len(), n * p);
    let mut y = vec![0.0f64; n];
    for (j, &bj) in b.iter().enumerate() {
        let col = &x[j * n..(j + 1) * n];
        for (yi, &xij) in y.iter_mut().zip(col) {
            *yi = bj.mul_add(xij, *yi);
        }
    }
    y
}

/// LINPACK `dqrdc2` (R's `src/appl/dqrdc2.f`): the Householder QR decomposition of the n x p
/// matrix `x` (overwritten), moving columns whose norm falls below `tol` times their original
/// norm to the end.  Returns the rank k, `qraux` and the pivot (1-based, as R's).
pub fn dqrdc2(x: &mut [f64], n: usize, p: usize, tol: f64) -> (usize, Vec<f64>, Vec<i32>) {
    let mut qraux = vec![0.0f64; p];
    let mut work1 = vec![0.0f64; p];
    let mut work2 = vec![0.0f64; p];
    let mut jpvt: Vec<i32> = (1..=p as i32).collect();
    if n > 0 {
        for j in 0..p {
            qraux[j] = dnrm2(&x[j * n..(j + 1) * n]);
            work1[j] = qraux[j];
            work2[j] = qraux[j];
            if work2[j] == 0.0 {
                work2[j] = 1.0;
            }
        }
    }
    let lup = n.min(p);
    // k is 1-based in the Fortran: k = p + 1
    let mut k = p + 1;
    for l in 0..lup {
        // cycle the columns from l to p left-to-right until one with non-negligible norm is in
        // position l (Fortran: l + 1 >= k exits)
        while !(l + 1 >= k || qraux[l] >= work2[l] * tol) {
            for i in 0..n {
                let t = x[i + l * n];
                for j in l + 1..p {
                    x[i + (j - 1) * n] = x[i + j * n];
                }
                x[i + (p - 1) * n] = t;
            }
            let i = jpvt[l];
            let t = qraux[l];
            let tt = work1[l];
            let ttt = work2[l];
            for j in l + 1..p {
                jpvt[j - 1] = jpvt[j];
                qraux[j - 1] = qraux[j];
                work1[j - 1] = work1[j];
                work2[j - 1] = work2[j];
            }
            jpvt[p - 1] = i;
            qraux[p - 1] = t;
            work1[p - 1] = tt;
            work2[p - 1] = ttt;
            k -= 1;
        }
        if l + 1 == n {
            continue;
        }
        let ll = l + l * n;
        let mut nrmxl = dnrm2(&x[ll..(l + 1) * n]);
        if nrmxl == 0.0 {
            continue;
        }
        if x[ll] != 0.0 {
            nrmxl = nrmxl.abs().copysign(x[ll]);
        }
        dscal(1.0 / nrmxl, &mut x[ll..(l + 1) * n]);
        x[ll] += 1.0;
        for j in l + 1..p {
            let (left, right) = x.split_at_mut(j * n);
            let xl = &left[ll..(l + 1) * n];
            let xj = &mut right[l..n];
            let t = -(ddot(xl, xj) / xl[0]);
            daxpy(t, xl, xj);
            if qraux[j] != 0.0 {
                let r = xj[0].abs() / qraux[j];
                let mut tt = (-r).mul_add(r, 1.0);
                tt = tt.max(0.0);
                let t = tt;
                if t.abs() >= 1e-6 {
                    qraux[j] *= t.sqrt();
                } else {
                    qraux[j] = dnrm2(&xj[1..]);
                    work1[j] = qraux[j];
                }
            }
        }
        qraux[l] = x[ll];
        x[ll] = -nrmxl;
    }
    let rank = (k - 1).min(n);
    (rank, qraux, jpvt)
}

/// LINPACK `dqrsl` with `job = 1110` (as `dqrls` calls it): Q'y, the coefficients b of the
/// first k columns and the residuals, from `dqrdc2`'s output.  `x` is restored on return.
/// Returns (qty, b, rsd) and LINPACK's `info` (the index of a zero diagonal, else 0).
pub fn dqrsl_1110(
    x: &mut [f64],
    n: usize,
    k: usize,
    qraux: &[f64],
    y: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>, usize) {
    let mut info = 0;
    let mut qty = y.to_vec();
    let mut b = vec![0.0f64; k];
    let mut rsd = vec![0.0f64; n];
    let ju = k.min(n - 1);
    if ju == 0 {
        // n = 1 (or k = 0)
        if k > 0 {
            if x[0] != 0.0 {
                b[0] = y[0] / x[0];
            } else {
                info = 1;
            }
        }
        rsd[0] = 0.0;
        return (qty, b, rsd, info);
    }
    for j in 0..ju {
        if qraux[j] == 0.0 {
            continue;
        }
        let jj = j + j * n;
        let temp = x[jj];
        x[jj] = qraux[j];
        let col = &x[jj..(j + 1) * n];
        let t = -(ddot(col, &qty[j..]) / col[0]);
        daxpy(t, col, &mut qty[j..]);
        x[jj] = temp;
    }
    b.copy_from_slice(&qty[..k]);
    if k < n {
        rsd[k..].copy_from_slice(&qty[k..]);
    }
    for v in rsd.iter_mut().take(k) {
        *v = 0.0;
    }
    for jj in 0..k {
        let j = k - 1 - jj;
        let d = x[j + j * n];
        if d == 0.0 {
            info = j + 1;
            break;
        }
        b[j] /= d;
        if j > 0 {
            let t = -b[j];
            let col = &x[j * n..j * n + j];
            daxpy(t, col, &mut b[..j]);
        }
    }
    for jj in 0..ju {
        let j = ju - 1 - jj;
        if qraux[j] == 0.0 {
            continue;
        }
        let jj2 = j + j * n;
        let temp = x[jj2];
        x[jj2] = qraux[j];
        let col = &x[jj2..(j + 1) * n];
        let t = -(ddot(col, &rsd[j..]) / col[0]);
        daxpy(t, col, &mut rsd[j..]);
        x[jj2] = temp;
    }
    (qty, b, rsd, info)
}

/// R's `.Call(C_Cdqrls, x, y, tol)`: `dqrls` for one response.
#[derive(Clone, Debug)]
pub struct Dqrls {
    /// the decomposition, as `qr$qr`
    pub qr: Vec<f64>,
    /// in pivoted order; entries beyond the rank are 0 (R sets them to NA afterwards)
    pub coefficients: Vec<f64>,
    pub residuals: Vec<f64>,
    pub effects: Vec<f64>,
    pub rank: usize,
    /// 1-based, as R's
    pub pivot: Vec<i32>,
    pub qraux: Vec<f64>,
}

pub fn cdqrls(x: &[f64], n: usize, p: usize, y: &[f64], tol: f64) -> Result<Dqrls, LmError> {
    if x.len() != n * p || y.len() != n {
        return Err(LmError::Dimensions);
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err(LmError::NonFinite("x"));
    }
    if y.iter().any(|v| !v.is_finite()) {
        return Err(LmError::NonFinite("y"));
    }
    let mut qr = x.to_vec();
    let (k, qraux, pivot) = dqrdc2(&mut qr, n, p, tol);
    let (effects, mut coefficients, residuals) = if k > 0 {
        let (qty, b, rsd, _info) = dqrsl_1110(&mut qr, n, k, &qraux, y);
        (qty, b, rsd)
    } else {
        (y.to_vec(), Vec::new(), y.to_vec())
    };
    coefficients.resize(p, 0.0);
    Ok(Dqrls {
        qr,
        coefficients,
        residuals,
        effects,
        rank: k,
        pivot,
        qraux,
    })
}

/// The result of `lm.fit` or `lm.wfit`.
#[derive(Clone, Debug)]
pub struct LmFit {
    /// in the columns' order; NaN (R's NA) for columns beyond the rank
    pub coefficients: Vec<f64>,
    pub residuals: Vec<f64>,
    pub fitted: Vec<f64>,
    pub rank: usize,
}

fn unpivot(z: &Dqrls, p: usize) -> Vec<f64> {
    let mut coef = z.coefficients.clone();
    for c in coef.iter_mut().skip(z.rank) {
        *c = f64::NAN;
    }
    let pivoted = z.pivot.iter().enumerate().any(|(i, &v)| v != i as i32 + 1);
    if pivoted {
        let mut out = vec![0.0; p];
        for (i, &pv) in z.pivot.iter().enumerate() {
            out[(pv - 1) as usize] = coef[i];
        }
        out
    } else {
        coef
    }
}

/// R's `lm.fit(x, y)` (tol = 1e-7) for an n x p column-major `x`.
pub fn lm_fit(x: &[f64], n: usize, p: usize, y: &[f64]) -> Result<LmFit, LmError> {
    let z = cdqrls(x, n, p, y, 1e-7)?;
    let coefficients = unpivot(&z, p);
    let fitted = y.iter().zip(&z.residuals).map(|(a, r)| a - r).collect();
    Ok(LmFit {
        coefficients,
        residuals: z.residuals,
        fitted,
        rank: z.rank,
    })
}

/// R's `lm.wfit(x, y, w)` (tol = 1e-7) for positive weights.
pub fn lm_wfit(x: &[f64], n: usize, p: usize, y: &[f64], w: &[f64]) -> Result<LmFit, LmError> {
    if y.len() != n || w.len() != n || x.len() != n * p {
        return Err(LmError::Dimensions);
    }
    if w.iter().any(|v| v.is_nan() || *v < 0.0) {
        return Err(LmError::Weights);
    }
    if w.contains(&0.0) {
        return Err(LmError::ZeroWeights);
    }
    let wts: Vec<f64> = w.iter().map(|v| v.sqrt()).collect();
    let xw: Vec<f64> = x
        .iter()
        .enumerate()
        .map(|(idx, v)| v * wts[idx % n])
        .collect();
    let yw: Vec<f64> = y.iter().zip(&wts).map(|(a, b)| a * b).collect();
    let z = cdqrls(&xw, n, p, &yw, 1e-7)?;
    let coefficients = unpivot(&z, p);
    let residuals: Vec<f64> = z.residuals.iter().zip(&wts).map(|(r, s)| r / s).collect();
    let fitted = y.iter().zip(&residuals).map(|(a, r)| a - r).collect();
    Ok(LmFit {
        coefficients,
        residuals,
        fitted,
        rank: z.rank,
    })
}
