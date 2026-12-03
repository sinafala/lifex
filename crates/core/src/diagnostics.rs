//! Convergence diagnostics as coda 0.19-4.1 computes them, for MDMx's convergence rule:
//! Gelman and Rubin's potential scale reduction factor (`gelman.diag(autoburnin = FALSE,
//! multivariate = FALSE)`, the point estimate) and the effective sample size
//! (`effectiveSize`, through `spectrum0.ar`, which fits an autoregression by Yule-Walker with
//! its order chosen by AIC, as R's `ar.yw` does).
//!
//! Means and variances follow R's two-pass algorithms (`mean`, `var`), so that the results
//! agree with coda's to rounding (tested to 1e-10 relative, scoping plan section 6.6).

/// R's `mean(x)`: the sum divided by n, then corrected by the mean of the deviations.
pub fn mean_r(x: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mut s = 0.0;
    for &v in x {
        s += v;
    }
    let mut m = s / n;
    if m.is_finite() {
        let mut t = 0.0;
        for &v in x {
            t += v - m;
        }
        m += t / n;
    }
    m
}

/// R's `var(x, y)` (the covariance, denominator n - 1), with R's two-pass means.
pub fn cov_r(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    let n = x.len();
    let (mx, my) = (mean_r(x), mean_r(y));
    let mut s = 0.0;
    for i in 0..n {
        s += (x[i] - mx) * (y[i] - my);
    }
    s / (n as f64 - 1.0)
}

/// R's `var(x)`.
pub fn var_r(x: &[f64]) -> f64 {
    cov_r(x, x)
}

/// coda's `gelman.diag(x, autoburnin = FALSE)$psrf[, "Point est."]` for one parameter, from its
/// chains (all of the same length, at least two).
pub fn gelman_psrf(chains: &[&[f64]]) -> f64 {
    let m = chains.len();
    assert!(m >= 2, "Gelman-Rubin needs at least two chains");
    let n = chains[0].len();
    assert!(
        chains.iter().all(|c| c.len() == n),
        "chains of different lengths"
    );
    let nf = n as f64;
    let mf = m as f64;
    let xbar: Vec<f64> = chains.iter().map(|c| mean_r(c)).collect();
    let s2: Vec<f64> = chains.iter().map(|c| var_r(c)).collect();
    let w = mean_r(&s2);
    let b = nf * var_r(&xbar);
    let muhat = mean_r(&xbar);
    let var_w = var_r(&s2) / mf;
    let var_b = (2.0 * b * b) / (mf - 1.0);
    let xbar2: Vec<f64> = xbar.iter().map(|v| v * v).collect();
    let cov_wb = (nf / mf) * (cov_r(&s2, &xbar2) - 2.0 * muhat * cov_r(&s2, &xbar));
    let v = (nf - 1.0) * w / nf + (1.0 + 1.0 / mf) * b / nf;
    let var_v = ((nf - 1.0) * (nf - 1.0) * var_w
        + (1.0 + 1.0 / mf) * (1.0 + 1.0 / mf) * var_b
        + 2.0 * (nf - 1.0) * (1.0 + 1.0 / mf) * cov_wb)
        / (nf * nf);
    let df_v = (2.0 * v * v) / var_v;
    let df_adj = (df_v + 3.0) / (df_v + 1.0);
    let r2_fixed = (nf - 1.0) / nf;
    let r2_random = (1.0 + 1.0 / mf) * (1.0 / nf) * (b / w);
    (df_adj * (r2_fixed + r2_random)).sqrt()
}

/// The autoregression that `ar(x, aic = TRUE)` (Yule-Walker) selects: its order, its
/// coefficients and its prediction variance (with R's `n / (n - (order + 1))` factor).
pub struct ArFit {
    pub order: usize,
    pub ar: Vec<f64>,
    pub var_pred: f64,
}

/// R's `ar.yw(x, aic = TRUE)` for one series.
pub fn ar_yw(x: &[f64]) -> Option<ArFit> {
    let n = x.len();
    if n < 2 {
        return None;
    }
    let order_max = ((n - 1) as f64).min((10.0 * (n as f64).log10()).floor()) as usize;
    if order_max < 1 {
        return None;
    }
    // ar.yw demeans, and acf demeans the demeaned series again
    let m1 = column_mean(x);
    let x1: Vec<f64> = x.iter().map(|v| v - m1).collect();
    let m2 = column_mean(&x1);
    let x2: Vec<f64> = x1.iter().map(|v| v - m2).collect();
    // the autocovariances, sum over i of x[i + lag] x[i] / n (C acf0)
    let r: Vec<f64> = (0..=order_max)
        .map(|lag| {
            let mut s = 0.0;
            for i in 0..n - lag {
                s += x2[i + lag] * x2[i];
            }
            s / n as f64
        })
        .collect();
    if r[0] == 0.0 {
        return None;
    }
    let (coefs, vars) = eureka(order_max, &r);
    let mut var_pred = Vec::with_capacity(order_max + 1);
    var_pred.push(r[0]);
    var_pred.extend_from_slice(&vars);
    let nobs = n as f64;
    // xaic = n log(var.pred) + 2 (0..order.max) + 2 (demean); the order is the minimum
    let xaic: Vec<f64> = (0..=order_max)
        .map(|k| nobs * var_pred[k].ln() + 2.0 * k as f64 + 2.0)
        .collect();
    let min = xaic.iter().cloned().fold(f64::INFINITY, f64::min);
    let order = xaic.iter().position(|&v| v - min == 0.0).unwrap_or(0);
    let ar: Vec<f64> = (0..order)
        .map(|j| coefs[(order - 1) * order_max + j])
        .collect();
    let vp = var_pred[order] * nobs / (nobs - (order as f64 + 1.0));
    Some(ArFit {
        order,
        ar,
        var_pred: vp,
    })
}

/// R's `colMeans` (one pass, the sum divided by n).
fn column_mean(x: &[f64]) -> f64 {
    let mut s = 0.0;
    for &v in x {
        s += v;
    }
    s / x.len() as f64
}

/// The Levinson-Durbin recursion of R's Fortran `eureka` (with `g = r`): the coefficients of
/// the autoregressions of orders 1..lr (row-major: `coefs[(l - 1) * lr + j]` is coefficient j + 1
/// of order l) and their innovation variances.
fn eureka(lr: usize, r: &[f64]) -> (Vec<f64>, Vec<f64>) {
    // 1-based arrays, as in the Fortran
    let g = r;
    let mut f = vec![0.0; (lr + 1) * (lr + 1)];
    let idx = |l: usize, j: usize| l * (lr + 1) + j;
    let mut var = vec![0.0; lr + 1];
    let mut a = vec![0.0; lr + 1];
    let mut v = r[0];
    let mut d = r[1];
    a[1] = 1.0;
    f[idx(1, 1)] = g[1] / v;
    let mut q = f[idx(1, 1)] * r[1];
    var[1] = (1.0 - f[idx(1, 1)] * f[idx(1, 1)]) * r[0];
    if lr > 1 {
        for l in 2..=lr {
            a[l] = -d / v;
            if l > 2 {
                let l1 = (l - 2) / 2;
                let l2 = l1 + 1;
                for j in 2..=l2 {
                    let hold = a[j];
                    let k = l - j + 1;
                    a[j] += a[l] * a[k];
                    a[k] += a[l] * hold;
                }
                if 2 * l1 != l - 2 {
                    a[l2 + 1] *= 1.0 + a[l];
                }
            }
            v += a[l] * d;
            f[idx(l, l)] = (g[l] - q) / v;
            for j in 1..l {
                f[idx(l, j)] = f[idx(l - 1, j)] + f[idx(l, l)] * a[l - j + 1];
            }
            var[l] = var[l - 1] * (1.0 - f[idx(l, l)] * f[idx(l, l)]);
            if l == lr {
                break;
            }
            d = 0.0;
            q = 0.0;
            for i in 1..=l {
                let k = l - i + 2;
                d += a[i] * r[k - 1];
                q += f[idx(l, i)] * r[k - 1];
            }
        }
    }
    let mut coefs = vec![0.0; lr * lr];
    for l in 1..=lr {
        for j in 1..=lr {
            coefs[(l - 1) * lr + (j - 1)] = f[idx(l, j)];
        }
    }
    (coefs, var[1..].to_vec())
}

/// coda's `spectrum0.ar(x)$spec`: the spectral density at frequency 0 of the fitted
/// autoregression, `var.pred / (1 - sum(ar))^2`; 0 for a series without variation about a
/// linear trend (coda's `all.equal(sd(residuals(lm(x ~ z))), 0)`).
pub fn spectrum0_ar(x: &[f64]) -> (f64, usize) {
    if trend_residual_sd(x) <= 1.5e-8 {
        return (0.0, 0);
    }
    match ar_yw(x) {
        Some(fit) => {
            let s: f64 = fit.ar.iter().sum();
            (fit.var_pred / ((1.0 - s) * (1.0 - s)), fit.order)
        }
        None => (0.0, 0),
    }
}

/// The standard deviation of the residuals of a least-squares line through (1..n, x).
fn trend_residual_sd(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 3 {
        return 0.0;
    }
    let z: Vec<f64> = (1..=n).map(|i| i as f64).collect();
    let (mz, mx) = (mean_r(&z), mean_r(x));
    let mut szz = 0.0;
    let mut szx = 0.0;
    for i in 0..n {
        szz += (z[i] - mz) * (z[i] - mz);
        szx += (z[i] - mz) * (x[i] - mx);
    }
    let slope = szx / szz;
    let res: Vec<f64> = (0..n).map(|i| x[i] - mx - slope * (z[i] - mz)).collect();
    var_r(&res).sqrt()
}

/// coda's `effectiveSize` of one chain: `n var(x) / spectrum0.ar(x)$spec` (0 if the spectrum
/// is 0).
pub fn effective_size(x: &[f64]) -> f64 {
    let (spec, _) = spectrum0_ar(x);
    if spec == 0.0 {
        0.0
    } else {
        x.len() as f64 * var_r(x) / spec
    }
}

/// coda's `effectiveSize` of several chains: the sum over chains.
pub fn effective_size_chains(chains: &[&[f64]]) -> f64 {
    chains.iter().map(|c| effective_size(c)).sum()
}
