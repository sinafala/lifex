//! MortCast 2.8-0's life tables, ported from its C code (`src/functions.c`): the a0 rules
//! (`get_a05_ak`, `get_a05_cd`), the single-year table (`doLifeTable1y`), the abridged table
//! (`doLifeTable`), the forms `mortcast()` uses inside its search for k (`LifeTable1yC`,
//! `LifeTableC`, `LTforLC`) and, for `life.table()`, the extra columns (`LTextraColumns`).
//!
//! **The life table that defines e0 in `mortcast()`** (MortCast issue #6,
//! <https://github.com/PPgp/MortCast/issues/6>): for single-year rates, a0 by the
//! Andreev-Kingkade rule (or Coale-Demeny), a_x = 0.5 at every other closed age, and an open
//! interval at the last age given, whose person-years are l_x / m_x.  e0 is the sum of the
//! person-years.  A user who scores the schedules in another life table gets another e0.
//!
//! Arithmetic: CRAN's build of MortCast 2.8-0 for R 4.5 on Apple Silicon (made with the macOS
//! 11.3 SDK) contains no fused multiply-add instruction (checked with `objdump`), unlike R's own
//! C code, so lifex fuses nothing here; the tests against R are then bit-identical.

/// MortCast's sex codes in its C code: 1 male, 2 female, 3 total.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
    Total,
}

impl Sex {
    pub fn name(self) -> &'static str {
        match self {
            Sex::Male => "male",
            Sex::Female => "female",
            Sex::Total => "total",
        }
    }
}

/// MortCast's rule for a0 (`a0rule`): `"ak"`, Andreev and Kingkade (2015), the default; `"cd"`,
/// Coale and Demeny (Preston et al. 2001, p. 48).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum A0Rule {
    #[default]
    AndreevKingkade,
    CoaleDemeny,
}

/// `get_a05_cd`: a0 and 4a1 by the Coale-Demeny rule, from 1m0.
pub fn a05_cd(mx0: f64, sex: Sex) -> [f64; 2] {
    match sex {
        Sex::Female => {
            if mx0 < 0.107 {
                [0.053 + 2.8 * mx0, 1.522 - 1.518 * mx0]
            } else {
                [0.35, 1.361]
            }
        }
        Sex::Male => {
            if mx0 < 0.107 {
                [0.045 + 2.684 * mx0, 1.651 - 2.816 * mx0]
            } else {
                [0.33, 1.352]
            }
        }
        Sex::Total => {
            if mx0 < 0.107 {
                [0.049 + 2.742 * mx0, 1.5865 - 2.167 * mx0]
            } else {
                [0.34, 1.3565]
            }
        }
    }
}

/// `get_a0_ak_female`.
fn a0_ak_female(mx0: f64) -> f64 {
    if mx0 < 0.01724 {
        return 0.14903 - 2.05527 * mx0;
    }
    if mx0 < 0.06891 {
        return 0.04667 + 3.88089 * mx0;
    }
    0.31411
}

/// `get_a0_ak_male`.
fn a0_ak_male(mx0: f64) -> f64 {
    if mx0 < 0.0230 {
        return 0.14929 - 1.99545 * mx0;
    }
    if mx0 < 0.08307 {
        return 0.02832 + 3.26021 * mx0;
    }
    0.29915
}

/// `get_a05_ak`: a0 by the Andreev-Kingkade rule and 4a1 by the Coale-Demeny rule.
pub fn a05_ak(mx0: f64, sex: Sex) -> [f64; 2] {
    let a1 = a05_cd(mx0, sex)[1];
    let a0 = match sex {
        Sex::Female => a0_ak_female(mx0),
        Sex::Male => a0_ak_male(mx0),
        Sex::Total => {
            let sr: f64 = 1.05 / (1.0 + 1.05);
            sr * a0_ak_male(mx0) + (1.0 - sr) * a0_ak_female(mx0)
        }
    };
    [a0, a1]
}

/// `get_a05`: a0 and 4a1 by the given rule.
pub fn a05(rule: A0Rule, mx0: f64, sex: Sex) -> [f64; 2] {
    match rule {
        A0Rule::AndreevKingkade => a05_ak(mx0, sex),
        A0Rule::CoaleDemeny => a05_cd(mx0, sex),
    }
}

/// The columns `doLifeTable1y` and `doLifeTable` compute, one value per age group, the last
/// the open interval.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Columns {
    /// Probability of dying in the interval (1 in the open interval).
    pub qx: Vec<f64>,
    /// Survivors to the start of the interval (radix 1).
    pub lx: Vec<f64>,
    /// Person-years lived in the interval (`Lx`).
    pub nlx: Vec<f64>,
    /// Years lived in the interval by those who die in it (in the open interval, its `Lx`).
    pub ax: Vec<f64>,
}

impl Columns {
    fn resize(&mut self, n: usize) {
        for v in [&mut self.qx, &mut self.lx, &mut self.nlx, &mut self.ax] {
            v.clear();
            v.resize(n, 0.0);
        }
    }
}

/// `doLifeTable1y(sex, nage, mx, a0rule, ...)` with `nage = mx.len() - 1`: the single-year life
/// table of rates `mx` for ages 0, 1, ..., the last one the open interval.  a0 by `rule`, a_x =
/// 0.5 at the other closed ages, l_x floored at `DBL_MIN`, and the open interval's person-years
/// l_x / max(m_x, `DBL_MIN`).
pub fn life_table_1y_into(sex: Sex, mx: &[f64], rule: A0Rule, out: &mut Columns) {
    let nage = mx.len() - 1;
    out.resize(nage + 1);
    out.ax[0] = a05(rule, mx[0], sex)[0];
    out.ax[1..nage].fill(0.5);
    out.lx[0] = 1.0;
    for i in 0..nage {
        let (a, m) = (out.ax[i], mx[i]);
        out.qx[i] = m / (1.0 + (1.0 - a) * m);
        out.lx[i + 1] = (out.lx[i] * (1.0 - out.qx[i])).max(f64::MIN_POSITIVE);
        out.nlx[i] = out.lx[i + 1] + a * (out.lx[i] - out.lx[i + 1]);
    }
    out.nlx[nage] = out.lx[nage] / mx[nage].max(f64::MIN_POSITIVE);
    out.qx[nage] = 1.0;
    out.ax[nage] = out.nlx[nage];
}

/// [`life_table_1y_into`], allocating.
pub fn life_table_1y(sex: Sex, mx: &[f64], rule: A0Rule) -> Columns {
    let mut c = Columns::default();
    life_table_1y_into(sex, mx, rule, &mut c);
    c
}

/// `doLifeTable(sex, nage, mx, a0rule, ...)` with `nage = mx.len() - 1`: the abridged life table
/// of rates for the age groups 0, 1-4, 5-9, ..., the last the open interval.  a0 and 4a1 by
/// `rule`; a_x = 2.5 for 5-9 and 10-14 (MortPak's convention); from 15-19 on the Greville
/// formula, with the correction factor of the group before for the last closed group; a_x at
/// least 0.97 from the 11th group on.
///
/// Needs at least seven groups (`mx.len() >= 7`): with fewer, the C code reads an
/// uninitialised correction factor.
pub fn life_table_abridged_into(sex: Sex, mx: &[f64], rule: A0Rule, out: &mut Columns) {
    let nage = mx.len() - 1;
    assert!(
        nage >= 6,
        "MortCast's abridged life table needs at least seven age groups"
    );
    let nage1 = nage - 1;
    out.resize(nage + 1);
    let (qx, lx, nlx, ax) = (&mut out.qx, &mut out.lx, &mut out.nlx, &mut out.ax);
    let a = a05(rule, mx[0], sex);
    ax[0] = a[0];
    ax[1] = a[1];
    qx[0] = mx[0] / (1.0 + (1.0 - ax[0]) * mx[0]);
    qx[1] = 4.0 * mx[1] / (1.0 + (4.0 - ax[1]) * mx[1]);
    lx[0] = 1.0;
    lx[1] = lx[0] * (1.0 - qx[0]);
    lx[2] = lx[1] * (1.0 - qx[1]);
    nlx[0] = lx[1] + ax[0] * (lx[0] - lx[1]);
    nlx[1] = 4.0 * lx[2] + ax[1] * (lx[1] - lx[2]);
    ax[2] = 2.5;
    ax[3] = 2.5;
    let mut k = 0.0;
    for i in 4..nage1 {
        k = 0.1
            * (mx[i + 1] / mx[i - 1].max(f64::MIN_POSITIVE))
                .max(f64::MIN_POSITIVE)
                .ln();
        ax[i] = 2.5 - (25.0 / 12.0) * (mx[i] - k);
    }
    ax[nage1] = 2.5 - (25.0 / 12.0) * (mx[nage1] - k);
    for v in ax.iter_mut().take(nage).skip(10) {
        if *v < 0.97 {
            *v = 0.97;
        }
    }
    for i in 2..nage {
        qx[i] = 5.0 * mx[i] / (1.0 + (5.0 - ax[i]) * mx[i]);
        lx[i + 1] = (lx[i] * (1.0 - qx[i])).max(f64::MIN_POSITIVE);
        nlx[i] = 5.0 * lx[i + 1] + ax[i] * (lx[i] - lx[i + 1]);
    }
    nlx[nage] = lx[nage] / mx[nage].max(f64::MIN_POSITIVE);
    qx[nage] = 1.0;
    ax[nage] = nlx[nage];
}

/// [`life_table_abridged_into`], allocating.
pub fn life_table_abridged(sex: Sex, mx: &[f64], rule: A0Rule) -> Columns {
    let mut c = Columns::default();
    life_table_abridged_into(sex, mx, rule, &mut c);
    c
}

/// The life table inside `mortcast()`'s search (`LTforLC`): for single years (`nx == 1`,
/// `LifeTable1yC`) the person-years and survivors of every age; for abridged groups
/// (`LifeTableC`) the same with 0 and 1-4 collapsed into 0-4 (one value fewer than the rates).
/// `nlx` and `lx` receive them; e0 is the sum of `nlx`.
pub fn life_table_for_lc(
    sex: Sex,
    nx: u32,
    mx: &[f64],
    rule: A0Rule,
    work: &mut Columns,
    nlx: &mut [f64],
    lx: &mut [f64],
) {
    if nx == 1 {
        life_table_1y_into(sex, mx, rule, work);
        nlx.copy_from_slice(&work.nlx);
        lx.copy_from_slice(&work.lx);
    } else {
        life_table_abridged_into(sex, mx, rule, work);
        let n = mx.len() - 1;
        nlx[0] = work.nlx[0] + work.nlx[1];
        lx[0] = work.lx[0];
        nlx[1..n].copy_from_slice(&work.nlx[2..=n]);
        lx[1..n].copy_from_slice(&work.lx[2..=n]);
    }
}

/// C's `sum(x, dim)`: the values added from the first.
pub fn sum_c(x: &[f64]) -> f64 {
    let mut s = 0.0;
    for &v in x {
        s += v;
    }
    s
}

/// A full life table, as `life.table()` returns it.
#[derive(Clone, Debug, PartialEq)]
pub struct LifeTable {
    pub age: Vec<i32>,
    pub mx: Vec<f64>,
    pub qx: Vec<f64>,
    pub lx: Vec<f64>,
    pub dx: Vec<f64>,
    pub nlx: Vec<f64>,
    pub sx: Vec<f64>,
    pub tx: Vec<f64>,
    pub ex: Vec<f64>,
    pub ax: Vec<f64>,
}

/// `life.table(mx, sex, abridged, a0rule, radix = 1, open.age)` (`R/life_table.R`, with the C
/// functions `LifeTable` and `LTextraColumns`).
///
/// `abridged` must be given: R's default, `abridged = TRUE`, takes 101 single-year rates for
/// abridged groups up to age 495 and returns, silently, a table truncated at 130 with an e0 about
/// 3.6 times too high (MortCast issue #8, <https://github.com/PPgp/MortCast/issues/8>).  lifex
/// keeps R's arithmetic for both kinds but has no default.  A missing rate gives a table of
/// missing values, as in R.  Errors: fewer than two rates, or (abridged) fewer than seven.
pub fn life_table(
    mx: &[f64],
    sex: Sex,
    abridged: bool,
    rule: A0Rule,
    open_age: i32,
) -> Result<LifeTable, String> {
    let n = mx.len();
    if n < 2 || (abridged && n < 7) {
        return Err(format!(
            "life.table: {n} rates are too few for {} table",
            if abridged { "an abridged" } else { "a" }
        ));
    }
    let ages: Vec<i32> = if abridged {
        let mut a = vec![0, 1];
        a.extend((0..n as i32 - 2).map(|i| 5 + 5 * i));
        a
    } else {
        (0..n as i32).collect()
    };
    let resage: Vec<i32> = ages.iter().copied().filter(|&a| a <= open_age).collect();
    let nres = resage.len();
    if !(resage.contains(&0) && resage.contains(&1)) {
        return Err("Ages 0 and 1 must be included in the mortality age groups.".into());
    }
    if mx.iter().any(|v| v.is_nan()) {
        let na = vec![f64::NAN; nres];
        return Ok(LifeTable {
            age: resage,
            mx: mx[..nres].to_vec(),
            qx: na.clone(),
            lx: na.clone(),
            dx: na.clone(),
            nlx: na.clone(),
            sx: na.clone(),
            tx: na.clone(),
            ex: na.clone(),
            ax: na,
        });
    }
    let c = if abridged {
        life_table_abridged(sex, mx, rule)
    } else {
        life_table_1y(sex, mx, rule)
    };
    let nage = n - 1;
    let (lx, nlx) = (&c.lx, &c.nlx);
    // LTextraColumns
    let mut dx = vec![0.0; n];
    for i in 0..nage {
        dx[i] = lx[i] - lx[i + 1];
    }
    dx[nage] = lx[nage];
    let mut tx = vec![0.0; n];
    tx[nage] = nlx[nage];
    for i in (0..nage).rev() {
        tx[i] = tx[i + 1] + nlx[i];
    }
    let mut sx = vec![0.0; n];
    if abridged {
        sx[0] = (nlx[0] + nlx[1]) / 5.0 * lx[0];
        sx[1] = nlx[2] / (nlx[0] + nlx[1]);
        for i in 2..nage - 1 {
            sx[i] = nlx[i + 1] / nlx[i];
        }
        sx[nage - 1] = nlx[nage] / (nlx[nage - 1] + nlx[nage]);
        sx[nage] = 0.0;
    } else {
        sx[0] = nlx[0] / 1.0 * lx[0];
        for i in 1..nage {
            sx[i] = nlx[i] / nlx[i - 1];
        }
        sx[nage] = nlx[nage] / (nlx[nage - 1] + nlx[nage]);
    }
    let ex: Vec<f64> = tx.iter().zip(lx).map(|(t, l)| t / l).collect();
    let mut lt = LifeTable {
        age: ages.clone(),
        mx: mx.to_vec(),
        qx: c.qx.clone(),
        lx: c.lx.clone(),
        dx,
        nlx: c.nlx.clone(),
        sx,
        tx,
        ex,
        ax: c.ax.clone(),
    };
    lt.ax[nage] = lt.ex[nage];
    if open_age < ages[nage] {
        // Truncated at the open age (Patrick Gerland's code in life.table()).
        let k = nres;
        for v in [
            &mut lt.mx,
            &mut lt.qx,
            &mut lt.lx,
            &mut lt.dx,
            &mut lt.nlx,
            &mut lt.sx,
            &mut lt.tx,
            &mut lt.ex,
            &mut lt.ax,
        ] {
            v.truncate(k);
        }
        lt.age.truncate(k);
        lt.mx[k - 1] = 1.0 / lt.ex[k - 1];
        lt.qx[k - 1] = f64::NAN;
        lt.dx[k - 1] = lt.lx[k - 1];
        lt.nlx[k - 1] = lt.tx[k - 1];
        lt.sx[k - 2] = lt.tx[k - 1] / lt.tx[k - 2];
        lt.sx[k - 1] = f64::NAN;
        lt.ax[k - 1] = lt.ex[k - 1];
    }
    Ok(lt)
}
