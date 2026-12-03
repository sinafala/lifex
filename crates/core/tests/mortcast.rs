//! Exact tests of the MortCast 2.8-0 port against R (fixtures from
//! `fixtures/make_fixtures_mortcast.R`): the life tables, `.finish.bx`, the Lee-Carter estimates,
//! the rotation, the ranges of k, and `mortcast()`'s schedules and life tables end to end.
//!
//! On Apple Silicon the values must be bit-identical (R's C code compiled by clang fuses
//! multiply-adds, which lifex writes out).  Elsewhere the system's `exp`, `log`, `sin` and `pow`
//! can differ from macOS's in the last bit, and a bisection step can then move by one ulp of k,
//! so the tolerance there is 1e-12.

mod common;
use common::{MaxDiff, Table, load};
use lifex_core::lifetable::{A0Rule, Sex, life_table};
use lifex_core::mortcast::{
    AxIndex, CoherentLeeCarter, MortcastError, MortcastOptions, RateMatrix, Rotation, TargetStatus,
    UnreachableTarget, finish_bx, kranges, leecarter_estimate, lileecarter_estimate, mortcast,
    rotate_leecarter,
};
use std::collections::BTreeMap;

const EXACT_HERE: bool = cfg!(all(target_os = "macos", target_arch = "aarch64"));
const TOL: f64 = if EXACT_HERE { 0.0 } else { 1e-12 };

fn sex_of(s: &str) -> Sex {
    match s {
        "male" => Sex::Male,
        "female" => Sex::Female,
        _ => Sex::Total,
    }
}

/// Row indices of a table grouped by the values of some columns, in first-seen order.
fn groups(t: &Table, cols: &[&str]) -> Vec<(Vec<String>, Vec<usize>)> {
    let mut order: Vec<Vec<String>> = Vec::new();
    let mut map: BTreeMap<Vec<String>, Vec<usize>> = BTreeMap::new();
    for i in 0..t.len() {
        let key: Vec<String> = cols.iter().map(|c| t.s(i, c).to_string()).collect();
        if !map.contains_key(&key) {
            order.push(key.clone());
        }
        map.entry(key).or_default().push(i);
    }
    order
        .into_iter()
        .map(|k| {
            let v = map.remove(&k).unwrap();
            (k, v)
        })
        .collect()
}

#[test]
fn life_tables_match_r() {
    let t = load("mortcast_lt.csv");
    let names = ["qx", "lx", "dx", "Lx", "sx", "Tx", "ex", "ax", "mx"];
    let mut m: Vec<MaxDiff> = names.iter().map(|_| MaxDiff::default()).collect();
    let mut e0 = MaxDiff::default();
    let all = groups(&t, &["case", "sex", "abridged", "a0rule", "open_age"]);
    for (key, rows) in &all {
        let abridged = key[2] == "TRUE";
        let rule = if key[3] == "ak" {
            A0Rule::AndreevKingkade
        } else {
            A0Rule::CoaleDemeny
        };
        let open_age: i32 = key[4].parse().unwrap();
        // The input rates: a truncated table's come from its untruncated twin.
        let src = if open_age < 130 {
            &all.iter()
                .find(|(k, _)| k[..4] == key[..4] && k[4] == "130")
                .expect("the untruncated twin")
                .1
        } else {
            rows
        };
        let mx: Vec<f64> = src.iter().map(|&i| t.f(i, "mx_in")).collect();
        let lt = life_table(&mx, sex_of(&key[1]), abridged, rule, open_age).unwrap();
        assert_eq!(lt.age.len(), rows.len(), "{key:?}");
        let cols = [
            &lt.qx, &lt.lx, &lt.dx, &lt.nlx, &lt.sx, &lt.tx, &lt.ex, &lt.ax, &lt.mx,
        ];
        for (j, &i) in rows.iter().enumerate() {
            assert_eq!(lt.age[j], t.f(i, "age") as i32);
            for (c, name) in names.iter().enumerate() {
                m[c].add(i, cols[c][j], t.f(i, name));
            }
        }
        if open_age >= 130 {
            let s: f64 = lifex_core::lifetable::sum_c(&lt.nlx);
            e0.add(rows[0], s, t.f(rows[0], "e0_sum"));
        }
    }
    eprintln!("{} life tables", all.len());
    for (c, name) in names.iter().enumerate() {
        m[c].check(&format!("life.table {name}"), TOL);
    }
    e0.check("life table e0 (forward sum of Lx, as LCEoKtC)", TOL);
}

#[test]
fn finish_bx_matches_r() {
    let t = load("mortcast_finish_bx.csv");
    let mut m = MaxDiff::default();
    for (_, rows) in groups(&t, &["case"]) {
        let mut bx: Vec<f64> = rows.iter().map(|&i| t.f(i, "input")).collect();
        let ages: Vec<i32> = (0..bx.len() as i32).collect();
        finish_bx(&mut bx, &ages).unwrap();
        for (j, &i) in rows.iter().enumerate() {
            m.add(i, bx[j], t.f(i, "output"));
        }
    }
    m.check(".finish.bx", 0.0);
}

/// The fixture's rate matrices, by case: (male, female).
fn inputs() -> BTreeMap<String, (RateMatrix, RateMatrix)> {
    let t = load("mortcast_inputs.csv");
    let mut out = BTreeMap::new();
    for (key, rows) in groups(&t, &["case", "sex"]) {
        let mut ages: Vec<i32> = rows.iter().map(|&i| t.f(i, "age") as i32).collect();
        ages.dedup();
        let n_ages = rows.iter().filter(|&&i| t.s(i, "period") == "0").count();
        ages.truncate(n_ages);
        let values: Vec<f64> = rows.iter().map(|&i| t.f(i, "mx")).collect();
        let m = RateMatrix { ages, values };
        let e = out
            .entry(key[0].clone())
            .or_insert_with(|| (m.clone(), m.clone()));
        if key[1] == "male" {
            e.0 = m;
        } else {
            e.1 = m;
        }
    }
    out
}

fn ax_index(s: &str) -> AxIndex {
    if s == "last" {
        AxIndex::Last
    } else {
        AxIndex::All
    }
}

fn estimates() -> BTreeMap<String, CoherentLeeCarter> {
    let inp = inputs();
    let mut out = BTreeMap::new();
    for (case, (m, f)) in &inp {
        for axi in ["last", "all"] {
            out.insert(
                format!("{case} {axi}"),
                lileecarter_estimate(m, f, &ax_index(axi)).unwrap(),
            );
        }
    }
    out
}

#[test]
fn lee_carter_estimates_match_r() {
    let lcs = estimates();
    let t = load("mortcast_lc_age.csv");
    let names = ["ax_f", "ax_m", "sexbx_f", "sexbx_m", "bx", "ubx"];
    let mut m: Vec<MaxDiff> = names.iter().map(|_| MaxDiff::default()).collect();
    for (key, rows) in groups(&t, &["case", "ax_index"]) {
        let lc = &lcs[&format!("{} {}", key[0], key[1])];
        assert_eq!(lc.nx, t.f(rows[0], "nx") as i32);
        let cols = [
            &lc.female.ax,
            &lc.male.ax,
            &lc.female.sex_bx,
            &lc.male.sex_bx,
            &lc.bx,
            &lc.ultimate_bx,
        ];
        for (j, &i) in rows.iter().enumerate() {
            assert_eq!(lc.ages[j], t.f(i, "age") as i32);
            for c in 0..names.len() {
                m[c].add(i, cols[c][j], t.f(i, names[c]));
            }
        }
    }
    for (c, name) in names.iter().enumerate() {
        m[c].check(&format!("lileecarter.estimate {name}"), TOL);
    }
    let t = load("mortcast_lc_period.csv");
    let mut kf = MaxDiff::default();
    let mut km = MaxDiff::default();
    for (key, rows) in groups(&t, &["case", "ax_index"]) {
        let lc = &lcs[&format!("{} {}", key[0], key[1])];
        for (j, &i) in rows.iter().enumerate() {
            kf.add(i, lc.female.kt[j], t.f(i, "kt_f"));
            km.add(i, lc.male.kt[j], t.f(i, "kt_m"));
        }
    }
    kf.check("lileecarter.estimate kt (female)", TOL);
    km.check("lileecarter.estimate kt (male)", TOL);
}

#[test]
fn rotation_matches_r() {
    let lcs = estimates();
    let t = load("mortcast_rotate.csv");
    let mut m = MaxDiff::default();
    for (key, rows) in groups(&t, &["case"]) {
        let lc = &lcs[&key[0]];
        let mut e0: Vec<f64> = Vec::new();
        for &i in &rows {
            let e = t.f(i, "e0");
            if e0.last() != Some(&e) {
                e0.push(e);
            }
        }
        let b = rotate_leecarter(&lc.bx, &lc.ultimate_bx, &e0, &Rotation::default()).unwrap();
        assert_eq!(b.len(), rows.len());
        for (j, &i) in rows.iter().enumerate() {
            m.add(i, b[j], t.f(i, "bxt"));
        }
    }
    m.check("rotate.leecarter", TOL);
    assert!(matches!(
        rotate_leecarter(&[0.5, 0.5], &[0.5, 0.5], &[f64::NAN], &Rotation::default()),
        Err(MortcastError::RotationE0 { .. })
    ));
}

#[test]
fn mortcast_matches_r() {
    let lcs = estimates();
    let tt = load("mortcast_targets.csv");
    let tm = load("mortcast_pred.csv");
    let tl = load("mortcast_pred_lt.csv");
    let mx_rows = groups(&tm, &["case", "sex"]);
    let lt_rows = groups(&tl, &["case", "sex"]);
    let mut d_mx = MaxDiff::default();
    let mut d_lx = MaxDiff::default();
    let mut d_nlx = MaxDiff::default();
    let mut d_sr = MaxDiff::default();
    let mut d_k = MaxDiff::default();
    let mut d_e0 = MaxDiff::default();
    let mut n_unmet = 0;
    let mut n_status = [0usize; 3];
    for (key, rows) in groups(&tt, &["case"]) {
        let case = &key[0];
        let lc = &lcs[tt.s(rows[0], "lc")];
        let e0f: Vec<f64> = rows.iter().map(|&i| tt.f(i, "e0f")).collect();
        let e0m: Vec<f64> = rows.iter().map(|&i| tt.f(i, "e0m")).collect();
        let opts = MortcastOptions {
            rotate: tt.s(rows[0], "rotate") == "TRUE",
            a0rule: if tt.s(rows[0], "a0rule") == "ak" {
                A0Rule::AndreevKingkade
            } else {
                A0Rule::CoaleDemeny
            },
            constrain_all_ages: tt.s(rows[0], "constrain_all") == "TRUE",
            unreachable: UnreachableTarget::Report,
            ..Default::default()
        };
        let p = mortcast(&e0m, &e0f, lc, &opts).unwrap();
        // the ranges of k
        let bxt = if opts.rotate {
            let mean: Vec<f64> = e0f.iter().zip(&e0m).map(|(f, m)| (f + m) / 2.0).collect();
            rotate_leecarter(&lc.bx, &lc.ultimate_bx, &mean, &Rotation::default()).unwrap()
        } else {
            lc.bx.repeat(e0f.len())
        };
        let (klf, kuf) = kranges(&bxt, &lc.female.ax);
        let (klm, kum) = kranges(&bxt, &lc.male.ax);
        for (j, &i) in rows.iter().enumerate() {
            d_k.add(i, klf[j], tt.f(i, "kl_f"));
            d_k.add(i, kuf[j], tt.f(i, "ku_f"));
            d_k.add(i, klm[j], tt.f(i, "kl_m"));
            d_k.add(i, kum[j], tt.f(i, "ku_m"));
            d_e0.add(i, p.female.e0[j], tt.f(i, "reached_f"));
            d_e0.add(i, p.male.e0[j], tt.f(i, "reached_m"));
        }
        let unmet = p.shortfall.as_ref().unwrap();
        n_unmet += unmet.len();
        if !unmet.is_empty() {
            eprintln!(
                "{case}: {} targets not met, e.g. {} period {} target {:.3} reached {:.3}",
                unmet.len(),
                unmet[0].sex.name(),
                unmet[0].period,
                unmet[0].target,
                unmet[0].reached
            );
        }
        for (sex, f) in [("female", &p.female), ("male", &p.male)] {
            let (_, r) = mx_rows
                .iter()
                .find(|(k, _)| k[0] == *case && k[1] == sex)
                .unwrap();
            assert_eq!(r.len(), f.mx.len(), "{case} {sex}");
            for (j, &i) in r.iter().enumerate() {
                d_mx.add(i, f.mx[j], tm.f(i, "mx"));
            }
            if let Some((_, r)) = lt_rows.iter().find(|(k, _)| k[0] == *case && k[1] == sex) {
                assert_eq!(r.len(), f.nlx.len(), "{case} {sex}");
                for (j, &i) in r.iter().enumerate() {
                    d_lx.add(i, f.lx[j], tl.f(i, "lx"));
                    d_nlx.add(i, f.nlx[j], tl.f(i, "Lx"));
                    d_sr.add(i, f.sr[j], tl.f(i, "sr"));
                }
            }
            for s in &f.status {
                match s {
                    TargetStatus::Met => n_status[0] += 1,
                    TargetStatus::AboveCeiling => n_status[1] += 1,
                    TargetStatus::BelowFloor => n_status[2] += 1,
                }
            }
            for (j, s) in f.status.iter().enumerate() {
                if *s == TargetStatus::Met {
                    let target = if sex == "female" { e0f[j] } else { e0m[j] };
                    assert!((f.e0[j] - target).abs() <= 0.01, "{case} {sex} {j}");
                }
            }
        }
    }
    eprintln!(
        "{n_unmet} unmet targets in all (MortCast issue #7); targets met {}, above the ceiling {}, \
         below the floor {}",
        n_status[0], n_status[1], n_status[2]
    );
    d_k.check(".kranges kl, ku", TOL);
    d_mx.check("mortcast mx", TOL);
    d_lx.check("mortcast lx", TOL);
    d_nlx.check("mortcast Lx", TOL);
    d_sr.check("mortcast sr", TOL);
    d_e0.check("mortcast e0 reached (colSums of Lx)", TOL);
}

#[test]
fn issue7_ceiling_is_reported() {
    let lcs = estimates();
    let lc = &lcs["issue7 last"];
    let e0f: Vec<f64> = (0..21).map(|i| 55.0 + i as f64).collect();
    let e0m: Vec<f64> = e0f.iter().map(|e| e - 4.0).collect();
    let mut opts = MortcastOptions::mortcast_defaults();
    let a = mortcast(&e0m, &e0f, lc, &opts).unwrap();
    assert!(a.shortfall.is_none());
    opts.unreachable = UnreachableTarget::Report;
    let b = mortcast(&e0m, &e0f, lc, &opts).unwrap();
    assert_eq!(a.female.mx, b.female.mx);
    let s = b.shortfall.unwrap();
    assert!(!s.is_empty());
    let worst = s
        .iter()
        .map(|s| s.target - s.reached)
        .fold(0.0f64, f64::max);
    eprintln!(
        "issue #7 example: {} unmet targets, largest shortfall {worst:.3} years",
        s.len()
    );
    assert!(worst > 5.0);
    opts.unreachable = UnreachableTarget::Error;
    assert!(matches!(
        mortcast(&e0m, &e0f, lc, &opts),
        Err(MortcastError::Unreachable { .. })
    ));
}

#[test]
fn bad_rates_are_refused_with_the_cell() {
    let inp = inputs();
    let (m, f) = &inp["synth"];
    let t = load("mortcast_errors.csv");
    for i in 0..t.len() {
        assert_eq!(
            t.s(i, "message"),
            "missing value where TRUE/FALSE needed",
            "R's error changed"
        );
    }
    for v in [0.0, f64::NAN, -1e-4, f64::INFINITY] {
        let mut bad = f.clone();
        bad.values[4 * bad.ages.len() + 10] = v;
        for axi in [AxIndex::Last, AxIndex::All] {
            match lileecarter_estimate(m, &bad, &axi) {
                Err(MortcastError::Rate {
                    sex, age, period, ..
                }) => {
                    assert_eq!((sex.as_str(), age, period), ("female ", 10, 4));
                }
                other => panic!("{v}: {other:?}"),
            }
        }
    }
    // constant rates: k_t is zero in every period, b_x 0/0
    let flat = RateMatrix {
        ages: (0..5).collect(),
        values: vec![0.01; 15],
    };
    assert!(matches!(
        leecarter_estimate(&flat, &AxIndex::All),
        Err(MortcastError::BxUndefined { .. })
    ));
}

/// The fixture's low and high targets reach both retries of `LC` (the range of k moved outward
/// after `LCEoKtC` returns -1 or 1): checked here from the e0 at the first bounds.
#[test]
fn fixtures_reach_both_retries() {
    use lifex_core::lifetable::{life_table_1y, sum_c};
    let lcs = estimates();
    let e0_at = |lc: &CoherentLeeCarter, ax: &[f64], bx: &[f64], k: f64, sex: Sex| {
        let mx: Vec<f64> = ax.iter().zip(bx).map(|(a, b)| (a + b * k).exp()).collect();
        sum_c(&life_table_1y(sex, &mx, A0Rule::AndreevKingkade).nlx[..lc.ages.len()])
    };
    let tt = load("mortcast_targets.csv");
    let (mut below, mut above) = (0, 0);
    for i in 0..tt.len() {
        let case = tt.s(i, "case");
        if !(case == "p_low" || case == "p_mlt1y" || case == "p_synth_rot") {
            continue;
        }
        let lc = &lcs[tt.s(i, "lc")];
        let mean = (tt.f(i, "e0f") + tt.f(i, "e0m")) / 2.0;
        let bxt = rotate_leecarter(&lc.bx, &lc.ultimate_bx, &[mean], &Rotation::default()).unwrap();
        let ax = &lc.female.ax;
        let target = tt.f(i, "e0f");
        if target < e0_at(lc, ax, &bxt, tt.f(i, "kl_f"), Sex::Female) {
            below += 1;
        }
        if target > e0_at(lc, ax, &bxt, tt.f(i, "ku_f"), Sex::Female) {
            above += 1;
        }
    }
    eprintln!("female targets below e0 at kl: {below}; above e0 at ku: {above}");
    assert!(below > 0 && above > 0);
}
