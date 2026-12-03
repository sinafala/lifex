//! The spread of the annual gains: bayesLife's `loess_sd` table and `loess.lookup()`.
//!
//! bayesLife models the standard deviation of a country's annual gain in e0 as omega times a
//! fixed function s(e0) of the level, tabulated in its `loess_sd` data set (1,551 points).  The
//! table is bayesLife 5.3-1's own data (GPL-3), stored in `data/loess_sd.csv`.

use std::sync::OnceLock;

/// The table's break points `x` (increasing) and values `y`.
pub struct SpreadTable {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

static TABLE: OnceLock<SpreadTable> = OnceLock::new();

/// bayesLife's `loess_sd` table.
pub fn table() -> &'static SpreadTable {
    TABLE.get_or_init(|| {
        let text = include_str!("../data/loess_sd.csv");
        let mut x = Vec::with_capacity(1551);
        let mut y = Vec::with_capacity(1551);
        for (i, line) in text.lines().enumerate().skip(1) {
            let mut parts = line.split(',');
            let mut next = || -> f64 {
                let field = parts
                    .next()
                    .unwrap_or_else(|| panic!("loess_sd.csv line {}: missing field", i + 1));
                field
                    .trim_matches('"')
                    .parse()
                    .unwrap_or_else(|e| panic!("loess_sd.csv line {}: {e}", i + 1))
            };
            x.push(next());
            y.push(next());
        }
        assert!(
            x.windows(2).all(|w| w[0] < w[1]),
            "loess_sd.csv: x must increase"
        );
        SpreadTable { x, y }
    })
}

/// The 1-based interval code of `cut(value, x, labels = FALSE, include.lowest = TRUE)`, as R's
/// `.bincode` computes it: `i` such that `x[i] < value <= x[i + 1]`, with `value == x[1]` in the
/// first interval; `None` (R's `NA`) outside the table or for NaN.
pub fn interval(breaks: &[f64], value: f64) -> Option<usize> {
    let n = breaks.len();
    if n < 2 || value.is_nan() || value < breaks[0] || value > breaks[n - 1] {
        return None;
    }
    if value == breaks[0] {
        return Some(1);
    }
    // the first break that is >= value; it is the right end of value's interval
    let j = breaks.partition_point(|&b| b < value);
    Some(j)
}

/// `loess.lookup(value)`: the spread s(e0) at a level, `None` outside the table.  bayesLife finds
/// the interval with `cut()`, which sorts the 1,551 break points at every call (bayesLife issue
/// #16, <https://github.com/PPgp/bayesLife/issues/16>); a binary search gives the same interval.
pub fn lookup(value: f64) -> Option<f64> {
    let t = table();
    interval(&t.x, value).map(|i| t.y[i - 1])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_has_bayeslife_shape() {
        let t = table();
        assert_eq!(t.x.len(), 1551);
        assert_eq!(t.x[0], 0.0);
        assert_eq!(*t.x.last().unwrap(), 999.0);
    }

    #[test]
    fn interval_edges() {
        let b = [0.0, 1.0, 2.0, 3.0];
        assert_eq!(interval(&b, 0.0), Some(1));
        assert_eq!(interval(&b, 0.5), Some(1));
        assert_eq!(interval(&b, 1.0), Some(1));
        assert_eq!(interval(&b, 1.0000001), Some(2));
        assert_eq!(interval(&b, 3.0), Some(3));
        assert_eq!(interval(&b, 3.1), None);
        assert_eq!(interval(&b, -0.1), None);
        assert_eq!(interval(&b, f64::NAN), None);
    }
}
