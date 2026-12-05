//! What this build of lifex is: its version, commit, compiler and target, and the versions of the
//! R packages it mirrors.  `lifex --version` prints it and every run's `manifest.json` records it.

use serde::{Deserialize, Serialize};

/// lifex's version (the workspace's).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// The commit lifex was built from ("-modified" if the tree had uncommitted changes).
pub const COMMIT: &str = env!("LIFEX_COMMIT");
/// `rustc --version` of the compiler that built it.
pub const RUSTC: &str = env!("LIFEX_RUSTC");
/// The target triple it was built for.
pub const TARGET: &str = env!("LIFEX_TARGET");
/// The upstream versions lifex reproduces.
pub const UPSTREAM: &str = "bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0";

/// `lifex --version`.
pub const LONG_VERSION: &str = concat!(
    env!("CARGO_PKG_VERSION"),
    " (commit ",
    env!("LIFEX_COMMIT"),
    ")\nmirrors bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0\nbuilt with ",
    env!("LIFEX_RUSTC"),
    " for ",
    env!("LIFEX_TARGET"),
);

/// The build, as a run's manifest records it.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct BuildInfo {
    pub version: String,
    pub commit: String,
    pub rustc: String,
    pub target: String,
    pub os: String,
    pub arch: String,
    pub upstream: String,
}

impl BuildInfo {
    pub fn current() -> Self {
        BuildInfo {
            version: VERSION.to_string(),
            commit: COMMIT.to_string(),
            rustc: RUSTC.to_string(),
            target: TARGET.to_string(),
            os: std::env::consts::OS.to_string(),
            arch: std::env::consts::ARCH.to_string(),
            upstream: UPSTREAM.to_string(),
        }
    }
}
