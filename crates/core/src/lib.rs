//! lifex-core: a port of bayesLife 5.3-1's annual e0 model.
//!
//! The modules mirror bayesLife's code: [`dl`] the double-logistic and the log-densities,
//! [`spread`] the spread table, [`data`] the data preparation, [`options`] the priors and
//! settings, [`samplers`] the slice sampler and truncated draws, [`mcmc`] the sweep and chains,
//! [`nmath`] R's normal and gamma functions, [`rng`] the random streams; [`mortcast`] MortCast
//! 2.8-0's coherent rotated Lee-Carter projection and [`lifetable`] its life tables;
//! [`raftery`] coda's Raftery-Lewis diagnostic and bayesLife's `e0.diagnose`.  This crate does no
//! input or output.

/// lifex-core's version (the workspace's).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub mod data;
pub mod diagnostics;
pub mod dl;
pub mod extra;
pub mod forecast;
pub mod gap;
pub mod geweke;
pub mod lifetable;
pub mod mcmc;
pub mod mortcast;
pub mod nlm;
pub mod nmath;
pub mod options;
pub mod projection;
pub mod raftery;
pub mod rlinalg;
pub mod rng;
pub mod rrng;
pub mod samplers;
pub mod spread;
