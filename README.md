# lifex

lifex is an independent port, written in Rust, of the parts of three R methods that the MDMx
project uses:

* the annual model of female life expectancy at birth (e₀) in **bayesLife 5.3-1**, a Bayesian
  hierarchical model in which each country's annual gain in e₀ is a double-logistic function of
  its level;
* bayesLife's **joint female–male gap model**, which projects male e₀ from female e₀;
* **`mortcast()` of MortCast 2.8-0**, which turns projected e₀ into age-specific mortality rates
  by a rotated Lee–Carter model.

The aim is the same estimates as R, much faster, with reproducible random streams, threads and no
R at run time.

**Status: in development.** Nothing here is ready for use in research; R bayesLife remains the
reference. The annual female e0 model, its continuation and convergence loop, the added
populations, the projections, the gap model, MDMx's final forecast, MortCast's coherent rotated
Lee-Carter schedules and the Raftery-Lewis diagnostic are ported and checked against R
(`docs/parity-report.md`; the records are `docs/phase-1.md` and `docs/phase-2.md`).

**lifex is not bayesLife.** It is not part of bayesLife or MortCast, it is not endorsed by their
authors, and its errors are its own. Please do not report problems with lifex to the authors of
bayesLife or MortCast.

## The methods and the original software

bayesLife is by Hana Ševčíková, Adrian Raftery and Jennifer Chunn (GPL-3); MortCast is by Hana
Ševčíková, Nan Li and Patrick Gerland (GPL ≥ 2); both are maintained by Hana Ševčíková and
published on CRAN (<https://bayespop.csss.washington.edu>). The methods are described in:

* Raftery, A. E., Chunn, J. L., Gerland, P. and Ševčíková, H. (2013). Bayesian probabilistic
  projections of life expectancy for all countries. *Demography* 50(3), 777–801.
  doi:10.1007/s13524-012-0193-x
* Raftery, A. E., Lalic, N. and Gerland, P. (2014). Joint probabilistic projection of female and
  male life expectancy. *Demographic Research* 30, 795–822.
* Ševčíková, H., Li, N., Kantorová, V., Gerland, P. and Raftery, A. E. (2016). Age-specific
  mortality and fertility rates for probabilistic population projections. In R. Schoen (ed.),
  *Dynamic Demographic Analysis*, 285–310. Springer. doi:10.1007/978-3-319-26603-9_15

lifex follows the code of bayesLife 5.3-1, bayesTFR 7.4-5 (which prepares bayesLife's data) and
MortCast 2.8-0 as published on CRAN, function by function; each Rust function names the R or C
function it mirrors. The normal distribution and density functions are ported from R 4.5.3's
`nmath` library (R Core Team, GPL ≥ 2), so that the deterministic parts agree with R to rounding.

## Licence

GPL-3 (see `LICENSE`). lifex is a translation of GPL-3 code, so it is GPL-3 too. The spread table
in `crates/core/data/loess_sd.csv` is bayesLife's `loess_sd` data set (GPL-3). The test fixtures in
`fixtures/` hold values computed by the R packages from the `wpp2019` data package (United Nations
Population Division, *World Population Prospects 2019*), licensed CC BY 3.0 IGO; see
`fixtures/README.md`.

## What is ported, and how it is checked

The work follows a staged plan with a stop rule:

1. **Prototype.** The data preparation, the full MCMC sweep, chains, and a benchmark against R at
   equal iterations.
2. **The model as used.** Continuation and convergence checks, extra populations, projection, the
   gap model, MortCast, diagnostics, and statistical parity on real runs.
3. **Bindings and a release.** Python and R bindings, documentation, a first release.

Correctness comes first, at four levels:

* **Exact tests** of every deterministic piece (the double-logistic function, the log-densities,
  the spread look-up, the data preparation) against fixtures written by the installed R packages
  (`fixtures/make_fixtures.R`).
* **Step tests:** each sampler step, applied to exact draws from a target whose answer is known,
  must leave that target unchanged.
* **Geweke's joint-distribution test** of the whole sweep on synthetic data.
* **Statistical parity** with R bayesLife's own chains, judged against how much R differs from
  itself with another seed.

lifex cannot reproduce R's chains draw for draw: its random numbers come from different
generators. It reproduces bayesLife's algorithm (the same samplers, in the same order, with the
same bounds and rules), so its chains have the same distribution.

## Layout

| Path | What it holds |
|---|---|
| `crates/core` | The model, the samplers, the random streams and the chains; no input or output |
| `crates/io` | Reading e₀ files in bayesLife's layout, writing chains |
| `crates/cli` | The `lifex` program |
| `fixtures/` | The R script that writes the test fixtures, and the fixtures |
| `bench/` | Scripts for benchmarks and parity checks run locally, outside the repository's data |

## Building and testing

With Rust 1.100.1 (pinned in `rust-toolchain.toml`):

```
cargo build --release
cargo test --workspace
```

To regenerate the fixtures (R with bayesLife 5.3-1 and wpp2019 installed):

```
Rscript --vanilla fixtures/make_fixtures.R
```

## Dependencies, and why each one

The core keeps to a few widely used, actively maintained crates, all under MIT or Apache-2.0
licences, which are compatible with GPL-3:

* **rand, rand_chacha, rand_distr:** seedable random number generators. Every chain, and every
  country within a chain, draws from its own ChaCha20 stream, so the results do not depend on the
  number of threads. `rand_distr` provides the exponential, normal and gamma draws.
* **rayon:** the countries of one MCMC iteration are updated in parallel threads.
* **csv:** reading e₀ files and fixtures, and writing chains as CSV. Parquet output (and serde,
  for a JSON manifest) will be added later.
* **clap:** the command-line interface.
* **thiserror:** error types, so that every failure is reported and none is silently ignored.

The tests compare floating-point values with a small helper of their own, which reports the
largest relative difference from R and how many values are bit-identical.

## Data

No data from the Human Mortality Database, from MDMx's own data folders or from UNAIDS is, or will
be, held in this repository, including values derived from them. Benchmarks on such data run
locally and read their inputs at run time. The public test set is the `wpp2019` data bundled with
bayesLife.
