# lifex

lifex is an independent port, written in Rust, of three R methods for projecting life
expectancy and mortality:

* the annual model of female life expectancy at birth (e0) in **bayesLife 5.3-1**, a Bayesian
  hierarchical model in which each country's annual gain in e0 is a double-logistic function of
  its level;
* bayesLife's **joint female-male gap model**, which projects male e0 from female e0;
* **`mortcast()` of MortCast 2.8-0**, which turns projected e0 into age-specific mortality rates
  by a coherent rotated Lee-Carter model.

It is one program, `lifex`, that needs no R. It reproduces the R packages as published, gives the
same estimates as R (the deterministic parts to the last bit; the sampler with the same
transition kernel, so that with R's random numbers, which lifexR can give it, its chains are R's
draw for draw), and runs much faster: the sampler 22 to 32 times R's speed on one thread and 57 to 83 times
on four (`docs/parity-report.md`).

**lifex is not bayesLife.** It is not part of bayesLife or MortCast, it is not endorsed by their
authors, and its errors are its own. Please report problems with lifex to lifex
(<https://github.com/sinafala/lifex/issues>, or the maintainer, work@samclark.net), not to the
authors of bayesLife or MortCast.

**Status.** Version 0.1 is the first release for users other than the MDMx project, for which
lifex was written. Its parity with R is documented (`docs/parity-report.md`); versions stay below
1.0 until bayesLife's maintainer has seen lifex and the repository is public.

**What it does not do:** the five-year model; the WPP data packages (you give lifex your own e0
file, in bayesLife's `my.e0.file` layout or a long CSV); bayesLife's plots and `.rda` files.
`docs/fidelity.md` lists the details.

## For R users: lifexR

lifexR is an R package, in `r/lifexR/`, that runs R scripts written for bayesLife's annual model
with lifex doing the computing: bayesLife's own R code reads the data and writes every file, so
bayesLife's readers, plots and tables work on its runs, and `library(lifexR)` in place of
`library(bayesLife)` is the only change a script needs (with `annual = TRUE` if it did not have
it). The releases page has its packages (with the program's archives up to 0.1.1; since then in
releases of their own, tagged `lifexR-v<version>`): a binary package for macOS on Apple Silicon and
for Windows (x86_64), for each R version it is built for
(`lifexR_<version>-R4.6-macos-arm64.tgz` and `lifexR_<version>-R4.6-windows-x64.zip` for R 4.6),
which installs without Rust, and the source package (`lifexR_<version>.tar.gz`), which builds
with Rust installed. `r/lifexR/README.md` has the details; `docs/overview.md` says in one page
what lifex and lifexR are and are not.

## Install

Download the archive for your system from the releases page (macOS on Apple Silicon or Intel,
Linux x86_64, Windows x86_64), unpack it and run `./lifex --version`. On macOS, remove the
quarantine of a browser download once: `xattr -d com.apple.quarantine lifex`. With Rust:
`cargo install --git https://github.com/sinafala/lifex --tag v0.1.1 lifex-cli`, or build it from
a clone ("Building and testing", below). `docs/guide.md`, section 2, has the details. The
examples below call the program `lifex`: from the unpacked folder that is `./lifex` (`lifex.exe`
on Windows), or put the folder on your `PATH`.

## A five-minute run

The folder `examples/wpp2019/` holds female and male e0 of 180 countries, 1950-2020, from the
wpp2019 R package (interpolated to single years as bayesLife does), and a settings file for a
short run:

```sh
lifex check --config examples/wpp2019/run.toml    # what bayesLife's preparation makes of the data
lifex run --config examples/wpp2019/run.toml      # fit, diagnose, project female and male e0 to 2100
```

The results are in `examples/wpp2019/wpp2019.output/`: `predictions/female/quantiles.csv` and
`predictions/male/quantiles.csv` (bayesLife's 17 quantiles by country and year), the chains, the
diagnostics, the gap model's estimates, and `manifest.json`, which records every setting, seed and
input of the run.

The same steps one at a time follow bayesLife's functions:

```text
lifex fit       --config run.toml      run.e0.mcmc
lifex continue  --run DIR --iter N     continue.e0.mcmc
lifex extra     --run DIR              run.e0.mcmc.extra
lifex diagnose  --run DIR              e0.diagnose
lifex predict   --run DIR              e0.predict (with the male projection)
lifex gap       estimate|predict       e0.jmale.estimate, e0.jmale.predict
lifex mortcast  DIR                    MortCast's lileecarter.estimate and mortcast
lifex check     --e0 FILE              what bayesLife's preparation would do with a file
```

## Documentation

* `docs/overview.md`: lifex and lifexR on one page, what they are and are not.
* `docs/performance.md`: bayesLife, lifexR and lifex compared on wpp2019 at bayesLife's default
  length: the times, the same-seed runs and the spread between seeds.
* `docs/guide.md`: the user's guide: installing, a first run, your own data, the settings file,
  every command, convergence, reproducibility, the fixes, comparing with R.
* `docs/formats.md`: every input and output file, column by column.
* `docs/fidelity.md`: what lifex reproduces exactly, on which systems and how it is checked; the
  fixes; the deliberate differences and what is not ported.
* `docs/parity-report.md`: the evidence, on public and on the MDMx project's data.
* `docs/upstream-issues.md`: the issues reported to bayesLife, bayesTFR, MortCast and snowFT, and
  what lifex does about each.
* `CHANGELOG.md`: what changed in each release.
* `THIRD-PARTY-LICENSES.md`: the Rust crates the program is built from, with their licences.
* `lifex --help`, and `lifex <command> --help`.

## Faithful by default

By default lifex reproduces bayesLife 5.3-1, bayesTFR 7.4-5 and MortCast 2.8-0 as published,
including their known problems. Each problem lifex can fix is a named option, off by default and
tied to the issue reported upstream (`--fix lower_bound`, `--fix gap_ref_year=1960`, ...);
`--profile mdmx` turns on the set the MDMx project uses. Every fix in force is recorded in the
run's manifest.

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

lifex follows the code of bayesLife 5.3-1, bayesTFR 7.4-5 (which prepares bayesLife's data and
diagnoses its chains) and MortCast 2.8-0 as published on CRAN, function by function; each Rust
function names the R or C function it mirrors. So that the deterministic parts agree with R to
rounding, lifex also ports the code that bayesLife relies on: hett 0.3-3's `tlm` (Julian Taylor,
GPL ≥ 2), which fits the gap model; coda 0.19-4.1's `raftery.diag`, `gelman.diag` and
`effectiveSize` (GPL ≥ 2); and from R 4.5.3 (R Core Team, GPL ≥ 2) the normal and gamma functions
of its `nmath` library, its random number generators, `nlm`, the least squares of `lm.fit` with
the LINPACK and reference BLAS routines R ships, and `ar.yw`. `NOTICE` lists what comes from each,
its copyright holders and its licence.

## Authors and contributors

| Person | Roles | Affiliation, ORCID, contact |
|---|---|---|
| Samuel J. Clark | author, maintainer, copyright holder (aut, cre, cph) | Department of Sociology, The Ohio State University; ORCID [0000-0002-4929-6231](https://orcid.org/0000-0002-4929-6231); work@samclark.net |
| Hana Sevcikova, Adrian Raftery, Jennifer Chunn | copyright holders of the bayesLife code lifex ports (cph); not involved in lifex | the authors of bayesLife 5.3-1 |
| Hana Sevcikova, Nan Li, Patrick Gerland | copyright holders of the MortCast code lifex ports (cph); not involved in lifex | the authors of MortCast 2.8-0 |
| Hana Sevcikova, Leontine Alkema, Peiran Liu, Adrian Raftery, Bailey Fosdick, Patrick Gerland | copyright holders of the bayesTFR code lifex ports (cph); not involved in lifex | the authors of bayesTFR 7.4-5 |
| Julian Taylor | copyright holder of the hett code lifex ports (cph); not involved in lifex | the author of hett 0.3-3 |
| Martyn Plummer, Nicky Best, Kate Cowles, Karen Vines, Deepayan Sarkar, Douglas Bates, Russell Almond, Arni Magnusson | copyright holders of the coda code lifex ports (cph); not involved in lifex | the authors of coda 0.19-4.1 |
| The R Core Team; Ross Ihaka, Robert Gentleman, The R Foundation, Saikat DebRoy, Makoto Matsumoto, Takuji Nishimura, B.D. Ripley, the Royal Statistical Society | copyright holders of the R code lifex ports (cph); not involved in lifex | R 4.5.3, as its source files name them (`NOTICE` lists the files) |
| The University of Tennessee and The University of Tennessee Research Foundation, The University of California Berkeley, The University of Colorado Denver | copyright holders of the reference BLAS routines lifex ports (cph), under LAPACK's licence (in `NOTICE`); not involved in lifex | the reference BLAS as R 4.5.3 ships it |

The roles are R's (aut, cre, cph). The names are as the packages' DESCRIPTION files and R's
source files give them. How to cite lifex: `CITATION.cff`.

Developed with the assistance of Claude (Anthropic) as a research assistant; every scientific
decision is the author's, and the author reviewed everything it produced.

## Licence

GPL-3 (see `LICENSE`); the copyright notice, the authors of the code lifex derives from and their
licences are in `NOTICE`. lifex is a translation of GPL-3 code, so it is GPL-3 too; the code it
ports under GPL ≥ 2 and LAPACK's modified BSD licence (the reference BLAS routines) is compatible
with GPL-3, and `NOTICE` reproduces LAPACK's licence as it asks. The spread table
in `crates/core/data/loess_sd.csv` is bayesLife's `loess_sd` data set (GPL-3). The test fixtures in
`fixtures/` and the example in `examples/wpp2019/` hold values computed by the R packages from the
`wpp2019` data package (United Nations Population Division, *World Population Prospects 2019*),
licensed CC BY 3.0 IGO; see `fixtures/README.md` and `examples/wpp2019/README.md`.

## How it is checked

Correctness comes first, at four levels:

* **Exact tests** of every deterministic piece (the data preparation, the densities, the double
  logistic, the spread look-up, the projections, the gap model, MortCast, the diagnostics, the
  summaries of a prediction) against fixtures written by the installed R packages (`fixtures/`).
* **Step tests:** each sampler step, applied to exact draws from a target whose answer is known,
  must leave that target unchanged.
* **Geweke's joint-distribution test** of the whole sweep on synthetic data.
* **Statistical parity** with R bayesLife's own chains, judged against how much R differs from
  itself with another seed (`docs/parity-report.md`).

lifex cannot reproduce R's chains draw for draw in its normal runs: its random numbers come from
its own generators (a ChaCha20 stream per chain and per country, so that the results do not depend
on the number of threads). With R's generators (the replay mode, a development command) it does.

## Layout

| Path | What it holds |
|---|---|
| `crates/core` | The model, the samplers, the random streams, the chains, the projections, the gap model, MortCast, the diagnostics; no input or output |
| `crates/io` | Reading e0 files in bayesLife's layout and per-country bounds, R's chains, MortCast's work folders |
| `crates/cli` | The `lifex` program: its settings, run folder and commands |
| `examples/` | A run on wpp2019 |
| `fixtures/` | The R scripts that write the test fixtures, and the fixtures |
| `bench/` | Scripts for benchmarks and parity checks run locally, outside the repository's data |
| `docs/` | The guide, the formats, the fidelity notes, the parity report and the records of the work |

## Building and testing

With Rust 1.100.1 (pinned in `rust-toolchain.toml`):

```sh
cargo build --release      # the program is target/release/lifex
cargo test --workspace
```

To regenerate the fixtures (R 4.5.3 with bayesLife 5.3-1 and wpp2019; `fixtures/README.md`):

```sh
Rscript --vanilla fixtures/make_fixtures.R
```

## Dependencies, and why each one

lifex keeps to a few widely used, actively maintained crates, all under MIT or Apache-2.0 licences,
which are compatible with GPL-3:

* **rand, rand_chacha, rand_distr:** seedable random number generators; every chain, and every
  country within a chain, draws from its own ChaCha20 stream.
* **rayon:** chains, and the countries of an iteration, in parallel threads.
* **csv:** reading and writing CSV files.
* **serde, serde_json, toml:** the settings file and the run's manifest.
* **sha2:** the SHA-256 of a run's inputs, recorded in its manifest.
* **flate2:** the compressed trajectory files.
* **clap:** the command line.
* **thiserror:** error types, so that every failure is reported and none is silently ignored.

## Data

No data from the Human Mortality Database, from the MDMx project's data folders or from UNAIDS
is, or will be, held in this repository, including values derived from them. Benchmarks on such
data run locally and read their inputs at run time. The public test set is the `wpp2019` data
bundled with bayesLife.
