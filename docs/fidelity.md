# What lifex reproduces, and how it is checked

lifex is faithful by default: it reproduces bayesLife 5.3-1, bayesTFR 7.4-5 (which prepares
bayesLife's data and diagnoses its chains) and MortCast 2.8-0 as published on CRAN, function by
function, including their known problems. Each Rust function names the R or C function it
mirrors. Where lifex can fix a problem, the fix is a named option, off by default (section 3),
so that the default stays the reference for parity with R. The detailed evidence is in
`docs/parity-report.md`; the reported issues in `docs/upstream-issues.md`. Files named here that
the release archives do not include (the records `docs/phase-1.md` and `docs/phase-2.md`, the R
scripts in `fixtures/` that write the reference values, and lifex's source) are in the repository,
for developers.

## 1. What is exact, and where

"Exact" means equal to R's result to the last bit; "to R's 15 digits" means equal to the numbers R
writes to its files. The reference is R 4.5.3 on Apple Silicon (R's arm64 build, with its reference
BLAS), where R's C code fuses multiply-adds; lifex fuses them in the same places.

| Piece | Against R on Apple Silicon | How it is checked |
|---|---|---|
| The data preparation (gains, outliers, spread, bounds, supplemental data, constant variance, `country.overwrites`) | exact | the repository's tests on wpp2019 and synthetic files; all 68 of MDMx's stored runs |
| The options, priors and per-country bounds from `mcmc.options` | exact | tests against `e0mcmc.options()` with every setting changed |
| The densities, the double logistic, the spread look-up, R's `pnorm`, `dnorm`, `dgamma`, `lgamma` | exact | tests on grids written by R |
| The sampler | R's transition kernel, draw for draw: with R's own random numbers (the replay mode), lifex follows R's chains within R's 15 digits for 160,000 iterations of a real run | replay tests in CI; Geweke's joint-distribution test and step tests of every sampler step |
| The female projection, the choice of draws, the reconstructed years | exact | `e0.predict(seed = 9)` from R's chain: 9,300 trajectory values |
| `e0.predict`'s 17 quantiles, means and standard deviations | exact | 3,534 values from R's prediction (`fixtures/make_fixtures_cli.R`) |
| The gap model (`e0.jmale.estimate`: hett's `tlm`, R's `nlm`, LINPACK least squares) and the male projection | exact | wpp2019, every iteration and evaluation; MDMx's 48 HMD, 6 US and 11 WPP runs |
| `run.e0.mcmc.extra` | within R's 15 digits | replayed draw by draw with R's random numbers |
| Which populations a run and its extra step contain (include codes 0 to 3, `include.hiv.countries`) | identical | `fixtures/make_fixtures_cli.R` |
| `e0.diagnose` (coda's `raftery.diag` through bayesTFR) | exact | simulated series and R's chains; MDMx's 65 runs |
| MortCast's `lileecarter.estimate`, `mortcast`, life tables | exact | tests; 33 million rates of MDMx's runs |
| MDMx's final forecast from R's chains (`forecast-from-r`) | to R's 15 digits | all of MDMx's 65 distinct runs |
| A run continued in steps (`lifex continue`) against one run without a stop | identical, bit for bit (lifex's own streams) | the repository's tests (120 iterations against 60 + 60 on wpp2019); 30,000 against 20,000 + 10,000 on wpp2019, 3 chains, every stored draw |
| A lifexR run continued in steps (`continue.e0.mcmc`, lifex's streams) against one run without a stop | identical: every trace file byte for byte, the chains, the meta and the streams' file | lifexR's `test-continuation.R` on wpp2019, 2 chains: 30 iterations against 12 + 9 + 9 (two R sessions, 1 and 3 threads) and against 12 + 18 chain by chain (`chain.ids`); lifex-core's `a_chain_resumed_at_its_stream_positions_is_one_run_without_a_stop` |

**On Intel Macs, Linux and Windows** the same tests run in CI. A few functions take `exp`, `log`
and `pow` from the system's mathematical library, whose results can differ from Apple's in the
last bit, and R's arm64 build fuses multiply-adds that other builds may not; so some values differ
from the Apple Silicon reference by about 1e-16 relative, and the gap model's estimation, an
optimisation, by up to about 1e-6. lifex's own results are deterministic on each system. The Linux
binary uses the system's glibc, against which these tests run.

**lifex's own runs.** lifex draws its random numbers from its own generators (ChaCha20, a stream
per chain and per country, from the run's seed), not R's, so its chains are not R's chains draw
for draw. They follow the same transition kernel, so they have the same distribution: on MDMx's
48 HMD, 6 US and 3 WPP runs lifex's forecasts differ from R's stored forecasts no more than R's
own reruns with another seed do, and the evaluation's scores computed from lifex's forecasts move
no more than R's reruns move them (`docs/parity-report.md`, sections 6 and 9).

## 2. Faithful behaviours worth knowing

By default lifex does what bayesLife does, including:

* `start.year` drops earlier data without a message (bayesLife #15); `lifex check` says so.
* A projected female trajectory has no lower bound (bayesLife #9): one that falls below e0 0
  stops the prediction, or, in the year before its last projected year, leaves that last year
  NaN, and then the male projection stops. `docs/guide.md`, section 6 ("Trajectories that fall
  below e0 0"), describes every case and what lifex writes. Checked against R with R's generator
  (the repository's `fixtures/make_fixtures_negative.R`): 60 streams of
  `generate.e0.trajectory` (488 values, 19 NaN last years, 45 streams stopped where R stops) and
  an `e0.predict` with 17 NaN years (1,050 trajectory values and every summary bit-identical; the
  male projection stops at the same population); lifexR's error is `identical()` to bayesLife's
  (message and call, in bayesLife's `if` on the female year), and with `rng = "R"` so is R's
  generator after it (lifexR's `tests/testthat/test-negative.R`).
* The male projection fills the male years between a population's last male observation and the
  present year with the gap model's deterministic part, as bayesLife's `.do.jmale.predict` does,
  and stops, as bayesLife stops, at a population with more such years than the prediction
  projects: bayesLife weights each year it fills by a vector `W` with one value per projected
  year, so the weights beyond the projection are NA, the present year's gap is NA, and R stops at
  the population's first trajectory ("missing value where TRUE/FALSE needed", in the `while` that
  keeps a gap within its bounds). lifex stops at the same population, with R's message in its own;
  lifexR raises bayesLife's error itself (message and call). Checked against R (the repository's
  `fixtures/make_fixtures_male_imputation.R`, synthetic data): the stop at the same population
  after the same population's trajectories, and, with the fix `impute_male_beyond_projection`, 900
  male trajectory values bit-identical to bayesLife's with its weights extended to every year it
  fills (its own `e0.jmale.predict` with `adj.factors` of that length). Within the projection's
  length the weights are 1, so the years filled there are the same with or without the fix.
* The gap model's covariate year is 1953 (bayesLife #10), and its equation 1 cannot be fitted
  without female e0 above 75 (bayesLife #11); equation 2's sigma is missing without female e0
  above 83, and the prediction stops when a trajectory needs it.
* `run.e0.mcmc.extra` takes every chain's world draws from chain 1 (bayesLife #12), and with a file
  processes every population of the file that is not in the estimation, whether or not it was
  asked for (bayesLife #19).
* The truncated draws of `rnorm.trunc` and `rgamma.ltrunc` replace the tenth try by a bound
  (bayesLife #20); lifex counts each occurrence (`events` in the chains' state).
* The Raftery-Lewis diagnostic fails on a parameter constant in a chain and on short chains
  (bayesTFR #15), with bayesTFR's message.
* MortCast's a_x is the mean over every year of the rates, and a target e0 the schedule cannot
  reach gives the schedule at its bound, silently (MortCast #6, #7).
* `run.e0.mcmc.extra`'s thinning picks the posterior draws `round(seq(thin, total, by = thin /
  mcthin))`, from `thin` rather than from 1, and a `thin` above the number of draws stops, as R's
  `seq()` does.

## 3. The fixes

Each fix is a named option, off by default; `docs/guide.md`, section 9, shows how to turn them on
and which command each acts in. They are of two kinds, which the second column gives. Most are
**repairs**: the published code stops, or gives a missing value, where the model has an answer.
The others are **alternatives** to a choice the published model makes on purpose (the gap
model's covariate year, MortCast's a_x, stopping at a negative e0), offered because the MDMx
project needed them for its data, not because bayesLife's or MortCast's choice is wrong. The
command line calls them all fixes.

| Fix | Kind | Default (as R) | With the fix | Issue | MDMx (`--profile mdmx`) |
|---|---|---|---|---|---|
| `lower_bound=VALUE[:TRIES]` | repair | no lower bound (`docs/guide.md`, section 6, "Trajectories that fall below e0 0") | a year's error that would take female e0 below VALUE is redrawn, up to TRIES draws in all (default 50), then e0 is set to VALUE; the counts are reported | [bayesLife #9](https://github.com/PPgp/bayesLife/issues/9) | `0:50` |
| `stop_negative_e0` | alternative | a trajectory below 0 in the year before its last leaves its last year NaN (the same section) | the prediction stops there, as it does when a trajectory falls below 0 in an earlier year | bayesLife #9 | (not needed: the bound at 0 keeps every trajectory above 0) |
| `gap_ref_year=YEAR` | alternative | the covariate year is max(1953, the data's first year); an error if it is not in the data | YEAR | [bayesLife #10](https://github.com/PPgp/bayesLife/issues/10) | |
| `gap_ref_year=mdmx` | alternative | | MDMx's rule: when bayesLife's covariate year is observed in fewer than half of the female file's populations, the latest first observed year of the file's populations | bayesLife #10 | yes |
| `gap_min_e0d75=N` | repair | equation 1 always has its (e0F - 75)+ term | the term is left out when fewer than N population-years have it positive | [bayesLife #11](https://github.com/PPgp/bayesLife/issues/11) | |
| `gap_min_e0d75=mdmx` | repair | | N = 10, only when MDMx's rule for the covariate year applies | bayesLife #11 | yes |
| `gap_eq2_sigma_fallback[=VALUE]` | repair | equation 2's sigma is missing when no population-year has female e0 above 83 | VALUE (default bayesLife's annual value 0.3429213, from `subnat.gap.estimates(annual = TRUE)`) | bayesLife #11 | yes |
| `impute_male_beyond_projection` | repair | the male projection stops at a population whose male e0 ends more years before the present year than the prediction projects (the weights of the years it fills are NA beyond the projection) | every such year is filled with weight 1 and the projection goes on | not reported (`docs/upstream-issues.md`) | (never arises: MDMx's male data reach the present year) |
| `extra_from_all_chains` | repair | the added populations take world draws from chain 1 | from every chain | [bayesLife #12](https://github.com/PPgp/bayesLife/issues/12) | |
| `raftery_skip_constant` | repair | Raftery-Lewis fails as bayesTFR fails | the parameters constant in a chain are dropped and listed; short chains reported with the minimum | [bayesTFR #15](https://github.com/PPgp/bayesTFR/issues/15) | |
| `mortcast_ax=last` | alternative | a_x the mean over every year of the rates | a_x from the last year | [MortCast #6](https://github.com/PPgp/MortCast/issues/6) | yes |
| `mortcast_unreachable=report` or `=error` | repair | the schedule at the bound of k, silently | the same schedules and `shortfall.csv`; or an error | [MortCast #7](https://github.com/PPgp/MortCast/issues/7) | (MDMx stops on it in its own code) |

A different sampler (for example the slice step for k and lambda_k considered for bayesLife #8)
would be a separately named sampler, never the default.

## 4. Deliberate differences and what is not ported

**Differences, each for a reason:**

* **Random numbers.** lifex's own streams (section 1). The results do not depend on the number of
  threads.
* **Unknown columns in a `country.overwrites` file are refused.** bayesLife means to warn and
  ignore such a column, but calls `warnings()` where it means `warning()`, so a misspelt bound is
  ignored without a message; lifex stops and names it. Rows of countries not in the run are
  ignored, as in bayesLife (`lifex check` lists them).
* **Supplemental data together with `lifex extra` are refused.** bayesLife reads supplemental data
  only from WPP 2022 and later, and its handling of supplemental rows of added populations looks
  misindexed (`docs/upstream-issues.md`, last section; not tested).
* **`replace` deletes only a lifex run folder.** bayesLife's `replace.output = TRUE` deletes any
  folder given as `output.dir` (bayesLife #15).
* **Country codes are not looked up in WPP's location table**, and include codes must be in the
  file: lifex ships no WPP data.
* **`lifex extra` has no `iter`.** In `run.e0.mcmc.extra` a non-NULL `iter` makes each chain run
  its own total number of iterations rather than `iter`, and store a draw at each, so the added
  populations' traces no longer line up with the world's; lifex always does what bayesLife does
  with `iter = NULL` (as many iterations as the chain has stored draws).
* **`lifex continue` after `lifex extra` is refused.** bayesLife would then sample the added
  populations along with the world model.
* **The output files** are CSV and JSON, not bayesLife's `.rda` and trace files. bayesLife's
  ASCII trajectories (`save.as.ascii`) correspond to `--trajectories`.

**Not ported** (an error or not offered): the five-year model; the WPP data packages, their
interpolation and include tables; `my.locations.file` and subnational data; `continue.e0.mcmc`'s
`chain.ids` (every chain is continued); `e0.predict`'s `start.year`, `thin`,
`ignore.last.observed` and `use.diagnostics`, and `e0.predict.extra` (run `lifex predict
--replace`); `e0.jmale.estimate` with `estDof.eq1` or `estDof.eq2 = FALSE`, other `start` values,
`constant.gap.eq2 = FALSE` or `include.suppl.gap = TRUE`, and `e0.jmale.predict` with
`resample.outrange = FALSE`; `e0.diagnose`'s `express` and `country.sampling.prop` (lifex
diagnoses every parameter); parallel runs with snowFT (lifex runs chains in threads); bayesLife's
plotting, mapping and table functions. For those, the R package lifexR (`r/lifexR/`, with its
packages on the releases page) runs bayesLife's own R code with lifex doing the computing.
