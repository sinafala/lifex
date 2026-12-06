# Test fixtures

These files are written by `make_fixtures.R` from the installed R packages (R 4.5.3, bayesLife
5.3-1, bayesTFR 7.4-5, wpp2019 1.1-1; `sessionInfo.txt` records the session). The Rust tests read
them and require lifex to give the same values as R: exactly for the data preparation and the
spread look-up, and to a stated relative tolerance (1e-12 or tighter) for the numerical functions.

Every number is written with 17 significant digits, so that it reads back into the same double.
`NA` is R's missing value; `Inf` and `-Inf` are infinities.

To regenerate them, from the repository root:

```
Rscript --vanilla fixtures/make_fixtures.R
Rscript --vanilla fixtures/make_fixtures_nlm.R
```

`make_fixtures_nlm.R` (R 4.5.3 with its reference BLAS, hett 0.3-3; `sessionInfo_nlm.txt`)
writes the fixtures of the gap model's numerical pieces: R's `lgamma`, `nlm`, `lm.fit` and
`lm.wfit`, and hett's `tlm` step by step.

## Data sources and licences

* **wpp2019** (`wpp2019_*.csv`). Female life expectancy at birth from the R data package wpp2019:
  United Nations, Department of Economic and Social Affairs, Population Division (2019), *World
  Population Prospects 2019*. Licensed under Creative Commons Attribution 3.0 IGO
  (<https://creativecommons.org/licenses/by/3.0/igo/>). The five-year values were interpolated to
  single years by bayesTFR, as bayesLife does for `annual = TRUE` with wpp2019; the files hold the
  interpolated values and what bayesLife prepares from them. Changes from the original: the
  interpolation and the derived quantities.
* **bayesLife's spread table** (`../crates/core/data/loess_sd.csv`): the `loess_sd` data set of
  bayesLife 5.3-1 (GPL-3).
* **Synthetic data** (`synth_*.csv`, `synthetic_dldata.csv` and the parameter grids): made by
  `make_fixtures.R` with fixed seeds.
* **wpp2019's death rates and e0 projections** (`mortcast_*.csv`, the cases named `wpp_*` and
  `p_wpp_*`): the abridged rates `mxM`, `mxF` (1950-2020) and the projected e0 `e0Fproj`,
  `e0Mproj` of Brazil, Japan, Mali, South Africa and the Russian Federation, from the same
  wpp2019 package and under the same licence (CC BY 3.0 IGO); used unchanged, and the files hold
  what MortCast computes from them.
* **MortCast's model life tables** (`mortcast_*.csv`, the cases named `mlt*`): the data sets
  `MLTlookup` (abridged) and `MLT1Ylookup` (single years, ages 0-130) of MortCast 2.8-0 (GPL >= 2),
  which MortCast documents as Coale-Demeny and United Nations model life tables (Coale, Demeny
  and Vaughn 1983; United Nations, Extended Model Life Tables), in versions provided by Sara
  Hertog of the United Nations Population Division in October 2021.  A few schedules are used
  unchanged.
* **Synthetic schedules** (`mortcast_*.csv`, the cases `synth*`, `rising`, `issue7`): made by
  `make_fixtures_mortcast.R` from fixed formulas (Makeham, Gompertz, a childhood term, rising
  young-adult and infant mortality for negative b_x, the example of MortCast issue #7) with a
  fixed seed.

The Raftery-Lewis fixtures (`raftery_*.csv`) come from `make_fixtures_raftery.R` (coda 0.19-4.1,
bayesLife 5.3-1, bayesTFR 7.4-5; session in `sessionInfo_raftery.txt`): synthetic series made with
a fixed seed, and a short run of bayesLife's annual model (three chains of 3,200 iterations) on
five countries of the wpp2019 female e0 above (Brazil, Ghana, Japan, Sweden, Viet Nam).

The MortCast fixtures are written by their own script, `make_fixtures_mortcast.R` (MortCast
2.8-0, wpp2019 1.1-1; session in `sessionInfo_mortcast.txt`):

```
Rscript --vanilla fixtures/make_fixtures_mortcast.R
Rscript --vanilla fixtures/make_fixtures_raftery.R
```

The fixtures of a run's own settings (`settings_*.csv`) come from `make_fixtures_settings.R`
(R 4.5.3, bayesLife 5.3-1, bayesTFR 7.4-5; session in `sessionInfo_settings.txt`), run with
bayesLife and bayesTFR installed from their CRAN tarballs into a private library, never R's
default library:

```
R CMD INSTALL -l <private library> bayesTFR_7.4-5.tar.gz
R CMD INSTALL -l <private library> bayesLife_5.3-1.tar.gz
R_LIBS=<private library> Rscript --vanilla fixtures/make_fixtures_settings.R
```

It uses only the synthetic e0 file above and synthetic supplemental values made with a fixed seed.

The fixtures of the lifex program's own behaviour where bayesLife defines the answer
(`cli_*.csv`: include code 3 with and without `include.hiv.countries` and the populations
`run.e0.mcmc.extra` processes; `e0.predict`'s quantiles, means and standard deviations;
`run.e0.mcmc.extra`'s choice of posterior draws) come from `make_fixtures_cli.R` (R 4.5.3,
bayesLife 5.3-1, bayesTFR 7.4-5; session in `sessionInfo_cli.txt`), run the same way, on the
synthetic file only:

```
R_LIBS=<private library> Rscript --vanilla fixtures/make_fixtures_cli.R
```

The fixtures of female trajectories that fall below e0 0 (`negative_*.csv`) come from
`make_fixtures_negative.R` (the same versions; `sessionInfo_negative.txt`), on synthetic data
only: the synthetic file with one synthetic population added whose e0 falls to about 0.5.

```
R_LIBS=<private library> Rscript --vanilla fixtures/make_fixtures_negative.R
```

The fixtures of male e0 that ends more years before the present year than the prediction
projects (`male_imputation_*.csv`) come from `make_fixtures_male_imputation.R` (the same versions;
`sessionInfo_male_imputation.txt`), on the synthetic file and a male file made from it:

```
R_LIBS=<private library> Rscript --vanilla fixtures/make_fixtures_male_imputation.R
```

No data from the Human Mortality Database, from MDMx's data folders or from UNAIDS are used.

## The files

| File | What it holds |
|---|---|
| `options_annual.csv` | `e0mcmc1y.options()`, the annual model's priors, bounds and sampler settings, flattened |
| `nmath_pnorm.csv`, `nmath_dnorm.csv`, `nmath_dgamma.csv` | R's `pnorm`, `dnorm` and `dgamma` on grids that reach the tails |
| `dnorm_trunc.csv`, `par_integral.csv` | bayesLife's truncated-normal density and truncation constant |
| `spread_lookup.csv` | `loess.lookup()`: the interval index from `cut()` and the spread, for random values, every break point, both ends and values outside the table |
| `g_dl6.csv` | The double-logistic function (`g.dl6`, C `doDL`) on a grid of parameters and levels |
| `logdens_country.csv` | A country's log-density (C `dologdensityTrianglekz`) on a grid, for four wpp2019 countries and two synthetic data sets (`synthetic_dldata.csv`) |
| `logdens_world.csv` | The world-level log-densities `logdensity.Triangle.k.z` and `logdensity.lambda`; the country values are `;`-separated |
| `wpp2019_e0F_annual.csv` | The input: female e0, 1950–2020, in bayesLife's `my.e0.file` layout |
| `wpp2019_dldata.csv` | The prepared data: each country's annual gains, the levels they start from and the spread |
| `wpp2019_observed.csv` | Each country's observed years (`Tc.index`) |
| `wpp2019_bounds.csv` | The country bounds (`country.bounds`) |
| `wpp2019_summary.csv` | Counts: countries, years, observations, the shape of ω's full conditional |
| `synth_e0.csv`, `synth_locations.csv` | A synthetic e0 file with gaps, outliers, include codes 0–2, a `last.observed` column, run on a window inside its years (1905–1958) |
| `synth_dldata.csv`, `synth_observed.csv`, `synth_summary.csv` | What bayesLife prepares from it |
| `nmath_lgamma.csv` | R's `lgamma` and `gamma` on a grid (`make_fixtures_nlm.R`) |
| `nlm_tests.csv`, `nlm_tests_evals.csv` | `nlm` on nine test functions defined in the script (smooth, kinked, with non-finite values, ending with codes 1, 2 and 3, and one that stops with R's error): the results and every point evaluated, in order |
| `tlm_small_data.csv` | The gap model's equation-1 rows of the first ten wpp2019 countries |
| `tlm_small_lm.csv` | `lm.fit` and `lm.wfit` (weights 1 + (i mod 7)/10) on those rows |
| `tlm_small_trace.csv`, `tlm_small_nlm_evals.csv`, `tlm_small_vectors.csv` | hett's `tlm` on those rows, iteration by iteration, every evaluation of `dof.profile` by `nlm`, and the first iteration's vectors |
| `tlm_full_trace.csv`, `tlm_full_nlm_evals.csv` | The same for all of wpp2019's equation 1 (11,900 rows), as `e0.jmale.estimate` runs it |
| `mortcast_lt.csv` | `life.table()` (C `LifeTable`): every column, single-year and abridged, both a0 rules, three sexes, one table truncated at `open.age` |
| `mortcast_finish_bx.csv` | `.finish.bx()` on hand-made b_x with zeros and negative values |
| `mortcast_inputs.csv` | The rate matrices of the Lee-Carter cases (case, sex, age, period, mx) |
| `mortcast_lc_age.csv`, `mortcast_lc_period.csv` | `lileecarter.estimate()` with `ax.index` the last period and all periods: a_x, each sex's b_x, the coherent and ultimate b_x, k_t |
| `mortcast_rotate.csv` | `rotate.leecarter()` on a grid of e0 covering every regime and both edges |
| `mortcast_targets.csv` | The projections' targets and settings, `.kranges()`, and the e0 each schedule reaches in MortCast's life table |
| `mortcast_pred.csv`, `mortcast_pred_lt.csv` | `mortcast(keep.lt = TRUE)`: the rates, and for seven cases `Lx`, `lx` and `sr` |
| `mortcast_errors.csv` | R's errors for a zero, a missing and a negative rate (MortCast issue #9) |
| `raftery_series.csv`, `raftery_diag.csv` | coda's `raftery.diag` on fixed series (AR(1) at four dependences, tied, skewed, constant, short) at two thinnings, three quantiles and two accuracies: M, N, Nmin, I, or its "Error" result |
| `raftery_chains.csv`, `raftery_chains_meta.csv` | The run's stored chains as bayesLife reads them, and each chain's `thin`, `length`, `finished.iter` and the countries' codes |
| `raftery_e0diag.csv`, `raftery_e0diag_n.csv` | `e0.diagnose()` on the run at several burn-ins and thinnings: status, `iter.needed`, `iter.total`, `use.nr.traj`, the medians and each chain's N, or R's error (too few draws, no iterations, thinning too high, λ_k constant in one chain) |
| `settings_default_options.csv` | `e0mcmc.options(annual = TRUE)` flattened under lifex's names (nested names joined by dots, a vector's values by `;`), including the options that are not sampler settings |
| `settings_opt_changes.csv`, `settings_opt_options.csv` | Case O: `mcmc.options` changing every setting lifex reads (priors, starting ranges and values, prior bounds, slice widths, `nu`, `dl.p1`, `dl.p2`, `sumTriangle.lim`, `outliers`), and the options after them |
| `settings_opt_overwrites.csv` | Case O's `country.overwrites`, with a country not in the run and a country named twice |
| `settings_{opt,cv,suppl}_dldata.csv`, `settings_{opt,cv,suppl}_summary.csv` | What bayesLife prepares in cases O, C (`constant.variance = TRUE`) and S (supplemental data): every gain, whether it is supplemental, the counts and the shape of omega's full conditional |
| `settings_{opt,cv,suppl,extra}_bounds.csv` | `meta$country.bounds` of each case (case X: after `run.e0.mcmc.extra` merged its overwrites) |
| `settings_{opt,cv,suppl}_chain.csv` | Each case's sequential chain (`run.e0.mcmc(nr.chains = 1, parallel = FALSE)`, seeds 11, 12, 13, 200 iterations), every draw |
| `settings_cv_predict.csv`, `settings_cv_predict_reconstructed.csv` | `e0.predict(seed = 9)` from case C's chain: every trajectory and the reconstructed medians |
| `settings_suppl_e0.csv` | Case S's synthetic supplemental table (1880-1899), in the e0 file's layout |
| `settings_extra_overwrites.csv`, `settings_extra_chain.csv` | Case X: the world fit's and `run.e0.mcmc.extra`'s overwrites; both chains' world draws and the draws of the populations the extra step processes (90003, 90007, 90005) |
| `r_random_seed.csv` | R's `.Random.seed` after `set.seed(42)`, after 1,000 uniform and 7 normal draws, and the 5 uniform draws that follow (`make_fixtures_rseed.R`; no data): lifexR passes R's generator to lifex and back in this form |
| `negative_generator.csv`, `negative_generator_outcome.csv` | Case G of `make_fixtures_negative.R`: bayesLife's `generate.e0.trajectory` from `set.seed(s)`, s = 1 to 60, five draws of four years from e0 1.5: each draw's years (NaN in the last where the third is below 0), the warnings "NAs produced", and R's error where a draw fell below 0 earlier |
| `negative_e0.csv`, `negative_male_e0.csv` | Case P's files: the synthetic file with population 90099 added (e0 falling to about 0.5 in 1958), and male e0 (0.93 times female, observed to the present year) |
| `negative_chain.csv` | Case P's chain (one chain, seed 5, 200 iterations), every draw |
| `negative_predict.csv`, `negative_predict_reconstructed.csv`, `negative_predict_quantiles.csv`, `negative_predict_mean_sd.csv` | Case P's `e0.predict(end.year = 1960, burnin = 100, nr.traj = 40, seed = 9)`: every trajectory (17 NaN in 90099's 1960), the reconstructed medians, the quantiles, means and standard deviations |
| `negative_gap_estimates.csv`, `negative_outcome.csv` | The gap estimates given to the male projection, and what happened: the warnings, the NaN count, the male projection's error and the populations whose male trajectories it wrote before it stopped |
| `male_imputation_male_e0.csv`, `male_imputation_gap_estimates.csv` | Case M of `make_fixtures_male_imputation.R`: male e0 0.93 times the synthetic file's female e0, observed to the present year 1958 but for 90001 (to 1957) and 90002 (to 1955); the gap estimates given to the male projection |
| `male_imputation_female_traj.csv`, `male_imputation_female_data.csv`, `male_imputation_male_data.csv` | Case M's female prediction (`e0.predict(end.year = 1960, burnin = 100, nr.traj = 40, seed = 9)` from one chain of 200 iterations, seed 5): every trajectory; and what `.do.jmale.predict` starts from, the female e0 with the reconstructed medians and the male e0 as read |
| `male_imputation_outcome.csv` | Case M's male projection from `set.seed(21)`: its error (message and call), the population it stopped at, that population's years to fill and the projection's length, the populations written before the stop |
| `male_imputation_male_traj.csv`, `male_imputation_male_filled.csv` | The same from `set.seed(21)` with bayesLife's weights extended to every year it fills (the reference for the fix `impute_male_beyond_projection`): every male trajectory and the male years filled |
