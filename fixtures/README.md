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
```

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
