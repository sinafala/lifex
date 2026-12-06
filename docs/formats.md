# lifex's files, column by column

Every file lifex writes is CSV (comma-separated, a header row, `.` as the decimal point, `\n` at
the end of each line) or JSON. Numbers are written in the shortest form that reads back into the
same double, so reading a file gives exactly the values lifex computed (lifex reads its JSON files
back exactly too); very small or large numbers are written with an exponent (`1.5e-7`). A missing
value is `NA`, infinities `Inf` and `-Inf` (in JSON, which has no infinities, the strings `"Inf"`
and `"-Inf"`). Logical values are `TRUE` and `FALSE`, as R writes them.

Years are calendar years. "Population" and "country" mean the same thing: a row of the e0 file.

## 1. Inputs

### 1.1 e0, wide (bayesLife's `my.e0.file`)

Tab-separated, or comma-separated when the file name ends in `.csv`; fields may be quoted.

| Column | Type | Content |
|---|---|---|
| `country_code` | whole number | the population's code |
| `name` or `country` | text | its name (optional) |
| `include_code` | whole number | 2 estimation, 1 prediction only, 0 left out, 3 left out unless `include_hiv_countries` |
| `last.observed` | number | optional; values of later years are treated as missing |
| `YYYY` (four digits), one per year | number | e0; `NA` or empty when missing; the year columns must be consecutive |

Other columns are ignored. A male e0 file has the same layout; its include codes are not read.
Supplemental data (`[data] supplemental`) have the same layout too, their years before the main
file's.

### 1.2 e0, long

Comma-separated (tab-separated when the name does not end in `.csv`).

| Column | Type | Content |
|---|---|---|
| `country_code` | whole number | |
| `name` or `country` | text | optional; the same on every row of a population |
| `include_code` | whole number | as above; the same on every row of a population |
| `year` | whole number | |
| `e0` | number | `NA` or empty when missing |
| `last.observed` or `last_observed` | number | optional; the same on every row of a population |

A population and year may appear once. The populations keep the order of their first rows; the
years run from the earliest to the latest of the file.

### 1.3 Per-country bounds (bayesLife's `country.overwrites`)

Tab-separated, or comma-separated for `.csv`. A `country_code` column and any of the columns
`Triangle_1.c.prior.low`, `Triangle_1.c.prior.up`, ..., `Triangle_4.c.prior.up`,
`k.c.prior.low`, `k.c.prior.up`, `z.c.prior.low`, `z.c.prior.up`. One row per population, applied
in order (a later row of the same population replaces an earlier one's values); `NA` or empty
leaves a bound unchanged. A column with another name is an error.

### 1.4 The settings file (TOML)

Described in `docs/guide.md`, section 5. `[mcmc_options]` takes these 59 names of
`e0mcmc.options(annual = TRUE)` (nested names joined by dots), with as many values as bayesLife's
setting has: `a`, `delta`, `tau`, `Triangle.ini.T1`, `Triangle.ini.T2`, `Triangle.ini.T3`,
`Triangle.ini.T4`, `Triangle.ini.low`, `Triangle.ini.up`, `Triangle.prior.low`,
`Triangle.prior.up`, `Triangle.slice.width`, `k.ini`, `k.ini.low`, `k.ini.up`, `k.prior.low`,
`k.prior.up`, `z.ini`, `z.ini.low`, `z.ini.up`, `z.prior.low`, `z.prior.up`, `z.slice.width`,
`lambda.ini.T1`, `lambda.ini.T2`, `lambda.ini.T3`, `lambda.ini.T4`, `lambda.ini.low`,
`lambda.ini.up`, `lambda.slice.width`, `lambda.k.ini`, `lambda.k.ini.low`, `lambda.k.ini.up`,
`lambda.z.ini`, `lambda.z.ini.low`, `lambda.z.ini.up`, `lambda.z.slice.width`, `omega.ini`,
`omega.ini.low`, `omega.ini.up`, `omega.slice.width`, `Triangle.c.ini.norm.mean`,
`Triangle.c.ini.norm.sd`, `Triangle.c.prior.low`, `Triangle.c.prior.up`,
`Triangle.c.slice.width`, `k.c.ini.norm`, `k.c.prior.low`, `k.c.prior.up`, `k.c.slice.width`,
`z.c.ini.norm`, `z.c.prior.low`, `z.c.prior.up`, `z.c.slice.width`, `nu`, `dl.p1`, `dl.p2`,
`sumTriangle.lim`, `outliers`; also `k.c.ini.norm.mean`, `k.c.ini.norm.sd`, `z.c.ini.norm.mean`
and `z.c.ini.norm.sd`, the halves of `k.c.ini.norm` and `z.c.ini.norm`. A starting value
(`*.ini`, `*.ini.T1` to `T4`) takes one value per chain or one for every chain; an empty array
removes it.

## 2. The run folder

### 2.1 `manifest.json`

| Field | Content |
|---|---|
| `layout` | the version of this layout (1) |
| `lifex` | `version`, `commit` (with `-modified` if built from a changed tree), `rustc`, `target`, `os`, `arch`, `upstream` (the R packages mirrored) |
| `created` | when the run folder was made (UTC) |
| `settings` | every setting, with the defaults in force filled in: `data` (with `format`, the e0 file's layout as read), `mcmc` (with the seed used, and `mdmx`'s `check_year` and `burnin`), `mcmc_options` (all 59 of section 1.4, by name, the values in force: bayesLife's defaults with the settings file's; an empty array is a starting value not set; an infinite bound is the string `"Inf"`), `extra`, `predict` (with `seed`), `gap`, `diagnose`, `fixes` (the fixes in force at `fit`). Two stay as given, `null` when not set: `mcmc.threads` (the results do not depend on it; by default one per chain, at most the cores) and `predict.nr_traj` (by default the smaller of the stored draws after burn-in and 2,000, which depends on the chains when predicting: each `predict` step's `details` record the number used). Run folders made before this was added (5 December 2026) record only the settings given, and later commands read both. |
| `inputs` | for each input (`female`, `male`, `country_overwrites`, `supplemental`, and each extra step's `extraN_e0`, `extraN_country_overwrites`): `original` (where it was read), `file` (its copy in the run folder) and `sha256` |
| `chains` | for each chain: `chain`, `iter` (the last finished iteration; 1 is the starting state), `thin`, `stored_draws` |
| `extra_steps` | for each `lifex extra`: its inputs, `burnin`, `thin`, `seed`, and the codes `replaced` (sampled again) and `added` |
| `steps` | for each command run on the folder: `command`, `started` (UTC), `seconds`, `lifex` (the version that ran it), `notes` (what it printed), `details` (its seeds, burn-in, fixes in force and the like) |

Later commands read the copies in `inputs/` and check them against their SHA-256.

### 2.2 `populations.csv`

| Column | Content |
|---|---|
| `index` | the population's position in the model (1-based) |
| `country_code`, `name` | |
| `role` | `estimation` (include code 2, or 3 with `include_hiv_countries`), `prediction` (include code 1) or `extra` (added or sampled again by `lifex extra`) |
| `include_code` | its code in the female file (`NA` for a population only in an extra step's file) |
| `first_year`, `last_year` | its first and last observed years within the run's window |
| `gains` | the number of annual gains it brings to the estimation (outliers left out) |

### 2.3 `prepared.csv`

The data as bayesLife's preparation leaves them (`get.DLdata.for.estimation`): one row per gain,
population by population in the model's order.

| Column | Content |
|---|---|
| `country_code` | |
| `year` | the year the gain starts from |
| `e0` | the level the gain starts from |
| `gain` | e0 of the next year minus `e0` |
| `spread` | bayesLife's spread of the gain at this level (`loess.lookup`; 1 with `constant_variance`) |
| `supplemental` | whether the gain comes from the supplemental data |

### 2.4 `chains/<k>/`

`world.csv`: one row per stored draw.

| Column | Content |
|---|---|
| `iter` | the iteration (1 is the starting state; then every `thin`-th and the last of each `fit` or `continue`) |
| `Triangle_1` ... `Triangle_4`, `k`, `z` | the world means of the double-logistic parameters (bayesLife's names) |
| `lambda_1` ... `lambda_4`, `lambda.k`, `lambda.z` | their precisions |
| `omega` | the scale of the gains' errors |

`countries.csv`: one row per stored draw and population, in the model's order.

| Column | Content |
|---|---|
| `iter` | as in `world.csv` |
| `country_code` | |
| `Triangle.c_1` ... `Triangle.c_4`, `k.c`, `z.c` | the population's double-logistic parameters |

After `lifex extra`, `countries.csv` also holds the added populations: their draw in a row is the
one sampled with that row's position, as in bayesLife's trace files.

`state.json`: what `lifex continue` needs to go on exactly where the chain stopped (its numbers
are read back bit for bit, so a continued chain equals one run without a stop): `iter`,
`thin`, `seconds` (spent sampling), `world` (13 values in `world.csv`'s order), `countries` (6
values per population), `country_codes`, the positions of the chain's random streams
(`rng_world`, `rng_countries`) and counts of rare events in bayesLife's samplers (`events`: a
truncated draw that reached its 10 tries, `rnorm.trunc` and `rgamma.ltrunc`; a world and a
country D sweep repeated; a D sweep that failed 50 times).

The R package lifexR keeps the same stream positions, in the same decimal form, for its own
continuations: `lifexR-streams.json` in a bayesLife run folder, one entry per chain id with
`iter`, `seed` (decimal), `world` (the 13 world parameters as the 16 hexadecimal digits of their
doubles' bits), `country_codes`, `rng_world` and `rng_countries` (lifexR's README, "Random
numbers"). The chain's state itself stays in bayesLife's own files.

### 2.5 Diagnostics

`diagnostics.csv` (`lifex diagnose`, and `lifex run`): one row per parameter, world parameters
first, then each population's.

| Column | Content |
|---|---|
| `parameter` | the parameter's name, as in the chain files |
| `country_code` | the population (`NA` for a world parameter) |
| `rhat` | coda's Gelman-Rubin potential scale reduction factor (point estimate) |
| `ess` | coda's effective sample size over all chains |
| `rl_n_q025`, `rl_n_q975` | Raftery-Lewis's iterations needed (the median over the chains) for the 2.5 % and 97.5 % quantiles, as bayesTFR's `tfr.raftery.diag` gives them |
| `rl_burnin_q025`, `rl_burnin_q975` | Raftery-Lewis's burn-in, likewise |

The burn-in and thinning: `rhat` and `ess` use every stored draw after the diagnosis's burn-in
(`[diagnose] burnin` or `--burnin`, in iterations, as bayesLife counts them), at the chains' own
thinning; the diagnosis's `thin` (`[diagnose] thin` or `--thin`) applies to Raftery-Lewis only,
which also starts after the burn-in, as `e0.diagnose` does. `rhat` and `ess` are `NA` when a
chain has fewer than two draws after the burn-in.

A parameter constant in every chain, such as lambda_k in the annual model (bayesLife issue #8:
its sampler almost never moves it; `docs/guide.md`, section 7), has `rhat` `Inf`, `ess` 0 and
`NA` in the four Raftery-Lewis columns, because bayesTFR's diagnosis leaves out a parameter that
is constant in a chain (with the fix `raftery_skip_constant`, `convergence.json` lists it under
`constant`). The Raftery-Lewis columns are `NA` for every parameter when the diagnosis failed
(`convergence.json`'s `status` `error`).

`convergence.json`: `e0.diagnose`'s verdict: `time`, `burnin`, `thin`, `status` (`green`, `red` or
`error`), `iter_needed` (iterations still needed), `iter_total` (after burn-in, all chains),
`use_nr_traj` (`floor(iter_total / thin)`), `not_converged` (each parameter not converged: name,
iterations needed in all, still to run), `constant` (parameters dropped by the fix
`raftery_skip_constant`), `error` and `note` (when the diagnosis failed).

`convergence.csv` (the `bayeslife-auto` rule): one row per check: `loop`, `iter`, `status`,
`iter_needed`, `use_nr_traj`, `error`.

`convergence_mdmx.csv` (the `mdmx` rule): MDMx's diagnostics rows (`kind` `world` or `forecast`,
`loop`, `iter`, `name`, `rhat`, `ess`, `min_distinct`, `median_spread`, `raftery_ok`,
`raftery_iter_needed`, `note`, `lower_spread`, `upper_spread`, `n_traj`, `converged`), as MDMx's
`run-job` writes them.

### 2.6 `gap.csv`

The gap model's estimates (`e0.jmale.estimate`), as `name,value` rows:

| Name | Content |
|---|---|
| `eq1.(Intercept)`, `eq1.e0.1953`, `eq1.Gprev`, `eq1.e0`, `eq1.e0d75` | equation 1's coefficients (`eq1.e0d75` absent when the fix `gap_min_e0d75` left the term out) |
| `eq1.sigma`, `eq1.dof` | its t distribution's scale and degrees of freedom |
| `eq1.n` | the population-years it was fitted on |
| `eq2.Gprev`, `eq2.sigma` | equation 2 (bayesLife's constant gap: `Gprev` is 1) |
| `eq2.n` | the population-years above `max_e0_eq1` |
| `ref_year` | the covariate's year (1953 unless a fix changed it) |
| `eq2.sigma_substituted` | whether the fix `gap_eq2_sigma_fallback` supplied equation 2's sigma |

### 2.7 `predictions/<sex>/` (`female`, `male`)

`quantiles.csv`: `country_code`, `year`, `quantile`, `e0`: bayesLife's 17 quantiles (0, 0.025,
0.05, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 0.95, 0.975, 1) of each year's
trajectories, by R's type-7 rule, as `e0.predict` stores them; the years run from the present
year (where every trajectory starts) to the end year.  NaN trajectory-years (a trajectory below e0
0 in the year before its last, as in bayesLife) are left out, as `na.rm = TRUE` leaves them out;
a year with no other value is `NA`.

`mean_sd.csv`: `country_code`, `year`, `mean`, `sd` of each year's trajectories (bayesLife's
`traj.mean.sd`).

`reconstructed.csv` (female only): `country_code`, `year`, `e0`: for the populations whose data
end before the present year, the projection's medians that fill the years between
(`e0.matrix.reconstructed`).

`trajectories.csv.gz` (with `--trajectories`; gzip-compressed): `country_code`, `year`,
`trajectory` (1 to the number of trajectories), `e0` (`NA` where bayesLife's projection gives
NaN).

## 3. MDMx's files

`lifex run-job` and `lifex forecast-from-r` read and write the MDMx project's files, unchanged:
`settings.json` (the run's settings, as MDMx's `mdmx.bayeslife` writes them), and `forecasts.csv`
(`country_code`, `sex` (`female`, `male`, `both`), `year`, `median`, `q10`, `q90`, `q025`,
`q975`), `diagnostics.csv`, `gap.csv`, `redraws.csv`, `lowtail.csv`, `timing.csv`, and from
`forecast-from-r` also `gap_estimates.csv` and `raftery.csv`. These files write numbers in
exponent form (`6.3e1`), as they always have.

## 4. MortCast's work folder (`lifex mortcast DIR`)

| File | Columns |
|---|---|
| `rates.csv` (input) | `pop` (a name), `sex` (`female`, `male`), `year`, `age` (single years from 0), `mx` (the death rate; every rate positive) |
| `e0.csv` (input) | `pop`, `year`, `female`, `male` (the target e0) |
| `settings.json` (optional input) | `{"rotate": true}`: whether to rotate b_x (MortCast's default true) |
| `mx.csv` (output) | `pop`, `sex`, `year`, `age`, `mx`: the projected rates (in exponent form, as MDMx's files) |
| `failures.csv`, `warnings.csv` (output) | `message`: a population that failed, as MDMx's R script writes them |
| `shortfall.csv` (output, with `mortcast_unreachable=report`) | `pop`, `sex`, `year`, `target`, `reached` (the schedule's e0 in MortCast's life table), `shortfall` (target minus reached): every target not met |
