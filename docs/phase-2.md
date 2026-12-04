# Phase 2: the record so far

December 2026. Parity first: each piece is checked against R, exactly where R's own random
numbers can be reproduced (the replay mode), statistically where they cannot. Results on the
Human Mortality Database (HMD) runs are reported as test statistics only; their inputs, chains
and forecasts stay on the machine that ran them.

## The replay mode

`crates/core/src/rrng.rs` reproduces R 4.5.3's generators with its default kinds: the
Mersenne-Twister seeded as `set.seed` seeds it, `unif_rand`, normals by inversion (`qnorm`, AS 241),
`exp_rand`, `rgamma`, `rt` (through `rchisq`), and `sample()`'s integers (`R_unif_index`, rejection
on 16-bit chunks). On Apple Silicon R's C code is compiled with fused multiply-adds, so the replay
fuses the same operations. Every sampler and step draws through one trait, so the same code runs
with lifex's ChaCha20 streams or with R's stream.

| Check against R | Result |
|---|---|
| The generators: 12,338 draws (uniform, normal, exponential, gamma at four shapes, a mixed sequence with draws R skips) | all bit-identical |
| One MCMC chain, wpp2019, 300 iterations, every draw | within 5.1e-15 (R writes 15 digits) |
| One MCMC chain, the synthetic file, 200 iterations, both kernels (a CI test) | within 4.9e-15 |
| One MCMC chain, HMD job `full-2015`, 40,000 iterations from R's chain-2 start in the region where λ_k sticks, every draw, both kernels | within 5.2e-15 |
| One MCMC chain, HMD job `full-2015`, 160,000 iterations (8,001 stored draws, thin 20) from bayesLife's single-chain start | within 5.2e-15 |

The question left open by the first milestone (more time at low λ_k in lifex's chains than in
R's) is settled: the two samplers are the same transition kernel, draw for draw, through that
region, and R's own chains stay there as long (24,645 iterations from R's chain-2 start in one
replay).

## The pieces of Phase 2

| Piece | Module | Check against R | Result |
|---|---|---|---|
| coda's Gelman-Rubin (point estimate, `autoburnin = FALSE`) and effective sample size (`spectrum0.ar`: Yule-Walker, order by AIC) | `diagnostics` | simulated chains (`fixtures/diag_*`) | R-hat bit-identical; effective sizes within 1.9e-15; every AR order identical |
| The female projection (`generate.e0.trajectory`, `run.e0.projection.for.all.countries`), the draws a prediction uses, the countries whose data end before the present year | `projection` | `e0.predict(seed = 9)` from R's chain on the synthetic file (`fixtures/predict_synth*`) | 9,300 trajectory values and 29 reconstructed medians, all bit-identical |
| MDMx's lower bound on trajectories (BL-16, a fix of bayesLife #9) | `projection::LowerBound` | the HMD forecasts below | exact |
| R's `lgamma` (`lgammafn`, `gammafn`, `lgammacor`, `chebyshev_eval`) | `nmath` | a grid of 447 values (`fixtures/nmath_lgamma.csv`) | all bit-identical |
| R's `nlm` (uncmin's line search with the factored BFGS update, forward then central differences, its handling of non-finite values and its cache) | `nlm` | nine test functions, ending with codes 1, 2 and 3 and with R's error (`fixtures/nlm_tests*.csv`) | results and all 776 evaluated points and values bit-identical |
| `lm.fit` and `lm.wfit` (LINPACK `dqrdc2`, `dqrsl`, `dqrls` on R's reference BLAS) | `rlinalg` | the gap model's rows of ten wpp2019 countries (`fixtures/tlm_small_lm.csv`) | 2,710 values bit-identical |
| The gap model's estimation (`e0.jmale.estimate`, hett's `tlm`) | `gap::estimate` | wpp2019 (`fixtures/gap_wpp2019_*`, `fixtures/tlm_*`) | bit-identical: every iteration (12 on all of wpp2019's 11,900 rows, 24 on ten countries) and every evaluation of `dof.profile` (93 and 201) |
| The male prediction (`.do.jmale.predict`) | `gap::predict_male` | `e0.predict(seed = 13, predict.jmale = TRUE)` on wpp2019, with lifex's own gap estimates | 5,940 female and 5,940 male trajectory values, all bit-identical |
| `run.e0.mcmc.extra` (the populations added after the world fit) | `extra` | the synthetic file, two chains (`fixtures/extra_synth.csv`) | 720 values within 5.0e-15 |
| MDMx's final forecast (each chain predicts from all its stored draws after burn-in with seed + chain; pooled quantiles, low tail, gap σs, the bound's counts) | `forecast`, `lifex forecast-from-r` | the HMD runs below | see below |

Found while replaying `run.e0.mcmc.extra`: with a user's file, bayesTFR counts every row as
"replaced", so the extra step processes every population of the file outside the estimation,
whether or not it was asked for, re-initialising and re-sampling the prediction-only ones. MDMx's
HMD runs are unaffected (their include-code-0 rows are exactly the populations asked for).

## MDMx's final forecasts recomputed from R's chains

`lifex forecast-from-r` reads a run's stored R chains and recomputes MDMx's `forecasts.csv` with
R's generators and seeds; `bench/forecast_parity_all.sh` compares every run with R's file.  It was
run twice: first with R's gap estimates (`bench/r_gap_estimates.R`), and then, once `nlm` was
ported, with lifex estimating the gap model itself (`GAP=own`), its estimates compared with R's
value by value (`bench/compare_gap_estimates.py`).

All 48 of MDMx's HMD runs (origins 1900-2015 every five years, the full history and the last 50
years; R's chains copied read-only from the M4 and this Mac):

| | Result |
|---|---|
| Runs | 48 of 48 (24 full history, 24 last 50 years), including the origins before 1953 with MDMx's gap-model patches |
| Quantiles (female, male, both sexes; every population, year and quantile) | 753,000, every one equal to R's `forecasts.csv` to its 15 digits (largest relative difference 2.0e-15), with R's gap estimates and again with lifex's own |
| The gap model's estimates, lifex's own against R's (`GAP=own`) | identical in all 48 runs (every coefficient, σ and degrees of freedom), including the 22 runs with MDMx's patches BL-5 and BL-6 and the 40 in which equation 2's σ cannot be estimated and is substituted |
| Low tail (`lowtail.csv`) | identical in every run |
| The lower bound's redraws and clamps in the final forecasts (`redraws.csv`) | identical in every run (411 redraws in all, no clamp) |

This checks, on real runs, the data preparation of the added populations, the choice of draws,
the female projection with MDMx's lower bound, the gap model's estimation, the male projection,
the pooling and MDMx's quantiles: the whole forecast once the chains exist.

One run first failed: a chain file cut by an interrupted copy from the M4. Copied again and
checked against the M4's checksums, it matches R exactly too.

## lifex alone: `lifex run-job`

`lifex run-job` does one of MDMx's runs as `R/bayeslife_forecast.R` does it with R, from lifex's
own seeded streams: the chains from bayesLife's random starts, MDMx's convergence loop (world
R-hat but k and λ_k; the chains' forecasts at the check year within the tolerances, with common
random numbers; otherwise the chains are extended), the added populations, the gap model, the
final forecast, and MDMx's files.

On HMD job `full-2015` it converged in the first loop, as R did, in 117.5 s (MCMC 100 s, forecast
16 s); R's run took 2,790 s (MCMC 2,008 s, forecast 623 s) on the M4.

Its forecasts against R's stored forecast, beside R against itself (scoping plan, section 6.5).
Mean absolute difference from R's stored forecast, in years, over the 36 populations of the world
fit; "R, rerun" is R's MCMC rerun with another seed, forecast with other trajectory seeds;
"R, same chains" is R's own chains forecast with other trajectory seeds; lifex is five runs with
different seeds:

| Sex | Horizon | Quantile | R, same chains | R, rerun | lifex (five runs) |
|---|---|---|---|---|---|
| female | 1-15 | median | 0.0123 | 0.0124 | 0.0106 to 0.0125 |
| female | 1-15 | 2.5 % | 0.0284 | 0.0295 | 0.0263 to 0.0283 |
| female | 1-15 | 97.5 % | 0.0250 | 0.0247 | 0.0237 to 0.0277 |
| female | 16-50 | median | 0.0233 | 0.0227 | 0.0234 to 0.0255 |
| female | 16-50 | 2.5 % | 0.0599 | 0.0632 | 0.0543 to 0.0649 |
| female | 16-50 | 97.5 % | 0.0475 | 0.0478 | 0.0474 to 0.0528 |
| male | 1-15 | median | 0.0137 | 0.0135 | 0.0125 to 0.0152 |
| male | 1-15 | 2.5 % | 0.0598 | 0.0640 | 0.0578 to 0.0640 |
| male | 1-15 | 97.5 % | 0.0400 | 0.0356 | 0.0336 to 0.0364 |
| male | 16-50 | median | 0.0292 | 0.0259 | 0.0257 to 0.0298 |
| male | 16-50 | 2.5 % | 0.1162 | 0.1093 | 0.1067 to 0.1161 |
| male | 16-50 | 97.5 % | 0.0593 | 0.0538 | 0.0476 to 0.0565 |

lifex differs from R no more than R differs from itself; at this run's size (22,500 pooled
trajectories) the differences are mostly the trajectories' own sampling noise, as the column
"R, same chains" shows. The mean signed differences are below 0.03 years everywhere (no bias).
Forecast with R's own trajectory seeds, R's rerun differs from R's stored forecast by a third as
much: a comparison must not give one side common random numbers and not the other.

## lifex alone on every run

`bench/native_all.sh` ran `lifex run-job` on all 48 HMD runs, the 6 US runs and the 3 WPP runs
with R's chains on this Mac, and MDMx's own R driver reran eight HMD jobs with another seed on the
M4 (`bench/r_rerun_job.sh`). lifex differs from R's stored forecasts as much as R's reruns do; the
tables are in `docs/parity-report.md`, section 6.

## WPP and US runs

The data preparation is bit-identical on all 14 of MDMx's WPP runs (2,306 population-runs,
110,140 gains) and all 6 US runs (304 population-runs, 13,248 gains). From R's chains, with
lifex's own gap estimates (identical to R's in every run), MDMx's final forecasts equal R's to its
15 digits in all 6 US runs and in the 3 WPP runs whose chains are on this Mac (`full-2005`,
`full-2010`, `full-2015`). The WPP drivers apply MDMx's gap patches by a rule that covers the
HMD's too (BL-19: when bayesLife's covariate year is observed in fewer than half of the
populations); `lifex` follows it, and it gives the HMD driver's choice in all 48 HMD runs.

## MortCast and the Raftery-Lewis diagnostic

Ported on a parallel branch (`mortcast`, `docs/brief-mortcast.md`) and merged into `main`:
`mortcast` and `lifetable` (MortCast 2.8-0's `leecarter.estimate`, `lileecarter.estimate`,
`ultimate.bx`, `rotate.leecarter`, `.kranges`, and its C code `LC`, `LCEoKtC` and the life tables;
`lifex mortcast`), and `raftery` (coda 0.19-4.1's `raftery.diag`, bayesLife's `e0.diagnose`). Every
value of their tests is bit-identical to R's on Apple Silicon, and MortCast's schedules are
bit-identical to R's on all 48 HMD runs and all 14 WPP runs of MDMx's chapter 12 (33,431,000
rates). `lifex run-job` now reports the Raftery-Lewis check in `diagnostics.csv` as MDMx's driver
does (the status and `iter.needed`; MDMx's note when bayesTFR's known failures occur, which then
count as red; any other error stops the run, as in R), and `lifex forecast-from-r` writes
`raftery.csv` from R's chains: its status and iterations needed equal the R driver's last check in
all 57 runs compared (48 HMD, 6 US, 3 WPP). With `--rates` (MDMx's rates for MortCast), `run-job` and
`forecast-from-r` also write MortCast's schedules for the median forecast (`<out>/mortcast/`), as
MDMx's first MortCast call makes them. The issues and the further behaviours found are in
`docs/upstream-issues.md`.

## Not yet done

* R-against-R reruns on the US and WPP runs (started on the M4: all 6 US runs and WPP
  `full-2010`).
* The forecasts of the 11 WPP runs whose chains are not on this Mac.
* The evaluation's scores in full recomputed from lifex's forecasts (MDMx's Python); the e0 errors
  are in `docs/parity-report.md`, section 6.
