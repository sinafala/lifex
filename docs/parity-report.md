# lifex against R bayesLife 5.3-1: the parity report

December 2026. lifex is a port to Rust of what MDMx uses of bayesLife 5.3-1 (the annual e0 model),
its joint female-male gap model, MortCast 2.8-0's `mortcast()` as MDMx calls it, and the
Raftery-Lewis diagnostic of bayesLife's `e0.diagnose`. This report gathers the evidence that
lifex computes what R computes, in the order of the scoping study's validation plan (MDMx,
`work/rust-scoping/report.md`, section 6), and states what is not yet shown. The detailed records are `docs/phase-1.md` and `docs/phase-2.md`.

Results on the Human Mortality Database (HMD), on MDMx's WPP 2024 runs and on its US state runs
are reported as test statistics only (counts, differences, times): their inputs, chains and
forecasts stay on the machine that ran them, under MDMx's `work/lifex/`. The repository's tests use
bayesLife's bundled `wpp2019` data and synthetic data.

Unless stated, "exact" or "bit-identical" means equal to the last bit on Apple Silicon (R's arm64
build, R 4.5.3 with its reference BLAS); "to R's 15 digits" means equal to the numbers R wrote to
its files, which hold 15 significant digits.

## 1. Findings

1. **Every deterministic piece is exact.** The data preparation, the densities, the double
   logistic, the spread look-up, the priors and options, the projections, the gap model's
   estimation (hett's `tlm` with R's `nlm` and LINPACK least squares) and the male projection
   equal R's bit for bit. The data preparation is bit-identical on all 68 of MDMx's stored runs
   (48 HMD, 14 WPP, 6 US).
2. **The sampler is R's sampler.** Driven by R's own random-number generators (lifex's replay
   mode), lifex reproduces R's chains draw by draw, within R's printed precision, for 160,000
   iterations of an HMD run, including the stretch where bayesLife's λ_k step sticks for 24,645
   iterations. With lifex's own generators, every step leaves its exact conditional unchanged
   (step tests) and the whole sweep passes Geweke's joint-distribution test.
3. **MortCast and the Raftery-Lewis diagnostic are exact.** On the inputs MDMx gave MortCast in
   its chapter 12, lifex's schedules equal R's bit for bit (R's results written with 17 digits) in
   all 48 HMD runs (10,140,400 rates) and all 14 WPP runs (23,290,600). On R's stored chains,
   lifex's `e0.diagnose` gives the status and the iterations needed that MDMx's R driver recorded
   at its last check, in all 65 runs compared (48 HMD, 6 US, 11 WPP), including bayesTFR #15's
   failure in one US run.
4. **The forecasts from R's chains are exact.** From R's stored chains, lifex recomputes MDMx's
   final forecast of every run to R's 15 digits: all 48 HMD runs (753,000 quantiles), all 6 US
   runs (91,200) and all 11 distinct WPP runs (1,374,000; the other 3 of the 14 are copies), with
   lifex estimating the gap model itself (with MDMx's patches where MDMx applied them); its
   estimates equal R's in every run.
5. **lifex alone differs from R no more than R differs from itself.** With its own chains,
   convergence loop, gap model and forecasts, lifex's forecasts of all 48 HMD runs, the 6 US runs
   and 3 WPP runs differ from R's stored forecasts by 0.004 to 0.085 years on average (by sex,
   horizon and quantile), with no bias (mean signed differences at most 0.005 years). On the
   eight HMD runs and all six US runs that R reran with another seed, R's rerun differs from R's
   stored forecast by the same amounts (section 6).
6. **Speed.** At equal iterations the MCMC is 22 to 32 times faster than R on one thread and 57 to
   83 times faster on four. Whole runs, convergence loop and forecast included: the 48 HMD runs
   took lifex 1.4 hours on a busy M1 against R's 41.9 hours (mostly on the M4); 3 WPP runs 1.2
   hours against 50.6 (both on the M1). MDMx's final forecast of a WPP run from R's chains takes
   lifex 4 to 7 minutes against R's 2.8 to 4.1 hours. The gap model's estimation on wpp2019
   takes R 26 s (hett builds an 11,900 x 11,900 matrix at each of its 93 likelihood
   evaluations); lifex computes the same numbers in a few milliseconds.
7. **Not yet shown:** R's rerun of a WPP run as the yardstick (running on the M4), and the
   evaluation's scores recomputed from lifex's forecasts (section 9).

## 2. What was compared

| Data | Runs | Where |
|---|---|---|
| bayesLife's bundled wpp2019 (180 countries, 1950-2020) | the repository's tests | in CI on macOS, Linux and Windows |
| Synthetic files (gaps, outliers, include codes 0-2, windows) | the repository's tests | in CI |
| MDMx's HMD runs (release of 29 October 2026): origins 1900-2015 every five years, full history and last 50 years | 48 | locally; R's chains copied read-only from the M4 |
| MDMx's WPP 2024 runs (chapter 12 of the WPP book) | 14, of which 11 distinct: at the origins 1985, 1990 and 1995 the full-history and 50-year runs have byte-identical inputs and settings, so MDMx ran each once and copied its results (`full-1990`, `full-1995` and `win-1985` are copies) | locally, but for the forecast parity of 6 runs, made on the M4, where their chains are |
| MDMx's US state runs (USMDB) | 6 | locally |

R 4.5.3, bayesLife 5.3-1, bayesTFR 7.4-5, hett 0.3-3, coda 0.19-4.1, on an M1 Max. The CI runs
every exact test on macOS, Linux and Windows; elsewhere than Apple Silicon the system's `log`,
`exp` and `pow` may differ from Apple's in the last bit, and the tests allow for that (section 8).

## 3. The deterministic pieces (plan, section 6.1)

| Piece | Check | Result |
|---|---|---|
| `pnorm`, `dnorm` | 2,296 values on grids reaching the tails | bit-identical |
| `dgamma` | 304 values | within 1.7e-13 (R's `ebd0` not ported; bayesLife's shapes are exact) |
| `lgamma` (`lgammafn`, `gammafn`, `lgammacor`) | 447 values | bit-identical |
| Truncated-normal density and constant (`dnorm.trunc`, `par.integral`) | 604 values | bit-identical |
| The spread look-up (`loess.lookup`, `cut()`) | 5,107 values, every break point, both ends, outside | identical |
| The double logistic (`g.dl6`) | 1,320 values | bit-identical |
| A country's log-density | 360 values | bit-identical (exact kernel); within 3.5e-15 (fast kernel) |
| The world-level log-densities | 400 values | bit-identical; `logdensity.lambda` within 5.1e-15 (through `dgamma`) |
| `e0mcmc1y.options()` | 104 values | bit-identical |
| Data preparation | wpp2019, a synthetic file, and all 68 stored runs | bit-identical: on the runs, 912 HMD, 304 US and 2,306 WPP population-runs, with 60,494, 13,248 and 110,140 gains |
| The female projection and the draws a prediction uses | 9,300 trajectory values, 29 reconstructed medians | bit-identical |
| `run.e0.mcmc.extra` (populations added after the world fit) | 720 values | within 5.0e-15 |
| coda's Gelman-Rubin and effective sample size | simulated chains | R-hat bit-identical; effective sizes within 1.9e-15 |
| R's `nlm` | nine test functions (smooth, kinked, non-finite values; codes 1, 2, 3; R's error) | results and all 776 evaluated points and values bit-identical |
| `lm.fit`, `lm.wfit` (LINPACK `dqrdc2`, `dqrsl`, `dqrls`; reference BLAS) | 2,710 values | bit-identical |
| The gap model (`e0.jmale.estimate`, hett's `tlm`) | wpp2019: 12 iterations on 11,900 rows; 24 on ten countries | every iteration and every `dof.profile` evaluation bit-identical |
| The male projection (`.do.jmale.predict`) | 5,940 + 5,940 trajectory values on wpp2019, with lifex's own gap estimates | bit-identical |
| MortCast's life tables (`doLifeTable1y`, `doLifeTable`, `life.table()`) | 7,406 tables x 9 columns | bit-identical |
| `leecarter.estimate`, `lileecarter.estimate`, `ultimate.bx`, `rotate.leecarter`, `.kranges` | 1,100 ages x 6 and 306 periods x 2; 1,812 rotated values; 1,140 k ranges | bit-identical |
| `mortcast()` (the bisection on k in `LCEoKtC`) | 40,754 rates, 25,752 life-table rows x 3, 570 e0 reached | bit-identical |
| coda's `raftery.diag` | synthetic series: 280 values and 26 "Error" results | identical |
| bayesLife's `e0.diagnose` (bayesTFR's `.do.diagnose`, `tfr.raftery.diag`) | a short run of the annual model on five wpp2019 countries, three settings: status, `iter.needed`, `iter.total`, `use.nr.traj`, 192 medians, 774 per-chain N; R's errors | identical, with R's messages |

Two things made exactness possible: R's arm64 build fuses `a * b + c` into one operation where
clang (the C code) and gfortran (LINPACK and the BLAS) do, and lifex fuses the same operations
(and none in MortCast, whose CRAN binary for arm64 has no fused operations);
and every number lifex reads is read from the file bayesLife read (MDMx's tab-separated files,
written with 15 digits), because R's parser is not correctly rounded beyond 15 digits on Apple
Silicon.

## 4. The sampler (plan, sections 6.2-6.4)

**Replay against R.** lifex's replay mode draws from R's own generators (`set.seed`'s
Mersenne-Twister, inversion normals, `exp_rand`, `rgamma`, `rt`, `sample()`; 12,338 draws
bit-identical) in bayesLife's order of draws, so that one chain can be compared with R's
sequential chain draw by draw:

| Chain | Agreement with R |
|---|---|
| wpp2019, 300 iterations, every draw | within 5.1e-15 (R writes 15 digits) |
| Synthetic file, 200 iterations, both kernels (a CI test) | within 4.9e-15 |
| HMD `full-2015`, 40,000 iterations from R's chain-2 start, in the region where λ_k sticks, both kernels | within 5.2e-15; R's 24,645-iteration stay and its escape reproduced |
| HMD `full-2015`, 160,000 iterations (8,001 stored draws) from bayesLife's start | within 5.2e-15 |

This settled the one open question of Phase 1 (more time at low λ_k in lifex's chains than in
R's in a small sample of chains): the two samplers are the same transition kernel, and R's own
chains stay in that region as long.

**Step tests.** Each step, applied once to 40,000 exact draws of its conditional, leaves it
unchanged (Kolmogorov-Smirnov p from 0.04 to 0.91), for every world and country parameter, ω and
the λs, including the k and λ_k steps with 36 countries in the sticky region.

**Geweke's test** of the whole sweep: largest |z| from 1.99 to 2.84 over 38 statistics in five
designs of 200,000 to 6,400,000 draws, against the joint distribution bayesLife's conditionals
define (its world-level prior is the stated prior times K^C, a behaviour recorded in
`docs/upstream-issues.md` and reported as bayesLife #21).

**Posterior parity on HMD `full-2015`** (two lifex runs of three chains of 160,000 iterations from
R's starting values, against R's stored run and R's rerun with another seed): the world
parameters other than k and λ_k within |z| 3.14 in every comparison; the countries' z-statistics
with sd 0.97 to 1.35 and 0.23 % to 1.16 % beyond 3. R against R gives sd 0.81 and 0.12 %, lifex
against lifex 1.63 and 2.89 %. The plan's criterion (at most 1 % beyond 3) fails only in the
comparisons with lifex's run A, whose chain 2 spent a long stretch where λ_k sticks; the replay
above shows that R's chains do the same, so the excess is the slow mixing of bayesLife's k block,
which both engines share, not a difference between them (`docs/phase-1.md`).

## 5. The forecasts from R's chains (plan, section 6.5)

`lifex forecast-from-r` reads a run's stored R chains and recomputes MDMx's final forecast with
R's generators and seeds (each chain predicts from all its stored draws after burn-in with seed +
chain; the gap model; the male projection; MDMx's lower bound; pooled quantiles, the low tail and
the bound's counts). lifex estimates the gap model itself, with MDMx's patches where MDMx's driver
applies them.

| Data | Runs | Quantiles (female, male, both) | Agreement with R's `forecasts.csv` | Gap estimates |
|---|---|---|---|---|
| HMD | 48 | 753,000 | all to R's 15 digits (largest relative difference 2.0e-15) | identical in all 48 (22 with MDMx's patches BL-5 and BL-6; 40 with equation 2's σ substituted) |
| US | 6 | 91,200 | all to R's 15 digits (largest 1.0e-15) | identical in all 6 |
| WPP | 11 (every distinct run) | 1,374,000 | all to R's 15 digits (largest 1.6e-15) | identical in all 11 (2 with MDMx's patch BL-19; 3 with equation 2's σ substituted) |

The WPP runs were compared where their chains are: `full-2005`, `full-2010` and `full-2015` on this
Mac; `full-1985`, `full-2000`, `win-1990`, `win-1995`, `win-2000` and `win-2015` on the M4 (the same
lifex and scripts); `win-2005` and `win-2010` on this Mac, with their chains copied from the M4. In
those two 50-year windows bayesLife's covariate year (the first year of the data) is observed in
only two countries of about 170, whose windows start earlier than the others' (bayesLife #10), so
MDMx's driver estimated the gap model with its patch and a later reference year (MDMx's BL-19: the
patch whenever that year is observed in fewer than half of the populations). `bench/r_gap_estimates.R` applied the patch only before 1953 at first, and R's
estimation then failed there as bayesLife does unpatched ("NA/NaN/Inf in 'y'"); it now applies
MDMx's whole rule, as lifex does (`job::mdmx_gap_options`), and the rule gives the reference year
MDMx's driver recorded in all 68 stored runs. (`lifex forecast-from-r` used that year but wrote
1953 to its `gap.csv` in these two runs; it now writes the year used, as MDMx's driver does.)

The low tail (`lowtail.csv`: the share of trajectories below 20 years, equal to R's 15 digits) and
the lower bound's redraws and clamps (`redraws.csv`; 411 redraws in the HMD runs, none in the US
and WPP runs, no clamp) are the same as R's in every run.

**MortCast on MDMx's runs.** `bench/mortcast_inputs.py` rebuilt the work folder that MDMx's
`mdmx.bayeslife.schedules` gives `R/mortcast_schedules.R` in its first call, for every bayesLife
run of chapter 12 (each population's smoothed rates over its fitting window; bayesLife's median
e0 after the origin), and `bench/mortcast_parity_all.sh` ran MDMx's own R script, the same calls
at full precision and `lifex mortcast` on each:

| Data | Runs | Rates (ages x years x sexes x populations) | Agreement with R |
|---|---|---|---|
| HMD | 48 | 10,140,400 | all bit-identical to R's 17-digit results (within 5.3e-15 of R's 15-digit `mx.csv`) |
| WPP | 14 | 23,290,600 | all bit-identical to R's 17-digit results (within 5.3e-15 of R's 15-digit `mx.csv`) |

**From R's chains to the schedules.** `lifex forecast-from-r --rates` on HMD `full-2015` (R's
chains, then MortCast on the median forecast) gives the schedules of MDMx's R pipeline (R's
forecast, read from its 15-digit file, then MDMx's R script) within 1.7e-14 relative for all
393,900 rates; the targets differ only by R's 15-digit rounding (at most 8.8e-16), and no bisection
step changed.

**Raftery-Lewis on MDMx's runs.** `lifex forecast-from-r` also runs `e0.diagnose` on R's stored
chains of the world fit (thinning `diag_thin`, MDMx's burn-in); `bench/compare_raftery.py` compares
its result with the world rows of the R driver's last check:

| Data | Runs | Status green | Red, with `iter.needed` | Red, bayesTFR #15 ("a parameter is constant within a chain") | Agreement with R |
|---|---|---|---|---|---|
| HMD | 48 | 38 | 10 | 0 | identical in all 48 |
| US | 6 | 0 | 5 | 1 | identical in all 6 |
| WPP | 11 (every distinct run) | 0 | 11 | 0 | identical in all 11 |

The same parity runs again reproduced every forecast quantile (to R's 15 digits) and every gap
estimate.

## 6. lifex alone, against R and against R itself (plan, section 6.5)

`lifex run-job` does one of MDMx's runs from lifex's own random streams, as MDMx's driver does it
with R: the chains from bayesLife's random starts; MDMx's convergence loop (world R-hat other than
k and λ_k at most 1.05, and the chains' forecasts at the check year within 0.1 years for the
median and 0.2 for the bounds; otherwise the chains are extended, up to five loops); the added
populations; the gap model; the final forecast; MDMx's files. Its forecasts cannot equal R's,
because the random numbers differ. The question is whether they differ from R's by more than R's
own forecasts differ from themselves.

Two yardsticks of R against itself, each measured as the difference from R's stored forecast:

* **R, same chains:** R's stored chains forecast again with unrelated trajectory seeds
  (`lifex forecast-from-r --seed`, which reproduces R exactly from given chains and seeds). It
  measures the trajectories' sampling noise only.
* **R, rerun:** MDMx's own driver run again with another seed on the M4, the whole run (MCMC,
  convergence loop, added populations, gap model, forecast), its chains then forecast with
  unrelated trajectory seeds. It measures everything a second run of R changes. (MDMx's driver
  forecasts chain c with `set.seed(seed + c)`, so a rerun with seed + 1 shares two of its three
  chains' trajectory streams with the stored run, which would make it look closer than it is; from
  the rerun's chains lifex reproduces the rerun's own forecast exactly, with R's seeds, in all eight
  HMD and six US reruns.)

The tables give the mean absolute difference from R's stored forecast, in years, over every
population of the run (the world fit and the added populations) and every year of the horizon
band, pooled over runs, and in brackets the share of cells within MDMx's convergence tolerances
(0.1 years for the median, 0.2 for the other points).

**All 48 HMD runs.** lifex's run against R's stored run, beside R's stored chains forecast again:

| Sex | Horizon | Quantile | lifex | R, same chains |
|---|---|---|---|---|
| female | 1-15 | median | 0.0142 (99.9 %) | 0.0133 (100.0 %) |
| female | 1-15 | 2.5 % | 0.0323 (99.9 %) | 0.0320 (99.9 %) |
| female | 1-15 | 97.5 % | 0.0262 (100.0 %) | 0.0264 (100.0 %) |
| female | 16-50 | median | 0.0290 (98.2 %) | 0.0258 (99.1 %) |
| female | 16-50 | 2.5 % | 0.0712 (95.0 %) | 0.0696 (95.7 %) |
| female | 16-50 | 97.5 % | 0.0490 (99.4 %) | 0.0475 (99.5 %) |
| male | 1-15 | median | 0.0164 (99.8 %) | 0.0156 (100.0 %) |
| male | 1-15 | 2.5 % | 0.0500 (99.0 %) | 0.0498 (98.7 %) |
| male | 1-15 | 97.5 % | 0.0372 (99.8 %) | 0.0376 (99.8 %) |
| male | 16-50 | median | 0.0326 (97.2 %) | 0.0298 (97.8 %) |
| male | 16-50 | 2.5 % | 0.0847 (92.5 %) | 0.0853 (92.6 %) |
| male | 16-50 | 97.5 % | 0.0610 (97.8 %) | 0.0612 (97.7 %) |

**The eight HMD runs R reran** (`full-1920`, `full-1935`, `full-1955`, `full-1975`, `full-2005`,
`win-1950`, `win-1985`, `win-2015`), with both yardsticks:

| Sex | Horizon | Quantile | lifex | R, rerun | R, same chains |
|---|---|---|---|---|---|
| female | 1-15 | median | 0.0123 (100.0 %) | 0.0126 (100.0 %) | 0.0122 (100.0 %) |
| female | 1-15 | 2.5 % | 0.0304 (99.9 %) | 0.0300 (100.0 %) | 0.0291 (99.9 %) |
| female | 1-15 | 97.5 % | 0.0257 (100.0 %) | 0.0244 (100.0 %) | 0.0254 (100.0 %) |
| female | 16-50 | median | 0.0249 (99.4 %) | 0.0249 (99.4 %) | 0.0235 (99.6 %) |
| female | 16-50 | 2.5 % | 0.0659 (95.8 %) | 0.0647 (97.1 %) | 0.0639 (96.5 %) |
| female | 16-50 | 97.5 % | 0.0475 (99.4 %) | 0.0453 (99.5 %) | 0.0486 (99.4 %) |
| male | 1-15 | median | 0.0159 (100.0 %) | 0.0152 (100.0 %) | 0.0153 (100.0 %) |
| male | 1-15 | 2.5 % | 0.0509 (98.4 %) | 0.0503 (99.0 %) | 0.0486 (98.6 %) |
| male | 1-15 | 97.5 % | 0.0366 (100.0 %) | 0.0355 (100.0 %) | 0.0371 (99.7 %) |
| male | 16-50 | median | 0.0289 (98.8 %) | 0.0279 (98.9 %) | 0.0279 (98.6 %) |
| male | 16-50 | 2.5 % | 0.0837 (93.1 %) | 0.0899 (90.8 %) | 0.0873 (92.7 %) |
| male | 16-50 | 97.5 % | 0.0582 (98.0 %) | 0.0564 (98.4 %) | 0.0626 (97.8 %) |

lifex differs from R's stored forecast as much as R's rerun does: its mean absolute difference is
within 0.0025 years of the rerun's in 11 of the 12 cells, larger in some and smaller in others,
and smaller than the rerun's in the twelfth (men, beyond 15 years, the 2.5 % point). The mean
signed difference of lifex's forecasts from R's is at most 0.005 years in any sex, band and
quantile over the 48 runs (no bias). R's rerun and R's same chains differ from the stored run by similar amounts, so at
these runs' sizes most of the difference between any two runs is the trajectories' sampling
noise.

**The convergence loop.** lifex needed as many loops as R in 34 of the 48 HMD runs, one fewer
in 4, two fewer in 2, one more in 7 and two more in 1. R itself needed 2 loops in its stored run of
`full-1955` and 3 in its rerun, and 4 in its stored run of `full-1935` and 3 in its rerun. In
`win-1920` neither lifex nor R met the rule in five loops (R also failed it in `full-1920`,
`win-1915` and `win-1945`); both then forecast from the chains as they are.

**All 6 US runs**, which R also reran (on the M4; from the reruns' chains lifex reproduces each
rerun's own forecast exactly, with R's seeds). The US forecasts end 20 years after the origin, so
the second band is 16-20 years:

| Sex | Horizon | Quantile | lifex | R, rerun | R, same chains |
|---|---|---|---|---|---|
| female | 1-15 | median | 0.0080 (100.0 %) | 0.0081 (100.0 %) | 0.0074 (100.0 %) |
| female | 1-15 | 2.5 % | 0.0186 (100.0 %) | 0.0179 (100.0 %) | 0.0178 (100.0 %) |
| female | 1-15 | 97.5 % | 0.0158 (100.0 %) | 0.0164 (100.0 %) | 0.0152 (100.0 %) |
| female | 16-20 | median | 0.0129 (100.0 %) | 0.0132 (100.0 %) | 0.0112 (100.0 %) |
| female | 16-20 | 2.5 % | 0.0299 (100.0 %) | 0.0300 (100.0 %) | 0.0286 (100.0 %) |
| female | 16-20 | 97.5 % | 0.0249 (100.0 %) | 0.0237 (100.0 %) | 0.0227 (100.0 %) |
| male | 1-15 | median | 0.0120 (100.0 %) | 0.0117 (100.0 %) | 0.0110 (100.0 %) |
| male | 1-15 | 2.5 % | 0.0299 (100.0 %) | 0.0294 (100.0 %) | 0.0294 (100.0 %) |
| male | 1-15 | 97.5 % | 0.0276 (100.0 %) | 0.0280 (100.0 %) | 0.0272 (100.0 %) |
| male | 16-20 | median | 0.0194 (100.0 %) | 0.0186 (100.0 %) | 0.0175 (100.0 %) |
| male | 16-20 | 2.5 % | 0.0462 (100.0 %) | 0.0423 (100.0 %) | 0.0440 (100.0 %) |
| male | 16-20 | 97.5 % | 0.0389 (100.0 %) | 0.0383 (99.9 %) | 0.0358 (100.0 %) |

lifex is within 0.0039 years of R's rerun in every cell, larger in 7 and smaller in 5; for both
sexes together, the median at 1-15 years differs from R's stored forecast by 0.0097 years for
lifex, 0.0095 for R's rerun and 0.0088 for R's same chains. R's rerun differs from R's stored
forecast more than R's same chains forecast again does in 11 of the 12 cells, probably because
these runs converged in one loop (7,500 trajectories per chain), so a second MCMC run's own noise
shows; lifex's forecasts carry the same noise. Both second runs lie slightly below R's stored
forecast in every sex, band and quantile (mean signed differences -0.0005 to -0.0041 years for
lifex, -0.0008 to -0.0047 for R's rerun; R's same chains -0.0011 to 0.0027), which points to the
stored runs' own MCMC noise rather than to lifex. Every run converged in one loop: lifex's, R's stored runs and R's reruns. lifex's six runs
took 8.7 minutes in all on the M1 (70 to 102 seconds each), R's stored runs 4.4 hours on the M4
(section 7).

**Three WPP runs** (`full-2005`, `full-2010`, `full-2015`, whose R chains are on this Mac; 167 to
171 countries; R's rerun of `full-2010`, about 14 hours, is running on the M4):

| Sex | Horizon | Quantile | lifex | R, same chains |
|---|---|---|---|---|
| female | 1-15 | median | 0.0038 (100.0 %) | 0.0031 (100.0 %) |
| female | 1-15 | 2.5 % | 0.0077 (100.0 %) | 0.0070 (100.0 %) |
| female | 1-15 | 97.5 % | 0.0080 (100.0 %) | 0.0070 (100.0 %) |
| female | 16-50 | median | 0.0087 (100.0 %) | 0.0061 (100.0 %) |
| female | 16-50 | 2.5 % | 0.0172 (100.0 %) | 0.0150 (100.0 %) |
| female | 16-50 | 97.5 % | 0.0167 (99.9 %) | 0.0133 (100.0 %) |
| male | 1-15 | median | 0.0050 (100.0 %) | 0.0044 (100.0 %) |
| male | 1-15 | 2.5 % | 0.0154 (100.0 %) | 0.0149 (100.0 %) |
| male | 1-15 | 97.5 % | 0.0139 (100.0 %) | 0.0133 (100.0 %) |
| male | 16-50 | median | 0.0115 (100.0 %) | 0.0094 (100.0 %) |
| male | 16-50 | 2.5 % | 0.0296 (100.0 %) | 0.0278 (100.0 %) |
| male | 16-50 | 97.5 % | 0.0244 (99.9 %) | 0.0215 (100.0 %) |

Here lifex's differences are larger than those of R's same chains forecast again, by 0.0005 to
0.0035 years: with 23,500 to 31,500 trajectories per chain for about 170 countries the
trajectories' sampling noise is small, so the noise of a second MCMC run, which "R, same chains"
leaves out (and which the HMD reruns show R's own reruns to have as much as lifex), is most of the
difference. At least 99.9 % of the cells of every row are within MDMx's tolerances, and the mean
signed difference is at most 0.002 years.
lifex needed 4 loops in `full-2005` (R 5) and 3 in the other two (R 3).

**The forecasts' e0 errors.** As a sensitivity of the evaluation's scores (not MDMx's chapter
12, which scores schedules and other families in its own life table), `bench/e0_scores.py` scores
each run's median e0 against the e0 observed after the origin, as the latest run's input files hold
them (to 2015; MDMx's masked years left out), with the coverage of the 80 % and 95 % intervals:

| Data | Cells (run, population, sex, year) | lifex's MAE minus R's, pooled by sex and band | Per run, sex and band: largest difference, lifex (R's same chains) | Coverage |
|---|---|---|---|---|
| HMD, 48 runs | 57,560 | at most 0.0009 years | 0.025 (0.020) years | within 0.001 of R's |
| US, 6 runs | 7,060 | at most 0.0043 years | 0.0066 (0.0033) years | within 0.002 of R's |
| WPP, 3 runs | 4,990 | at most 0.0002 years | 0.0003 (0.0003) years | within 0.001 of R's |

lifex's forecasts score as R's own do: the differences are of the size that forecasting R's chains
again with other seeds gives, in both directions (mean difference -0.0003 years on the HMD).

## 7. Speed

The MCMC at equal iterations, on the M1 Max (`docs/phase-1.md`):

| Data | R | lifex, 1 thread | lifex, 4 threads |
|---|---|---|---|
| wpp2019, 180 countries | 61.8 ms per iteration | 26x | 76x |
| HMD `full-2015`, 36 populations | 13.0 ms | 21.6x | 57x |
| HMD `win-2015`, 36 populations | 11.6 ms | 32x | 77x |
| WPP `full-2010`, 170 countries | 58.9 ms | 29x | 83x |

Whole steps of MDMx's runs:

| Step | R | lifex | Notes |
|---|---|---|---|
| HMD `full-2015`, the whole run (3 chains of 160,000 iterations, the checks, the added populations, the forecast) | 2,790 s (M4) | 117.5 s (M1) | one loop each |
| All 48 HMD runs, whole | 41.9 hours (45 runs on the M4, 3 on the M1) | 1.4 hours (M1) | lifex with three threads per run, under a load average of 13 to 17 from other work |
| All 6 US runs, whole | 4.4 hours (M4) | 8.7 minutes (M1) | one loop each |
| WPP `full-2005`, `full-2010`, `full-2015`, whole | 50.6 hours (M1) | 1.2 hours (M1) | R 5, 3 and 3 loops; lifex 4, 3 and 3 |
| WPP `full-2005`, the final forecast from the chains (3 x 39,500 trajectories, 171 countries) | 14,906 s | 418 s | lifex under a load average of about 14 |
| WPP `full-2010` and `full-2015`, the same (3 x 23,500 trajectories) | 10,342 and 10,137 s | 236 and 233 s | |
| MortCast's schedules for MDMx's chapter 12 (first call, every run) | 28.4 s (48 HMD runs), 35.6 s (14 WPP runs) | 10.5 s, 16.6 s | R's times include starting R for each run; MortCast's own work is compiled C in R too |
| The gap model's estimation on wpp2019 (11,900 rows) | 26 s | about 0.01 s | hett builds the n x n matrix `Z %*% solve(Z'Z) %*% t(Z)` at every evaluation; lifex computes the same numbers without it |

The figures quoted to Hana Ševčíková (about 22x on one thread and 57x on four; a run's sampling
in about 1.5 minutes against 36) come from the HMD `full-2015` rows: 21.6x and 57x, and sampling of
100 s (about 1.7 minutes) against R's 2,008 s (M4) and 2,188 s (M1).

## 8. On other systems

The CI runs every test on macOS, Linux and Windows. lifex's own arithmetic is the same on all
three (it fuses exactly the operations R's arm64 build fuses, with `f64::mul_add`), but `log`,
`exp` and `pow` come from each system's mathematical library. On Linux and Windows:
`lgamma`, `lm.fit` and `lm.wfit` are still bit-identical to R on Apple Silicon; R's generators
agree within 1e-14; and `nlm`'s finite differences turn a last-bit difference in `log` into a
small change of path, so that hett's degrees of freedom on the small wpp2019 problem agree to
about 7e-7. A pure-Rust mathematical library would give the same bits everywhere (plan, 6.7).

## 9. Not yet shown

* **R's rerun** of WPP `full-2010` as the yardstick (running on the M4, about 14 hours; HMD: eight
  whole runs, US: all six, section 6).
* **The evaluation's scores in full** (MDMx's chapter 12: schedules, WIS, the overall comparison)
  recomputed from lifex's forecasts, as a sensitivity outside the record; section 6 has the e0
  errors only. MortCast is now in lifex (`lifex run-job --rates` writes the schedules of MDMx's
  first MortCast call); MDMx's later calls, which adjust the targets in MDMx's own life table, and
  the scoring are MDMx's Python.
* **lifex's own runs of the other eight distinct WPP runs** (section 6 has three): their data
  preparation and their forecasts from R's chains are exact (sections 3 and 5).

The stop rule of the scoping plan (section 9: stop if forecasts or scores differ from R by more
than R differs from itself, unexplained) is Sam's to apply.

## 10. How to reproduce

From the repository root, with R 4.5.3 and the packages above:

```
cargo test --workspace                                  # every exact, step and replay test
Rscript --vanilla fixtures/make_fixtures.R              # the fixtures, from R
Rscript --vanilla fixtures/make_fixtures_nlm.R
cargo build --release
# locally, on MDMx's runs (outputs outside the repository):
bash bench/check_prepared_all.sh <batch results> <outdir>
GAP=own bash bench/forecast_parity_all.sh <batch results> <outdir> <patches file> <chains folders>
bash bench/native_all.sh <batch results> <outdir> <chains folders>
python3 -I bench/summarise_native.py <outdir> <summary csv> <batch results>
# R against R: bench/r_rerun_job.sh where the batch is, then bench/collect_reruns.sh and
bash bench/yardstick_reruns.sh <batch results> <native outdir> <reruns folder> <out>
python3 -I bench/summarise_native.py <out> <summary csv> <batch results> <native outdir>
```
