# lifex against R bayesLife 5.3-1: the parity report

December 2026. lifex is a port to Rust of what MDMx uses of bayesLife 5.3-1 (the annual e0 model),
its joint female-male gap model, MortCast 2.8-0's `mortcast()` as MDMx calls it, and the
Raftery-Lewis diagnostic of bayesLife's `e0.diagnose`. This report gathers the evidence that
lifex computes what R computes, in the order of the validation plan of the MDMx project's scoping
study for lifex (its section 6), and states what is not yet shown. The detailed records are `docs/phase-1.md` and `docs/phase-2.md`.

Results on the Human Mortality Database (HMD), on MDMx's WPP 2024 runs and on its US state runs
are reported as test statistics only (counts, differences, times): their inputs, chains and
forecasts stay on the machines that ran them, with the MDMx project's working files. The
repository's tests use bayesLife's bundled `wpp2019` data and synthetic data. Two Macs ran the
comparisons: "the M1" (also "this Mac"), an Apple M1 Max, and "the M4", an Apple M4 Max;
`docs/performance.md` has public comparisons on wpp2019 that anyone can rerun.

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
   eight HMD runs, all six US runs and the WPP run that R reran with another seed, R's rerun
   differs from R's stored forecast by the same amounts (section 6).
6. **Speed.** At equal iterations the MCMC is 22 to 32 times faster than R on one thread and 57 to
   83 times faster on four. Whole runs, convergence loop and forecast included: the 48 HMD runs
   took lifex 1.4 hours on a busy M1 against R's 41.9 hours (mostly on the M4); 3 WPP runs 1.2
   hours against 50.6 (both on the M1). MDMx's final forecast of a WPP run from R's chains takes
   lifex 4 to 7 minutes against R's 2.8 to 4.1 hours. The gap model's estimation on wpp2019
   takes R 26 s (hett builds an 11,900 x 11,900 matrix at each of its 93 likelihood
   evaluations); lifex computes the same numbers in a few milliseconds.
7. **The evaluation's scores from lifex's forecasts are R's, within R's own variation.** MDMx's
   chapter 12 of each book, run read only with lifex's forecasts in place of R's (all 48 HMD runs,
   all 6 US runs, 3 WPP runs): no entry changes its place in any of the books' 94 overall
   comparisons; the headline shares of first places move by at most 0.32 points (the HMD's flow
   field 86.25 % with R, 86.17 % with lifex; the US's flow-field trend 58.16 % and 57.84 %; WPP's
   bayesLife 91.55 % and 91.70 %); every printed number that moves, moves in its last digit. On the
   jobs R reran, lifex's scores are as far from R's stored scores as R's reruns' are (a job's mean
   relative change: HMD 0.0016 against 0.0017 and 0.0019 for R's two reruns, US 0.0016 against
   0.0018, WPP 0.0003 against 0.0004), and four lifex runs of the HMD's eight jobs and of the US's
   six bracket R's reruns. With R's own forecasts,
   the same read-only run of the three chapters reproduces every published number (section 9).
8. **The stop rule: lifex passes.** Nothing in the forecasts or the scores differs from R by more
   than R differs from itself without a match in R's own runs. Three findings beyond a single R
   rerun (lifex's first run of the HMD's rerun jobs moves more printed numbers than R's rerun; lifex's
   male e0 MAE on those jobs is higher, as are those of R's second rerun and R's same chains; one US
   run whose k block stuck in a chain, as in R's stored run and three of R's five reruns of that job)
   are each matched by R's own runs (section 9.6).
9. **Not yet shown:** lifex's own runs of the other eight distinct WPP runs, and the WPP book's HIV
   batch and the US book's national runs end to end (section 10).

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
  HMD reruns, all six US reruns and the WPP rerun.)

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
`win-1950`, `win-1985`, `win-2015`), with both yardsticks; R reran them twice, with seed + 1 and with
seed + 2 (from each rerun's chains lifex reproduces that rerun's own forecast exactly, with R's
seeds):

| Sex | Horizon | Quantile | lifex | R, rerun | R, second rerun | R, same chains |
|---|---|---|---|---|---|---|
| female | 1-15 | median | 0.0123 (100.0 %) | 0.0126 (100.0 %) | 0.0135 (100.0 %) | 0.0122 (100.0 %) |
| female | 1-15 | 2.5 % | 0.0304 (99.9 %) | 0.0300 (100.0 %) | 0.0314 (99.9 %) | 0.0291 (99.9 %) |
| female | 1-15 | 97.5 % | 0.0257 (100.0 %) | 0.0244 (100.0 %) | 0.0258 (100.0 %) | 0.0254 (100.0 %) |
| female | 16-50 | median | 0.0249 (99.4 %) | 0.0249 (99.4 %) | 0.0276 (98.8 %) | 0.0235 (99.6 %) |
| female | 16-50 | 2.5 % | 0.0659 (95.8 %) | 0.0647 (97.1 %) | 0.0736 (94.1 %) | 0.0639 (96.5 %) |
| female | 16-50 | 97.5 % | 0.0475 (99.4 %) | 0.0453 (99.5 %) | 0.0486 (99.5 %) | 0.0486 (99.4 %) |
| male | 1-15 | median | 0.0159 (100.0 %) | 0.0152 (100.0 %) | 0.0165 (100.0 %) | 0.0153 (100.0 %) |
| male | 1-15 | 2.5 % | 0.0509 (98.4 %) | 0.0503 (99.0 %) | 0.0524 (98.4 %) | 0.0486 (98.6 %) |
| male | 1-15 | 97.5 % | 0.0366 (100.0 %) | 0.0355 (100.0 %) | 0.0368 (99.7 %) | 0.0371 (99.7 %) |
| male | 16-50 | median | 0.0289 (98.8 %) | 0.0279 (98.9 %) | 0.0298 (99.0 %) | 0.0279 (98.6 %) |
| male | 16-50 | 2.5 % | 0.0837 (93.1 %) | 0.0899 (90.8 %) | 0.0909 (90.6 %) | 0.0873 (92.7 %) |
| male | 16-50 | 97.5 % | 0.0582 (98.0 %) | 0.0564 (98.4 %) | 0.0593 (97.7 %) | 0.0626 (97.8 %) |

lifex differs from R's stored forecast as much as R's reruns do: its mean absolute difference is
within 0.0025 years of the first rerun's in 11 of the 12 cells, larger in some and smaller in others,
and smaller than the first rerun's in the twelfth (men, beyond 15 years, the 2.5 % point); it is
smaller than the second rerun's in all 12 cells. The mean signed difference of lifex's forecasts
from R's is at most 0.005 years in any sex, band and quantile over the 48 runs (no bias). R's reruns
and R's same chains differ from the stored run by similar amounts, so at these runs' sizes most of
the difference between any two runs is the trajectories' sampling noise.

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
171 countries; R's rerun of `full-2010` is in the next table):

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

**The WPP run R reran** (`full-2010`, 170 countries). R's rerun with seed + 1 on the M4 needed 3
loops and 8.9 hours (R's stored run: 3 loops, 13.9 hours on the M1; lifex: 3 loops, 22 minutes).
From the rerun's chains lifex reproduces the rerun's own forecast exactly, with R's seeds (127,500
quantiles to R's 15 digits):

| Sex | Horizon | Quantile | lifex | R, rerun | R, same chains |
|---|---|---|---|---|---|
| female | 1-15 | median | 0.0038 (100.0 %) | 0.0040 (100.0 %) | 0.0033 (100.0 %) |
| female | 1-15 | 2.5 % | 0.0082 (100.0 %) | 0.0080 (100.0 %) | 0.0073 (100.0 %) |
| female | 1-15 | 97.5 % | 0.0082 (100.0 %) | 0.0083 (100.0 %) | 0.0076 (100.0 %) |
| female | 16-50 | median | 0.0089 (100.0 %) | 0.0092 (100.0 %) | 0.0068 (100.0 %) |
| female | 16-50 | 2.5 % | 0.0179 (100.0 %) | 0.0181 (100.0 %) | 0.0158 (100.0 %) |
| female | 16-50 | 97.5 % | 0.0183 (100.0 %) | 0.0184 (99.9 %) | 0.0141 (100.0 %) |
| male | 1-15 | median | 0.0051 (100.0 %) | 0.0053 (100.0 %) | 0.0049 (100.0 %) |
| male | 1-15 | 2.5 % | 0.0160 (100.0 %) | 0.0164 (100.0 %) | 0.0166 (100.0 %) |
| male | 1-15 | 97.5 % | 0.0145 (100.0 %) | 0.0147 (100.0 %) | 0.0150 (100.0 %) |
| male | 16-50 | median | 0.0124 (100.0 %) | 0.0127 (100.0 %) | 0.0104 (100.0 %) |
| male | 16-50 | 2.5 % | 0.0309 (100.0 %) | 0.0318 (100.0 %) | 0.0298 (100.0 %) |
| male | 16-50 | 97.5 % | 0.0268 (100.0 %) | 0.0261 (99.8 %) | 0.0237 (100.0 %) |

lifex is within 0.0009 years of R's rerun in every cell, smaller in 10 of the 12 and larger in two
(women at 1-15 years, the 2.5 % point, by 0.0002; men beyond 15 years, the 97.5 % point, by 0.0008).
For both sexes together, the median at 1-15 years differs from R's stored forecast by 0.0043 years
for lifex, 0.0045 for R's rerun and 0.0040 for R's same chains. R's rerun differs from R's stored
forecast more than R's same chains forecast again do in 10 of the 12 cells, as lifex does: the
excess of lifex over "R, same chains" in the three-run table is the noise of a second MCMC run,
which R's own rerun has as much. The mean signed difference is at most 0.003 years for lifex and
0.007 for R's rerun.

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

In short, from the HMD `full-2015` rows: the sampler is 21.6 times R's speed on one thread and 57
times on four, and a run's sampling takes 100 s (about 1.7 minutes) against R's 2,008 s (M4) and
2,188 s (M1).

## 8. On other systems

The CI runs every test on macOS, Linux and Windows. lifex's own arithmetic is the same on all
three (it fuses exactly the operations R's arm64 build fuses, with `f64::mul_add`), but `log`,
`exp` and `pow` come from each system's mathematical library. On Linux and Windows:
`lgamma`, `lm.fit` and `lm.wfit` are still bit-identical to R on Apple Silicon; R's generators
agree within 1e-14; and `nlm`'s finite differences turn a last-bit difference in `log` into a
small change of path, so that hett's degrees of freedom on the small wpp2019 problem agree to
about 7e-7. A pure-Rust mathematical library would give the same bits everywhere (plan, 6.7).

## 9. The evaluation's scores, and the stop rule

The scoping plan's stop rule (its section 9), applied as written: stop if lifex's
forecasts or scores differ from R's by more than R differs from itself, unexplained. Section 6
tested the forecasts. This section tests the scores: MDMx's chapter 12 turns bayesLife's median e0
into schedules by MortCast, calibrates them to MDMx's own life table, gives bayesLife's forecasts
intervals of two kinds, scores them beside every other entry and ranks the entries in an overall
comparison. A sensitivity outside the record: nothing of MDMx was changed.

**How.** `bench/ch12_scores.py` runs every Python cell of a book's chapter 12, in the book's own
checkout and Python, as a render does, without writing anything to the book: MDMx's artefact
store's `stage` is replaced by a version that loads each stored step when its cache key is the
reference run's and otherwise computes the step in memory, and only for the steps keyed on
bayesLife's forecasts (MortCast's schedules, made by MDMx's own `mdmx.bayeslife.schedules` with
R's MortCast through MDMx's `R/mortcast_schedules.R`); the writers of tables, figures, numbers,
provenance and the store do nothing. A variant replaces the `forecasts.csv` of named runs of the
book's main bayesLife batch, after MDMx's `offsite_runs` has read and checked R's runs; everything
downstream is MDMx's code. (The WPP book's HIV batch, the US book's national runs and the HMD runs
that the US book reads for its national look stay R's.) In a variant of the US book, one record
check is reported instead of stopping the chapter: it compares readings typed into the
configuration when the test half was looked at with the chapter's values to four decimals, and
every other bayesLife forecast fails it, R's rerun included (section 9.5).

**The pipeline reproduces the record.** With R's stored forecasts, the harness reproduces every
number of each book's chapter 12 as published, value and printed text: 5,532 numbers of the HMD
book, 6,309 of the WPP book and 2,556 of the US book. MortCast's schedules recomputed from R's
forecasts equal the stored ones in every run (48 HMD, 14 WPP, and 6 US runs under each of the US
book's two poolings). So every difference below comes from the substituted forecasts alone.

**What replaces R's forecasts.**

| Data | Runs in chapter 12 | lifex's own runs (section 6) | R's reruns | Also |
|---|---|---|---|---|
| HMD | 48 | all 48 | 8 (seed + 1), and the same 8 again (seed + 2) | lifex's runs of those 8 with three more seeds |
| US | 6 | all 6 | all 6 | |
| WPP | 14 (11 distinct) | 3 (`full-2005`, `full-2010`, `full-2015`) | `full-2010` | |

Each variant replaces some runs and leaves R's forecasts in the others: lifex on every run it has
(beside R's same chains, R's stored chains forecast again with other trajectory seeds, on the same
runs), and, on the jobs R reran, lifex, R's rerun and R's same chains each on those jobs only, so
that they are compared like with like. R's reruns are forecast with unrelated trajectory seeds, as
in section 6.

### 9.1 The scores, run by run

For each bayesLife run and each of the nine measures of the overall comparison (the MAE of female
and male e0 and of the gap; the deaths-weighted RMSE of the age-specific sex differences and of the
schedule in logit q_x; the MAE of e65 by sex; the WIS of female and male e0 with the comparison's
intervals), its mean over the run's scored points. A job's relative change is the mean over the
nine measures of |variant - R| / R.

On the jobs R reran:

| Data | Jobs | lifex | R, rerun | R, same chains | lifex further from R than R's rerun | p |
|---|---|---|---|---|---|---|
| HMD | 8 | 0.00159 | 0.00167; second rerun 0.00190 | 0.00137 | 4 of 8; 4 of 8 | 0.60; 0.74 |
| US | 6 | 0.00160 | 0.00183 | 0.00129 | 2 of 6 | 0.75 |
| WPP | 1 | 0.00028 | 0.00037 | 0.00027 | 0 of 1 | |

(p: a one-sided sign-flip permutation test over the jobs of lifex differing from R more than R's
rerun does.) By measure, the mean absolute change over those jobs (years for e0, e65 and WIS;
logit for the RMSEs):

| Measure | R's value, HMD | HMD: lifex | R, rerun | R, same chains | R's value, US | US: lifex | R, rerun | R, same chains |
|---|---|---|---|---|---|---|---|---|
| MAE, female e0 | 2.561 | 0.0035 | 0.0034 | 0.0017 | 0.579 | 0.0017 | 0.0015 | 0.0005 |
| MAE, male e0 | 3.879 | 0.0067 | 0.0036 | 0.0042 | 0.772 | 0.0011 | 0.0015 | 0.0006 |
| MAE, gap | 1.826 | 0.0029 | 0.0032 | 0.0032 | 0.616 | 0.0008 | 0.0007 | 0.0009 |
| RMSE, sex differences | 0.195 | 0.0001 | 0.0002 | 0.0002 | 0.126 | 0.00002 | 0.00004 | 0.00003 |
| RMSE, schedule | 0.246 | 0.0002 | 0.0001 | 0.0001 | 0.124 | 0.00004 | 0.00003 | 0.00002 |
| MAE, female e65 | 1.173 | 0.0011 | 0.0018 | 0.0007 | 0.352 | 0.0009 | 0.0010 | 0.0005 |
| MAE, male e65 | 1.140 | 0.0012 | 0.0006 | 0.0011 | 0.418 | 0.0010 | 0.0011 | 0.0008 |
| WIS, female e0 | 0.664 | 0.0015 | 0.0027 | 0.0013 | 0.230 | 0.0004 | 0.0006 | 0.0004 |
| WIS, male e0 | 0.844 | 0.0014 | 0.0005 | 0.0017 | 0.444 | 0.0006 | 0.0009 | 0.0011 |

lifex moves the HMD's male measures (male e0 MAE, male e65, male WIS) further from R's stored
scores than R's rerun does, and the female measures as far or less; R's same chains, which leave
the chains unchanged, also move the male measures further than R's rerun does, so R's rerun is a
close draw there. R's second rerun of these jobs (seed + 2) moves six of the nine measures further than
lifex does (female e0 MAE 0.0042, male 0.0032, gap 0.0045, sex differences 0.0003, female e65 0.0022,
male e65 0.0013, schedule 0.0001, WIS 0.0015 and 0.0019).

One rerun per job is a single draw of "another run", so lifex also ran the HMD's eight jobs with three
more seeds (four lifex runs in all; `run-job` with only the seed changed). R's rerun lies inside
lifex's spread job by job: its relative change ranks 1, 1, 3, 4, 1, 5, 3 and 5 among each job's
five runs (3 on average if lifex is R). lifex's four runs average 0.00169 (0.00159 to 0.00184 by
seed) against R's rerun's 0.00167 (permutation p = 0.47, the rerun exchanged with each lifex run
within its job). The male measures again: in all four lifex runs the male e0 MAE of these jobs is
above R's stored value, by 0.003 to 0.005 years on average, and so is that of R's same chains
(+0.0035), which differ from R's stored forecast only in the trajectories' random numbers; R's
first rerun is +0.0002 and its second rerun +0.0029. So R's stored forecast of these jobs scores slightly better for men than other
draws from its own chains do, and lifex's change there is the size of R's own chains' change. Over
all 48 runs lifex's male e0 MAE differs from R's by -0.0003 years on average (t = -0.25). With R's
second rerun in place of the first, R's rerun ranks 1, 2, 5, 1, 3, 3, 5 and 4 among each job's five
runs, and averages 0.00190 against lifex's 0.00169 (permutation p = 0.81).

The same on the US's six jobs, with lifex's three further seeds: R's rerun ranks 1, 5, 1, 5, 2 and
3 among each job's five runs; lifex's four runs average 0.00207 (0.00146 to 0.00310 by seed), R's
rerun 0.00183 (permutation p = 0.42). The largest single value is lifex's seed + 303 run of
`full-1990` (0.0081), the subject of section 9.4.

Over every run lifex replaced (48 HMD, 6 US, 3 WPP), against R's same chains on the same runs:
lifex's mean absolute change per measure is of the same size (on the HMD, from 0.0001 for the
RMSE of the sex differences to 0.0054 years for the male e0 MAE, against 0.0002 to 0.0046 for R's
same chains), and lifex's scores show no bias: the mean change over
the 48 HMD runs has |t| at most 1.4 in every measure (R's same chains: 1.5). On the US, lifex lowers
the female e0 MAE by 0.0013 years on average (t = -2.0 over six runs); R's rerun lowers it by
0.0012 (t = -1.6), with the same signs and sizes in female and male e65, so this direction belongs
to R's stored runs, not to lifex (section 6 found both second runs below R's stored forecast).
On WPP's three runs, lifex's mean absolute changes per measure are 0.00001 to 0.00021, against
0.00001 to 0.00017 for R's same chains. The largest |t| of a mean change is 4.2 for lifex: the RMSE
of the sex differences is lower by 0.00001 logit (0.02 % of R's value), a t on two degrees of
freedom (p about 0.05 before allowing for nine measures); for R's same chains it is 2.3 (the gap).
On `full-2010`, R's rerun changes that RMSE by as much as lifex does (0.00001).

### 9.2 The chapter's numbers and the overall comparisons

| Data | Variant (runs replaced) | Printed numbers that move: all (bayesLife's / SMAA / other) | Largest change of a share of first places (points) | of a mean rank | Places moved |
|---|---|---|---|---|---|
| HMD (5,532) | lifex (48) | 122 (64 / 54 / 4) | 0.21 | 0.033 | none |
| | R, same chains (48) | 123 (64 / 56 / 3) | 0.43 | 0.026 | none |
| | lifex (8 jobs) | 76 (38 / 35 / 3) | 0.23 | 0.019 | none |
| | R, rerun (8 jobs) | 35 (15 / 16 / 4) | 0.08 | 0.013 | none |
| | R, same chains (8 jobs) | 51 (26 / 22 / 3) | 0.26 | 0.015 | none |
| | lifex, seed + 101 (8 jobs) | 54 (25 / 24 / 5) | 0.24 | 0.018 | none |
| | lifex, seed + 202 (8 jobs) | 54 (24 / 26 / 4) | 0.20 | 0.018 | none |
| | lifex, seed + 303 (8 jobs) | 56 (27 / 25 / 4) | 0.19 | 0.013 | none |
| | R, second rerun (8 jobs) | 79 (37 / 34 / 8) | 0.27 | 0.018 | none |
| US (2,556) | lifex (6) | 100 (62 / 23 / 15) | 0.77 | 0.029 | none |
| | R, rerun (6) | 95 (54 / 22 / 19) | 0.48 | 0.022 | none |
| | R, same chains (6) | 82 (52 / 19 / 11) | 0.51 | 0.028 | none |
| | lifex, seed + 101 (6) | 97 (62 / 23 / 12) | 0.40 | 0.023 | none |
| | lifex, seed + 202 (6) | 73 (54 / 10 / 9) | 0.29 | 0.018 | none |
| | lifex, seed + 303 (6) | 102 (58 / 27 / 17) | 1.52 | 0.076 | none |
| WPP (6,309) | lifex (3) | 46 (25 / 15 / 6) | 0.55 | 0.007 | none |
| | R, same chains (3) | 46 (26 / 15 / 5) | 0.52 | 0.008 | none |
| | lifex (`full-2010`) | 11 (5 / 2 / 4) | 0.14 | 0.004 | none |
| | R, rerun (`full-2010`) | 13 (11 / 0 / 2) | 0.26 | 0.004 | none |
| | R, same chains (`full-2010`) | 13 (8 / 2 / 3) | 0.10 | 0.003 | none |

Every printed number that moves moves in its last printed digit (a share by one percentage point, a
mean rank by 0.01). The counts are crossings of rounding thresholds by changes of a few hundredths
of a point, so they are noisy: on the HMD's eight jobs lifex moves more printed numbers than R's
rerun (76 against 35) and more than R's same chains (51); but lifex's three other runs of these jobs
move 54 to 56 and R's second rerun 79, so it is R's first rerun, at 35, that is the low draw. No entry changes its place in
any overall comparison of any book (30 comparisons on the HMD, 16 on the US, 48 on WPP). Worded
readings (the US national section's "better", "mixed" or "worse" by a declared rule against
bayesLife's division aggregates) change in three with lifex, in seven with R's rerun and in four
with R's same chains.

### 9.3 The overall comparison with lifex in place of R

The headline view of each book (primary view, full output: the share of SMAA draws in which an
entry ranks first, %), with lifex's runs in place of R's:

| Data | Entry | R | lifex | R, rerun (its jobs) |
|---|---|---|---|---|
| HMD (48 runs) | Flow field | 86.25 | 86.17 | 86.24 |
| | bayesLife, last 50 years | 5.28 | 5.42 | 5.34 |
| | Ensemble | 3.42 | 3.38 | 3.41 |
| | Anchored MDMx, all years | 2.04 | 2.04 | 2.04 |
| | bayesLife, all years | 1.74 | 1.70 | 1.69 |
| US (6 runs) | Flow-field trend | 58.16 | 57.84 | 58.39 |
| | bayesLife | 40.62 | 40.96 | 40.37 |
| | Coherent FDM | 1.17 | 1.15 | 1.18 |
| WPP (3 of 14 runs) | bayesLife, all years | 91.55 | 91.70 | 91.62 |
| | Anchored MDMx, all years | 4.26 | 4.25 | 4.25 |
| | bayesLife, last 50 years | 3.07 | 2.92 | 3.00 |

The ranking, every headline and every place are those of the record. lifex's runs of section 6 move
a share of first places by at most 0.77 points in any comparison of any book (R's reruns: 0.48; R's
same chains: 0.52); lifex's runs with other seeds by up to 1.52 points, in one US run (section 9.4).

### 9.4 One US run, and bayesLife's k block

One of lifex's 24 US runs moves the scores more than any R run measured: seed + 303's run of
`full-1990`. Its whole forecast lies below R's stored one, by 0.014 years at 1-15 years and 0.028 at
16-20 years on average (lifex's other three runs of that job: 0.003 to 0.005 and 0.006 to 0.010; R's
rerun: 0.001 and 0.002), while its largest single differences (0.06 to 0.17 years) are of the usual
size. Replacing that job alone, it moves a share of first places by up to 0.93 points and 120
printed numbers, against 0.30 to 0.59 points and 41 to 65 numbers for lifex's other runs of the job,
0.37 points and 43 numbers for R's rerun and 0.16 and 39 for R's same chains.

The cause is bayesLife's k block (k and λ_k), whose slow mixing section 4 showed both engines share
(lifex's replay reproduces R's 24,645-iteration stay). In this run one chain stayed in the k block's
sticky region: R-hat 1.49 for k and 1.71 for λ_k, which MDMx's convergence rule leaves out, and the
shift shows in the world parameters next to them (Triangle_4 1.034, Triangle_2 1.023; the rule's limit
1.05, so the run passed). R's own stored run of the same job has the same condition (λ_k R-hat 1.69,
k 1.036), and two runs with a stuck chain differ by more than runs without. It is as frequent in R's
runs as in lifex's (λ_k R-hat above 1.1 at MDMx's last check):

| Data | R's runs (stored and reruns) | lifex's runs (all seeds) | Fisher's exact p |
|---|---|---|---|
| HMD | 1 of 56 | 3 of 72 | 0.63 |
| US | 4 of 12 | 9 of 24 | 1.00 |
| WPP | 15 of 15 | 3 of 3 | |

(on WPP, λ_k does not move at all after the burn-in in any run of either engine: R-hat infinite,
effective sample size 0), and at equal iterations (MDMx's first check, 160,000 iterations per chain)
lifex's runs meet the rest of the rule as R's do: job by job, the largest world R-hat other than k and λ_k and the chains'
largest spread at the check year are indistinguishable (HMD, 48 jobs: Wilcoxon p = 0.52 and 0.76;
US, 6 jobs: p = 0.69 and 0.22; all runs pooled: HMD p = 0.87 and 0.92, US p = 0.32 and 0.14).

R's own runs of this job show the same. R reran `full-1990` four more times (seed + 2 to + 5, on the
M4), so that the job has six R runs and four lifex runs:

| Run of US `full-1990` | k block stuck (k or λ_k R-hat above 1.1) | Median forecast's shift from R's stored, years: 1-15 / 16-20 | Job's relative change of the scores | Largest change of a share of first places (points) | Printed numbers that move |
|---|---|---|---|---|---|
| R, stored (the reference) | λ_k 1.69 | | | | |
| R, rerun (seed + 1) | no | -0.0007 / -0.0018 | 0.0011 | 0.37 | 43 |
| R, seed + 2 | λ_k 1.63, k 1.12 | -0.0080 / -0.0157 | 0.0050 | 0.37 | 65 |
| R, seed + 3 | k 1.25 | -0.0059 / -0.0141 | 0.0035 | 0.36 | 60 |
| R, seed + 4 (four loops) | k 2.28 at the first check, 1.49 at the last | -0.0107 / -0.0228 | 0.0061 | 0.51 | 92 |
| R, seed + 5 | no | -0.0002 / -0.0004 | 0.0004 | 0.21 | 33 |
| lifex | no | -0.0029 / -0.0059 | 0.0018 | 0.30 | 41 |
| lifex, seed + 101 | no | -0.0025 / -0.0058 | 0.0017 | 0.59 | 65 |
| lifex, seed + 202 | k 1.30 | -0.0053 / -0.0104 | 0.0026 | 0.34 | 57 |
| lifex, seed + 303 | λ_k 1.71, k 1.49 | -0.0138 / -0.0281 | 0.0082 | 0.93 | 120 |

(Each replaces `full-1990` alone, the other US runs R's.) R's seed + 4 rerun failed MDMx's rule at
its first three checks, its k block stuck harder than in any other run (k R-hat 2.28, 1.81 and
2.04; the chains' medians at the check year 0.117, 0.105 and 0.112 years apart, and Triangle_4 1.055
at the first), and met it at the fourth, after 640,000 iterations per chain (2.5 hours on the M4), with k
R-hat 1.49, as in lifex's seed + 303 run.

So on this job the k block sticks in R's stored run and in three of R's five reruns, and in two of
lifex's four runs, and the runs in which it sticks are the ones whose forecasts move. lifex's seed +
303 run moves further than any of R's five reruns (a relative change of 0.0082 against at most
0.0061), but ordered by the job's relative change R's and lifex's runs interleave (R, R, lifex,
lifex, lifex, R, R, R, lifex; Mann-Whitney p = 0.45 for lifex moving further), and R's seed + 4 run,
whose k block ends as stuck as that lifex run's (k R-hat 1.49 in both), moves its forecast nearly
as far (by 0.011 and 0.023 years against 0.014 and 0.028). Nothing in it belongs to lifex rather
than to bayesLife's sampler.

### 9.5 The record check of the US book's looks

The US book checks that the readings recorded for its looks at the test half (U2, U3, U4) are
still the chapter's, to four decimals. With lifex's forecasts two looks' paired differences move in
the fourth decimal (0.0161 recorded, 0.0159 with lifex; -0.0261 and -0.0263); with R's rerun three
looks' readings move (0.0161 and 0.0164; -0.0261 and -0.0258; and a share of first places from 85 %
to 84 %); with R's same chains two (0.0162; -0.0260). If MDMx's US book is ever rendered with
lifex, or with a second run of R, these recorded readings change in their last digit.

### 9.6 The verdict

**lifex passes the stop rule.** Its forecasts (section 6) and the evaluation's scores made from them
differ from R's by no more than R differs from itself:

* Run by run, on every job R reran, lifex's scores are as far from R's stored scores as R's reruns'
  are (a job's mean relative change: HMD 0.00169 over lifex's four runs against 0.00167 and 0.00190
  for R's two reruns; US 0.00207 against 0.00183; WPP 0.00028 against 0.00037), and R's reruns rank
  among lifex's runs as they would if lifex were R (permutation p = 0.47 and 0.81 on the HMD, 0.42
  on the US).
* Over every run lifex replaced, its changes are the size of R's same chains' and show no bias.
* In the three chapters no entry changes its place in any of the 94 overall comparisons, every
  headline stays, and every printed number that moves moves in its last digit.

Three findings go beyond a single R rerun. Each is matched by measurements of R's own runs:

1. On the HMD's eight jobs, lifex's first run moves more printed numbers (76) than R's first rerun
   (35). lifex's three other runs move 54 to 56, R's same chains 51 and R's second rerun 79.
2. On those jobs, lifex's male e0 MAE is above R's stored value in all four runs (by 0.003 to 0.005
   years). So is that of R's second rerun (+0.0029), and that of R's same chains (+0.0035), which
   differ from R's stored forecast only in the trajectories' random numbers. R's stored forecast of
   these jobs is a favourable draw for men; over all 48 runs lifex shows no bias.
3. One of lifex's 24 US runs moves a share of first places by up to 1.52 points. Its k block stuck
   in one chain, as in R's stored run of the same job, and the k block sticks as often in R's runs
   as in lifex's (section 9.4). R's own reruns of that job stick in three of five; the one stuck
   hardest moves its forecast nearly as far as lifex's run (a relative change of 0.0061 against
   0.0082), and all five interleave with lifex's runs.

Nothing is unexplained, so the stop rule does not stop. With that verdict, lifex is packaged for
other users and will take R's place in MDMx's future runs. Two things go with that, and neither is lifex's
own. MDMx's convergence rule leaves k and λ_k out, so a run whose k block has stuck passes with
either engine and moves the forecasts by a few hundredths of a year (whether to tighten the rule is
MDMx's question). And the US book's recorded look readings would change in their last digit if the
book were rendered with lifex (section 9.5), as they would with a second run of R.

## 10. Not yet shown

* **lifex's own runs of the other eight distinct WPP runs** (sections 6 and 9 have three): their
  data preparation and their forecasts from R's chains are exact (sections 3 and 5).
* **The other bayesLife runs of MDMx's books**: the WPP book's HIV batch (200 countries) and the US
  book's national runs (`run.e0.mcmc.extra` on 11 units) were not run end to end by lifex; the
  pieces they use are exact (`run.e0.mcmc.extra` within 5.0e-15, section 3).

## 11. How to reproduce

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
# chapter 12's scores (section 9), from each book's checkout with its Python, read only:
#   a reference run (R's forecasts), then one run per variant (--sub: the forecasts that replace R's)
(cd <book checkout> && MDMX_PROJECT=<companion|companion-wpp|companion-usa> MDMX_SCRATCH=<scores>/scratch/<name> \
    .venv/bin/python <lifex>/bench/ch12_scores.py --chapter <book>/analysis/12-evaluation.qmd \
    --out <scores>/<book>/reference --mode reference --verify-recompute)
(cd <book checkout> && MDMX_PROJECT=... MDMX_SCRATCH=<scores>/scratch/<name> .venv/bin/python \
    <lifex>/bench/ch12_scores.py --chapter ... --out <scores>/<book>/<name> --mode variant \
    --ref <scores>/<book>/reference --sub '<folder>/{run}/native/forecasts.csv' --runs all|auto|<run,...>)
<MDMx>/.venv/bin/python bench/ch12_compare.py --published <book>/results/numbers.json \
    --ref <scores>/<book>/reference --variant <name>=<scores>/<book>/<name> ... --out <scores>/<book>/compare
<MDMx>/.venv/bin/python bench/ch12_verdict.py --book <scores>/<book> --all lifex:rsame \
    --matched lifex8:rerun8:rsame8 --seeds lifex8,seed101,seed202,seed303 --runs <the rerun jobs>
```

The runs of section 9, with the scripts that hold their exact commands, are kept with the MDMx
project's working files outside this repository, because they read data that cannot be shared.
