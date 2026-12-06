# bayesLife, lifexR and lifex on wpp2019: the performance report

This report compares bayesLife 5.3-1 with lifexR, the R package that runs bayesLife's scripts with
lifex doing the computing, and with the lifex program, on public data that anyone can use to rerun
it: bayesLife's bundled `wpp2019` data, annual model, at bayesLife's default length. It answers
three questions: does lifexR give bayesLife's results when it is given bayesLife's random numbers;
with its own random numbers, do its forecasts differ from bayesLife's by more than bayesLife's
forecasts differ between seeds; and how long does each take. The evidence on the MDMx project's
own data (the Human Mortality Database, WPP 2024 and US state life tables) is in
`docs/parity-report.md`.

## 1. What was run

Every run is bayesLife's annual model on `wpp2019` (180 countries in the estimation) with
bayesLife's defaults for the MCMC, then the female and male projections:

```r
run.e0.mcmc(annual = TRUE, nr.chains = 3, iter = 160000, thin = 10, seed = s, ...)
e0.predict(m, burnin = 10000, nr.traj = 2000, end.year = 2100, predict.jmale = FALSE, seed = s)
e0.jmale.predict(pred, save.as.ascii = 0)   # the male projection, as e0.predict makes it
```

| Engine | How | Cores |
|---|---|---|
| bayesLife | bayesLife's own functions (`lifexR.options(engine = "bayesLife")`, which calls them unchanged); `parallel = FALSE` | 1 |
| bayesLife | the same with `parallel = TRUE, nr.nodes = 3` (a snowFT cluster of three R processes) | 3 |
| lifexR, lifex's streams | lifexR's default; `parallel = FALSE`, or `parallel = TRUE, nr.nodes = 3`, which runs three threads in the R process | 1 or 3 |
| lifexR, R's random numbers | `lifexR.options(rng = "R")`, chains one after another | 1 |
| the lifex program | `lifex run` on the same data (`examples/wpp2019/`, wpp2019 through bayesLife's own interpolation) and the same settings, with `threads = 1` or `3` | 1 or 3 |

The machine was an Apple M4 Max (12 performance and 4 efficiency cores, 128 GB) with macOS
26.7.3, R 4.5.3, bayesTFR 7.4-5, lifexR 0.1.0 and the released lifex 0.1.0 program (version 0.1.1
computes the same). The four long runs (bayesLife on one core, bayesLife on three cores twice, and
lifexR with R's random numbers) ran side by side, eight cores in all; when the shorter three had
finished, the lifexR runs and the program's ran one after another, beside bayesLife's one-core run.
Times are wall-clock times. The scripts are `bench/perf_report.sh` (with `bench/perf_run.R` and
`bench/perf_cli.sh`), `bench/perf_more_seeds.sh` and `bench/perf_summarise.R`; their summaries are
in `docs/performance/`.

## 2. Same seed, same results

lifexR with R's random numbers and seed 1 against bayesLife on one core with seed 1, every file of
the two run folders compared (`docs/performance/same-seed.txt`):

* all 2,192 text files are identical byte for byte (955 MB: every trace of the three chains of
  160,000 iterations, the summaries and the projections' files);
* all 367 `.rda` objects are identical, the folders' paths in them aside (the chains' meta, the
  prediction, a trajectory file for each country and sex);
* lifexR's run has two more files, its own records `lifexR.json` and `predictions/lifexR.json`.

So with `rng = "R"` a lifexR run is bayesLife's run, at bayesLife's default length, in about a
sixth of the time (section 4). This is shown on Apple Silicon, where lifex reproduces R's
arithmetic; on other systems R's own arithmetic may differ.

## 3. Different seeds

With its own random numbers (lifex's streams, lifexR's default) a lifexR run is not bayesLife's run
draw for draw, and the question is whether its forecasts differ from bayesLife's by more than one
bayesLife run differs from another with another seed. Nine runs of each engine answer it, each
forecast to 2100 for both sexes:

* **bayesLife:** the three runs of section 1 (seeds 1, 2 and 3; the first on one core, the others on
  three) and six more (seeds 4 to 9) made by lifexR with R's random numbers, which section 2 shows
  is bayesLife's own run for the same seed, file for file;
* **lifexR:** the four runs of section 1 (seeds 11 to 14) and five more (seeds 15 to 19), with
  lifex's streams;
* **the lifex program:** the two runs of section 1 (seeds 21 and 22) and three more (23 to 25).

For each pair of runs, the difference is the mean absolute difference of a quantile of e0 over the
countries and the years of a horizon band (`bench/perf_summarise.R`; every quantile, band and pair
in `docs/performance/spread.csv`). The median, in years: the mean over the pairs and, in brackets,
the smallest and largest pair.

| Sex | Years ahead | bayesLife vs bayesLife (36 pairs) | lifexR vs bayesLife (81) | lifexR vs lifexR (36) | program vs bayesLife (45) |
|---|---|---|---|---|---|
| female | 1-15 | 0.017 (0.015-0.020) | 0.017 (0.014-0.022) | 0.018 (0.015-0.023) | 0.017 (0.014-0.021) |
| female | 16-50 | 0.035 (0.031-0.041) | 0.035 (0.029-0.043) | 0.035 (0.028-0.043) | 0.035 (0.030-0.043) |
| female | 51-80 | 0.048 (0.042-0.055) | 0.048 (0.040-0.059) | 0.046 (0.040-0.056) | 0.048 (0.043-0.057) |
| male | 1-15 | 0.020 (0.017-0.024) | 0.020 (0.016-0.025) | 0.021 (0.018-0.026) | 0.020 (0.017-0.025) |
| male | 16-50 | 0.042 (0.036-0.049) | 0.043 (0.037-0.053) | 0.043 (0.037-0.054) | 0.042 (0.037-0.053) |
| male | 51-80 | 0.057 (0.046-0.066) | 0.057 (0.049-0.068) | 0.056 (0.049-0.065) | 0.057 (0.049-0.067) |

Over all 30 cells of the full table (two sexes, the quantiles 2.5, 10, 50, 90 and 97.5 %, three
bands), the mean difference between a lifexR run and a bayesLife run is 0.99 to 1.03 times the mean
difference between two bayesLife runs (1.01 on average), and between two lifexR runs 0.96 to 1.05
times (1.02); the program's are 0.99 to 1.03 (1.01) against bayesLife and 0.97 to 1.09 (1.02)
between its own runs. In no cell is any of these means larger than the largest difference between
two bayesLife runs. The median's signed difference, lifexR minus bayesLife, averages between
-0.006 and +0.0002 years in each sex and band (the program's between -0.0002 and +0.0014), against
standard deviations of 0.04 to 0.09 years over countries, years and pairs
(`docs/performance/bias.csv`): no bias. So lifexR's and the program's forecasts differ from bayesLife's as bayesLife's forecasts
differ from each other.

With four runs of lifexR and three of bayesLife, as section 1 first made them, the differences
between two lifexR runs were 5 % larger on average than between two bayesLife runs; with nine of
each that became 2 %, with no cell outside bayesLife's own range. Earlier comparisons at other
lengths went either way (shorter on lifexR's side at 20,000 iterations, `docs/phase-3.md`; larger
at 1,500 iterations in an independent check). Few runs give noisy pair differences, because the
world parameters k and lambda_k move slowly in the annual model (bayesLife issue #8), so a run's
forecasts shift with where they happened to stand.

## 4. Times

Minutes of wall-clock time for each step; in brackets, how many times faster than bayesLife on as
many cores (for the projections, which run on one thread in every engine, than the bayesLife run
in the same column group).

| Step | bayesLife, 1 core | lifexR, 1 thread | lifexR, `rng = "R"` | lifex program, 1 thread |
|---|---|---|---|---|
| MCMC (3 x 160,000 iterations) | 343.4 | 14.1 (24.4x) | 54.9 (6.3x) | 13.0 (26.5x) |
| `e0.predict`, female (2,000 trajectories to 2100) | 11.3 | 0.72 (15.6x) | 0.88 (12.8x) | 0.18 (both sexes; 75.9x) |
| `e0.jmale.predict`, male | 2.1 | 0.24 (8.7x) | 0.25 (8.4x) | |
| Whole run | 356.8 (5.9 hours) | 15.0 (23.7x) | 56.0 (6.4x) | 13.2 (27.0x) |

| Step | bayesLife, 3 cores (2 runs) | lifexR, 3 threads (3 runs) | lifex program, 3 threads |
|---|---|---|---|
| MCMC | 123.4 | 6.5 (19.1x) | 4.5 (27.5x) |
| `e0.predict` and the male projection | 14.8 | 0.96 (15.4x) | 0.18 (84x) |
| Whole run | 138.2 (2.3 hours) | 7.4 (18.6x) | 4.7 (29.3x) |

Against bayesLife on one core, lifexR on three threads is 48 times faster for the whole run and
the program on three threads 76 times. The program's whole run also includes its diagnosis
(`e0.diagnose`'s Raftery-Lewis check, 3 seconds), which the R runs did not make. Repeated runs of
the same engine took the same time to within a second or two (the three lifexR runs on three
threads: 7.43 to 7.44 minutes).

**Where lifexR's time goes.** lifexR keeps bayesLife's R code for everything but the loops, so R
still stores every draw (bayesLife's `store.e0.mcmc`), reads the traces, computes the quantiles and
writes the files. lifexR's record of each chain (`lifexR.json`) splits the MCMC's time: on one
thread, lifex took 778 of the 844 seconds and R's storage the other 66 (8 %); on three threads,
lifex took 322 of 388 seconds, and the same 66 seconds of storage are 17 % of it, which is why
lifexR gains less from three threads than the program does. In the projections, lifexR's 43
seconds for the female projection are bayesLife's own preparation, quantiles and files around
lifex's trajectories; the program does both sexes in 11 seconds. With `rng = "R"` lifexR uses the
exact kernel (bayesLife's C code operation by operation) and R's generator in bayesLife's order on
one thread, which is why it is slower than lifexR's default mode, and still more than six times
faster than bayesLife.

The male projection is timed as `e0.predict` makes it, without bayesLife's ASCII trajectory files
(`save.as.ascii = 0`). `e0.jmale.predict` called on its own writes 1,000 ASCII trajectories per
country by default, and bayesTFR's `store.traj.ascii`, which grows its table row by row, then
takes most of the step's time in both engines (lifex's `docs/phase-3.md`, "Speed").

## 5. How to rerun

On a Mac with at least eight free cores, with bayesLife 5.3-1 and lifexR installed in a library
that `R_LIBS` names and the lifex program unpacked from its release archive:

```sh
R_LIBS=<library> bash bench/perf_report.sh <outdir> <path to lifex> 160000      # about 6 hours here
R_LIBS=<library> bash bench/perf_more_seeds.sh <outdir> <path to lifex> 160000  # about 1 hour
```

The last argument is the number of iterations; a short run (for example 400) checks the scripts in
a few minutes. Each script ends with `bench/perf_summarise.R`, which writes `timing.csv`,
`same-seed.txt`, `spread.csv` and `bias.csv` in `<outdir>` and prints them.
