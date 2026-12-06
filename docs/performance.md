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

Every run is bayesLife's annual model on `wpp2019` 1.1-1 (180 countries in the estimation), with
bayesLife's defaults for the MCMC, then the female and male projections:

```r
run.e0.mcmc(annual = TRUE, nr.chains = 3, iter = 160000, thin = 10, seed = s, ...)
e0.predict(m, burnin = 10000, nr.traj = 2000, end.year = 2100, predict.jmale = FALSE, seed = s)
e0.jmale.predict(pred, save.as.ascii = 0)   # the male projection, as e0.predict makes it
```

`nr.traj = 2000` is not bayesLife's default, which projects every stored draw after the burn-in
(45,000 here); the projections' times below are for 2,000 trajectories.

| Engine | How | Cores |
|---|---|---|
| bayesLife | bayesLife's own functions (`lifexR.options(engine = "bayesLife")`, which calls them unchanged), `parallel = FALSE`: the chains one after another | 1 |
| bayesLife | the same with `parallel = TRUE, nr.nodes = 3`: a snowFT cluster of three R processes, one chain each, each with its own snowFT random-number stream | 3 |
| lifexR, lifex's streams | lifexR's default. `parallel = FALSE`; or `parallel = TRUE, nr.nodes = 3`, which still runs the chains one after another but updates the countries of each iteration on three threads | 1 or 3 |
| lifexR, R's random numbers | `lifexR.options(rng = "R")`, the chains one after another | 1 |
| the lifex program | `lifex run` on the same data (`examples/wpp2019/`, wpp2019 through bayesLife's own interpolation) and settings, with `threads = 1` or `3` | 1 or 3 |

The machine was an Apple M4 Max (12 performance and 4 efficiency cores, 128 GB) with macOS
26.7.3, R 4.5.3, bayesTFR 7.4-5, lifexR 0.1.0 and the released lifex 0.1.0 program (version 0.1.1
computes the same). The jobs were started over ssh with `taskpolicy -a`, so that macOS ran them at
full speed. The four long runs (bayesLife on one core, bayesLife on three cores twice, and lifexR
with R's random numbers) started side by side; the lifexR runs and the program's then ran one after
another, beside bayesLife's one-core run. So the machine's load differed between runs: in
bayesLife's one-core run, seven or eight cores were busy in all for its first 2.3 hours, two to four
for the next hour and only its own for the last 2.7 hours; seven or eight throughout bayesLife's
three-core runs; and two to four during the lifexR runs and the program's. Times are wall-clock
times of each step, without R's start-up and the loading of the packages (the program's whole run
includes its start-up). The scripts are `bench/perf_report.sh` (with
`bench/perf_run.R` and `bench/perf_cli.sh`), `bench/perf_more_seeds.sh` and
`bench/perf_summarise.R`; their summaries are in `docs/performance/`.

## 2. Same seed, same results

lifexR with R's random numbers and seed 1 against bayesLife on one core with seed 1, every file of
the two run folders compared (`docs/performance/same-seed.txt`):

* all 2,192 text files are identical byte for byte (955 MB: every trace of the three chains of
  160,000 iterations, the summaries and the projections' files);
* all 367 `.rda` objects are identical as loaded in R, the folders' paths in them aside (the
  chains' meta, the prediction, a trajectory file for each country and sex);
* lifexR's run has two more files, its own records `lifexR.json` and `predictions/lifexR.json`.

So with `rng = "R"` a lifexR run is bayesLife's run, at bayesLife's default length, in about a
sixth of the time (section 4). This was compared file by file for one seed; section 3 adds that
six more such runs, with other seeds, differ from bayesLife's own runs as bayesLife's runs differ
from each other. It is shown on Apple Silicon, where lifex reproduces R's arithmetic; on other
systems R's own arithmetic may differ.

## 3. Different seeds

With its own random numbers (lifex's streams, lifexR's default) a lifexR run is not bayesLife's run
draw for draw, and the question is whether its forecasts differ from bayesLife's by more than one
bayesLife run differs from another with another seed. Each run below is forecast to 2100 for both
sexes; "years ahead" counts from 2020, bayesLife's present year for wpp2019.

* **bayesLife, nine runs:** the three of section 1 (seeds 1, 2 and 3: the first with R's
  generator on one core, the others with snowFT's streams on three) and six more (seeds 4 to 9)
  made by lifexR with R's random numbers, which section 2 shows is bayesLife's own run for seed 1.
  The six behave as bayesLife's own runs do: the mean absolute difference over every quantile,
  country and year below is 0.0629 years between the three runs bayesLife made itself, 0.0622
  between those and the six, and 0.0623 among the six (`docs/performance/engines.txt`).
* **lifexR, nine runs:** the four of section 1 (seeds 11 to 14) and five more (15 to 19), with
  lifex's streams.
* **The lifex program, five runs:** the two of section 1 (seeds 21 and 22) and three more (23 to
  25).

For each pair of runs, the difference is the mean absolute difference of a quantile of e0 over the
countries and the years of a horizon band; `docs/performance/spread.csv` gives, for each quantile,
band and kind of pair, the number of pairs and the smallest, mean and largest difference. For the
median, in years, the mean over the pairs and, in brackets, the smallest and largest pair:

| Sex | Years ahead | bayesLife vs bayesLife (36 pairs) | lifexR vs bayesLife (81) | lifexR vs lifexR (36) | program vs bayesLife (45) |
|---|---|---|---|---|---|
| female | 1-15 | 0.017 (0.015-0.020) | 0.017 (0.014-0.022) | 0.018 (0.015-0.023) | 0.017 (0.014-0.022) |
| female | 16-50 | 0.035 (0.031-0.041) | 0.035 (0.029-0.043) | 0.034 (0.028-0.043) | 0.034 (0.030-0.043) |
| female | 51-80 | 0.048 (0.042-0.055) | 0.048 (0.040-0.059) | 0.046 (0.040-0.056) | 0.048 (0.043-0.057) |
| male | 1-15 | 0.020 (0.017-0.024) | 0.020 (0.016-0.025) | 0.021 (0.018-0.026) | 0.020 (0.017-0.025) |
| male | 16-50 | 0.042 (0.036-0.049) | 0.043 (0.037-0.053) | 0.043 (0.037-0.054) | 0.042 (0.037-0.053) |
| male | 51-80 | 0.057 (0.046-0.066) | 0.057 (0.049-0.068) | 0.056 (0.049-0.065) | 0.057 (0.049-0.067) |

The pairs are not independent (36 pairs come from nine runs), so the smallest and largest pairs
widen with the number of pairs and cannot be compared across columns, and the 30 cells of the full
table (two sexes, the quantiles 2.5, 10, 50, 90 and 97.5 %, three bands) are correlated, not 30
separate checks. Over those cells, the mean difference between a lifexR run and a bayesLife run is
0.99 to 1.03 times the mean difference between two bayesLife runs (1.01 on average), and between
two lifexR runs 0.96 to 1.05 times (1.02); the program's are 0.99 to 1.03 (1.01) against bayesLife
and 0.97 to 1.09 (1.02) between its own runs.

**A test of the engines' labels** (`docs/performance/engines.txt`). If lifexR's runs came from a
different distribution than bayesLife's, runs of different engines would differ more than runs of
the same engine. Over every kept quantile, country and year, the mean difference between a lifexR
run and a bayesLife run is 1.0006 times the mean difference between two runs of the same engine;
with the 18 runs' labels permuted at random (2,000 times, the group sizes kept), 39 % of the
permutations give a ratio as large. For the program and bayesLife the ratio is 1.005, and 21 % of
the permutations give one as large. Neither engine's runs can be told apart from bayesLife's.

**Bias** (`docs/performance/bias.csv`). For each run, the mean of the median e0 over the countries
and years of a band; then the difference between the engine's runs and bayesLife's, with a standard
error from the runs (nine and nine; five and nine for the program). lifexR's differences are within
0.0002 years of zero at 1-15 years ahead and lower than bayesLife's further ahead, growing to -0.004
years for women and -0.006 for men at 51-80 years (1.4 and 2.2 standard errors, the standard errors
0.001 to 0.003 years). The program, with the same computing core, differs by -0.0002 to +0.0014
years, of either sign (the largest against its standard error, +0.0012 at 1-15 years, 1.8
standard errors). Six correlated
comparisons per engine, one at about two standard errors and the program's going the other way,
read as chance rather than a bias; more runs would settle it. Either way it is small: a tenth of
the difference between two bayesLife runs at those horizons (0.057 years), and far inside the
forecasts' own uncertainty.

With four runs of lifexR and three of bayesLife, as section 1 first made them, the differences
between two lifexR runs looked 5 % larger on average than between two bayesLife runs; with nine of
each that became 2 %, and the labels test above finds nothing. Earlier comparisons at other lengths
went either way (smaller on lifexR's side at 20,000 iterations, `docs/phase-3.md`; larger at 1,500
iterations in an independent check). Few runs give noisy differences because the world parameters k
and lambda_k move slowly in the annual model (bayesLife issue #8), so a run's forecasts shift with
where those parameters happened to stand.

## 4. Times

Minutes of wall-clock time for each step; in brackets, how many times faster than bayesLife on as
many cores (for the projections, which run on one thread in every engine, than the bayesLife run in
the same table). The machine's load moved the times by up to about 10 % (bayesLife's female
projection took 677 seconds in its one-core run and 751 in each three-core run), so the ratios are
good to about that and are given to two figures.

| Step | bayesLife, 1 core | lifexR, 1 thread | lifexR, `rng = "R"` | lifex program, 1 thread |
|---|---|---|---|---|
| MCMC (3 x 160,000 iterations) | 343.4 | 14.1 (24x) | 54.9 (6.3x) | 13.0 (26x) |
| `e0.predict`, female (2,000 trajectories to 2100) | 11.3 | 0.72 (16x) | 0.88 (13x) | 0.18 (both sexes; 76x) |
| `e0.jmale.predict`, male | 2.1 | 0.24 (8.7x) | 0.25 (8.3x) | |
| Whole run | 356.8 (5.9 hours) | 15.0 (24x) | 56.0 (6.4x) | 13.2 (27x) |

| Step | bayesLife, 3 cores (2 runs) | lifexR, 3 threads (3 runs) | lifex program, 3 threads |
|---|---|---|---|
| MCMC | 123.4 | 6.5 (19x) | 4.5 (27x) |
| `e0.predict` and the male projection | 14.8 | 0.96 (15x) | 0.18 (84x) |
| Whole run | 138.2 (2.3 hours) | 7.4 (19x) | 4.7 (29x) |

Against bayesLife on one core, lifexR on three threads is 48 times faster for the whole run and
the program on three threads 76 times. The program's whole run also includes its diagnosis
(`e0.diagnose`'s Raftery-Lewis check, 3 seconds), which the R runs did not make. The three lifexR
runs on three threads took 7.43 to 7.44 minutes, and the two bayesLife runs on three cores 138.1
and 138.3 minutes.

**Where lifexR's time goes.** lifexR keeps bayesLife's R code for everything but the loops, so R
still stores every draw (bayesLife's `store.e0.mcmc`), reads the traces, computes the quantiles and
writes the files. lifexR's record of each chain (`lifexR.json` in each run folder) splits the
MCMC's time: on one thread, lifex took 778 of the 844 seconds and R's storage about 65 (8 %); on
three threads, lifex took 322 of 388 seconds, and the same 65 seconds of storage are 17 % of it,
which is why lifexR gains less from three threads than the program does. In the projections,
lifexR's 43 seconds for the female projection are bayesLife's own preparation, quantiles and files
around lifex's trajectories; the program does both sexes in 11 seconds. With `rng = "R"` lifexR uses
the exact kernel (bayesLife's C code operation by operation) and R's generator in bayesLife's order
on one thread, which is why it is slower than lifexR's default mode, and still more than six times
faster than bayesLife.

The male projection is timed as `e0.predict` makes it, without bayesLife's ASCII trajectory files
(`save.as.ascii = 0`). `e0.jmale.predict` called on its own writes 1,000 ASCII trajectories per
country by default, and bayesTFR's `store.traj.ascii`, which grows its table row by row, then
takes most of the step's time in both engines (lifex's `docs/phase-3.md`, "Speed").

## 5. How to rerun

On a Mac with bayesLife 5.3-1 and lifexR installed in a library that `R_LIBS` names, and the lifex
program unpacked from its release archive (`perf_report.sh` keeps eight cores busy, then up to four;
`perf_more_seeds.sh` nine):

```sh
R_LIBS=<library> bash bench/perf_report.sh <outdir> <path to lifex> 160000      # about 6 hours here
R_LIBS=<library> bash bench/perf_more_seeds.sh <outdir> <path to lifex> 160000  # about 1 hour
```

Started over ssh on macOS, prefix each with `taskpolicy -a`, or macOS runs them at reduced speed.
The last argument is the number of iterations; a short run (for example 400) checks the scripts in a
few minutes. Each script ends with `bench/perf_summarise.R`, which writes `timing.csv`,
`same-seed.txt`, `spread.csv`, `bias.csv` and `engines.txt` in `<outdir>` and prints them.
