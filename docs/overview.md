# lifex and lifexR on one page

**What they are.** lifex is a program, written in Rust, that reproduces three published R methods:
the annual model of female life expectancy at birth (e0) in bayesLife 5.3-1, bayesLife's joint
female-male gap model, which projects male e0 from female e0, and `mortcast()` in MortCast 2.8-0,
which turns projected e0 into age-specific mortality rates. It is one executable that needs no R, for
macOS (Apple silicon and Intel), Linux and Windows. lifexR is an R package for people who use
bayesLife. It keeps bayesLife's own R code for everything a user sees, from the arguments and the run
folder to the trace files, the `.rda` objects, the readers, the plots and the tables, and hands only
the three loops where the time goes to lifex: the MCMC sweep, the female e0 trajectories and the gap
model's male projection. Loaded after bayesLife (or in its place), `library(lifexR)` masks seven of
bayesLife's 76 exported functions with functions of the same names, arguments and defaults, so a
script written for bayesLife's annual model runs unchanged, and bayesLife itself can read, plot and
continue a lifexR run.

**Why I wrote it.** bayesLife is the main comparator in MDMx, my project on mortality modelling and
forecasting, and the evaluation there needed many runs of it on rolling forecast origins of the
Human Mortality Database, WPP and US state data: 48 runs on the HMD took about 42 hours of R, and
three WPP runs about 51; lifex does each of those sets in a little over an hour.

**How close it is to bayesLife** (`docs/parity-report.md` and `docs/fidelity.md` have the evidence):

* every deterministic step, from the data preparation to the gap model's estimates (R's `nlm` and
  hett's `tlm` are ported) and MortCast, gives R's numbers, bit for bit on Apple silicon;
* the sampler has bayesLife's transition kernel: with R's random numbers (`lifexR.options(rng = "R")`, the
  chains run one after another) a lifexR run is bayesLife's run for the same seed, compared file by
  file at bayesLife's default length on wpp2019 for seed 1: all 2,192 text files (955 MB of traces
  and summaries) byte for byte, and all 367 `.rda` objects identical as loaded, the folders' paths
  aside (`docs/performance.md`, section 2);
* with lifex's own random streams, the default, which let the countries of an iteration run on several
  threads, the forecasts differ from bayesLife's as one bayesLife seed differs from another: on
  wpp2019 at bayesLife's default length, with nine runs of each (six of bayesLife's made by lifexR
  with R's random numbers), a lifexR run differs from a bayesLife run by 1.01 times as much as two
  bayesLife runs differ, a permutation test cannot tell the two engines' runs apart, and no bias of
  practical size shows (`docs/performance.md`, section 3);
* where bayesLife stops a run or leaves a value missing where the model has an answer, and in a few
  choices the MDMx project needed made otherwise, lifex and lifexR do by default what bayesLife does,
  and the other behaviour is a named option, off unless asked for (`docs/fidelity.md`, section 3);
  `docs/upstream-issues.md` lists each case and the issues I have reported.

**How fast** (`docs/performance.md`; bayesLife's bundled wpp2019 data, annual model, 180 countries,
bayesLife's default 3 chains of 160,000 iterations, then 2,000 trajectories to 2100 for both sexes;
one Apple M4 Max): the whole run took 5.9 hours with bayesLife on one core and 2.3 hours on three;
lifexR took 15 minutes on one thread and 7.4 minutes on three (24 and 19 times faster than
bayesLife on as many cores), and the program 13.2 and 4.7 minutes. With R's random numbers, lifexR took 56 minutes, still more than six
times faster than bayesLife.

**What they are not.**

* Not bayesLife: neither is part of bayesLife or endorsed by its authors, and their mistakes are
  their own. Problems with lifex or lifexR should go to lifex, not to bayesLife's authors.
* Not the five-year model: lifexR's functions stop with a message on a five-year run, and
  `bayesLife::run.e0.mcmc()` runs it as before.
* Not for any bayesLife version: lifexR copies some of bayesLife 5.3-1's R code and calls several of its
  internal functions, so it checks the installed version and stops on another unless told to go
  ahead.
* Not a reproduction of bayesLife's parallel runs: with `parallel = TRUE` bayesLife's chains draw from
  snowFT's streams, which lifexR does not reproduce; `rng = "R"` is for runs whose chains go one after
  another.
* Not on CRAN, and not built for Linux: lifexR comes as binary packages for macOS on Apple silicon
  and for Windows (R 4.5 and R 4.6), and as a source package that builds with Rust installed. The
  program lifex runs on macOS, Linux and Windows. lifexR's same-seed reproduction of bayesLife is
  shown on Apple silicon only: R on Windows rounds slightly differently from the Apple-silicon
  arithmetic lifex reproduces (the gap model's estimates there agree with bayesLife's to about
  seven significant digits).
* Not a replacement for bayesLife: lifexR needs bayesLife installed and uses its plots, maps and
  tables as they are, while the program lifex has none of them and no WPP data packages (it reads e0
  from a file in bayesLife's `my.e0.file` layout or a long CSV, and writes CSV files).

**Licence and credit.** Both are GPL-3, because they port and copy GPL code. bayesLife's authors, Hana
Ševčíková, Adrian Raftery and Jennifer Chunn, are named as copyright holders of the code lifex ports
and lifexR copies (role `cph`), with the authors of bayesTFR, MortCast, hett, coda and R for theirs,
and each is marked as not involved in lifex. `NOTICE` and lifexR's `inst/COPYRIGHTS` list every source.

**Installing lifexR** (the release page has the files; on Windows, the `.zip` for your R):

```r
install.packages("bayesLife")                                                    # 5.3-1, from CRAN
install.packages("lifexR_0.1.2-R4.6-macos-arm64.tgz", repos = NULL, type = "binary")  # R 4.6
library(lifexR)   # then the bayesLife script as it was, with annual = TRUE
```
