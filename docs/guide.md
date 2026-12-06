# The lifex guide

lifex runs the annual model of female life expectancy at birth (e0) of the R package bayesLife
5.3-1, its joint female-male gap model, and MortCast 2.8-0's `mortcast()`, as one program written
in Rust. It needs no R. This guide takes you from installing it to a complete run on your own
data. It assumes you know what bayesLife does (Raftery et al. 2013; Raftery, Lalic and Gerland
2014), not that you have seen lifex before.

lifex is not bayesLife. It is not part of bayesLife or MortCast and is not endorsed by their
authors. Please report problems with lifex to lifex, not to them.

Contents: 1 What lifex does and does not do. 2 Installing. 3 A first run. 4 Your data. 5 The
settings file. 6 The commands, step by step. 7 Convergence. 8 Random numbers and
reproducibility. 9 Fixes and profiles. 10 Comparing with R bayesLife. 11 MortCast. 12 MDMx and
development commands. 13 When something goes wrong.

The files lifex reads and writes are described column by column in `docs/formats.md`; what lifex
reproduces exactly, and how that is checked, in `docs/fidelity.md`.

## 1. What lifex does and does not do

| bayesLife (R) | lifex |
|---|---|
| `run.e0.mcmc(annual = TRUE, my.e0.file = ..., use.wpp.data = FALSE)` | `lifex fit` |
| `continue.e0.mcmc` | `lifex continue` |
| `run.e0.mcmc.extra` | `lifex extra` |
| `e0.diagnose` | `lifex diagnose` |
| `e0.predict` (with `predict.jmale = TRUE`) | `lifex predict` |
| `e0.jmale.estimate`, `e0.jmale.predict` | `lifex gap estimate`, `lifex gap predict` |
| all of the above in one script | `lifex run` |
| MortCast's `lileecarter.estimate` and `mortcast` | `lifex mortcast` |

lifex reproduces bayesLife's model, samplers, data preparation, projections and gap model as
published, including bayesLife's known problems, unless you ask for a fix (section 9). Its
chains are not R's chains draw for draw, because it draws its random numbers from its own
generators; they have the same distribution, and its forecasts differ from R's no more than one R
run differs from another with another seed (`docs/parity-report.md`).

lifex does **not**:

* run bayesLife's five-year model: the annual model only;
* read the WPP data packages (`wpp2019`, `wpp2024`, ...) or WPP's include tables: you give it a
  file, with an include code for every country (section 4);
* write bayesLife's `.rda` files, so bayesLife's plotting functions cannot read a lifex run; lifex
  writes CSV files instead (`docs/formats.md`). For bayesLife's files, plots and tables, R users
  have the R package lifexR (`r/lifexR/`; its packages are on the releases page), which runs
  bayesLife's own R code around lifex;
* port a few of bayesLife's rarer options (listed in `docs/fidelity.md`, section 4).

## 2. Installing

### The ready-made program

Each release has an archive per system on the repository's releases page:
`lifex-<version>-<target>.tar.gz` (`.zip` for Windows), with a `SHA256SUMS` file:

| System | Target |
|---|---|
| macOS 11 or later, Apple Silicon (M1 and later) | `aarch64-apple-darwin` |
| macOS 10.12 or later, Intel | `x86_64-apple-darwin` |
| Linux, x86_64, glibc 2.35 or later (Ubuntu 22.04 and later, for example) | `x86_64-unknown-linux-gnu` |
| Windows 10 or later, x86_64 | `x86_64-pc-windows-msvc` |

Each archive holds the program (`lifex`, or `lifex.exe`), this guide and the other documents, the
licence and copyright notice (`LICENSE`, `NOTICE`), how to cite lifex (`CITATION.cff`), the
changelog and the `examples/` folder. Unpack it and run the program from a terminal:

```sh
tar -xzf lifex-0.1.1-aarch64-apple-darwin.tar.gz
cd lifex-0.1.1-aarch64-apple-darwin
./lifex --version
```

Check the download first if you like: `shasum -a 256 -c SHA256SUMS --ignore-missing` (macOS),
`sha256sum -c SHA256SUMS --ignore-missing` (Linux).

**macOS.** The program is not signed with an Apple Developer ID, so macOS quarantines a copy
downloaded with a web browser and refuses to open it ("cannot be opened because the developer
cannot be verified"). Remove the quarantine once:

```sh
xattr -d com.apple.quarantine lifex
```

or download with `curl -LO <the archive's address>`, which sets no quarantine.

Put the program on your `PATH` (for example `cp lifex /usr/local/bin/`) or call it by its path.

### With Rust

With Rust installed (<https://rustup.rs>) and access to the repository:

```sh
cargo install --git https://github.com/sinafala/lifex --tag v0.1.1 lifex-cli
```

or, in a clone of the repository, `cargo build --release` (the program is then
`target/release/lifex`). The repository pins the Rust version it is built and tested with in
`rust-toolchain.toml`; rustup installs it when needed.

## 3. A first run

The folder `examples/wpp2019/` holds female and male e0 of 180 countries, 1950-2020, from the R
data package wpp2019 (United Nations, World Population Prospects 2019; CC BY 3.0 IGO), interpolated
to single years as bayesLife does for its annual model, and a settings file, `run.toml`, for a
short run. From the folder that holds `examples/`:

```sh
lifex check --config examples/wpp2019/run.toml
lifex run --config examples/wpp2019/run.toml
```

`lifex check` reads the data as bayesLife's preparation would and says what it finds (section
4.5). `lifex run` then fits the model (3 chains of 4,000 iterations), diagnoses the chains,
projects female e0 to 2100 and male e0 through the gap model. It takes about half a minute on a
recent laptop and writes the run folder `examples/wpp2019/wpp2019.output/` (the `[output] dir` of
`run.toml`; give `--out DIR` to put it elsewhere, and `--replace` to run again into the same
folder). The chains of this example are far too short for research: bayesLife's defaults are 3
chains of 160,000 iterations (section 7).

The run folder:

```text
wpp2019.output/
  manifest.json        what was run: lifex's version, every setting, the seeds, the inputs'
                       SHA-256, each step and its time
  run.toml             the settings file as given
  inputs/              copies of the input files (later commands read these)
  populations.csv      the countries in the model's order, with their role
  prepared.csv         the data as bayesLife's preparation leaves them (gains, levels, spread)
  chains/1/ 2/ 3/      each chain's stored draws (world.csv, countries.csv) and state
  diagnostics.csv      R-hat, effective sizes and Raftery-Lewis, by parameter
  convergence.json     e0.diagnose's verdict
  gap.csv              the gap model's estimates
  predictions/female/  quantiles.csv, mean_sd.csv, reconstructed.csv
  predictions/male/    quantiles.csv, mean_sd.csv
```

The projections are in `predictions/<sex>/quantiles.csv`: one row per country, year and quantile
(bayesLife's 17 quantiles, from 0 to 1), the first year being the present year. Every trajectory
starts from the present year's e0, so its 17 quantiles are equal; in this example the data end in
2018, so 2019 and 2020 are filled with the projection's medians, as bayesLife fills them
(`reconstructed.csv`), and the 2020 quantiles are all that median. In R:

```r
q <- read.csv("examples/wpp2019/wpp2019.output/predictions/female/quantiles.csv")
subset(q, country_code == 392 & year %in% c(2050, 2100) & quantile %in% c(0.025, 0.5, 0.975))
```

In Python:

```python
import pandas as pd
q = pd.read_csv("examples/wpp2019/wpp2019.output/predictions/female/quantiles.csv")
q.query("country_code == 392 and year in (2050, 2100)").pivot(
    index="year", columns="quantile", values="e0")[[0.025, 0.5, 0.975]]
```

Country 392 is Japan; `populations.csv` lists every code with its name.

## 4. Your data

### 4.1 Female e0: bayesLife's layout

lifex reads the file layout of bayesLife's `my.e0.file`, so that the same file runs in R bayesLife
(section 10). One row per country:

| Column | Content |
|---|---|
| `country_code` | a whole number identifying the country |
| `name` (or `country`) | its name |
| `include_code` | 2: in the estimation of the world model; 1: projected, not in the estimation; 0: left out of the fit (it can be added afterwards with `lifex extra`); 3: WPP's code for countries with a generalised HIV/AIDS epidemic, left out unless `include_hiv_countries = true` (section 4.4) |
| `last.observed` | optional: the last year whose value is used; later values are treated as missing |
| `1950`, `1951`, ... | e0 in each year, one column per year, consecutive; `NA` or empty where missing |

Other columns are ignored. The file is tab-separated, or comma-separated if its name ends in
`.csv`. Names may be quoted. Every country needs at least two observed years in the run's window.
Write numbers with up to 15 significant digits, as R's `write.table` does: with more, R and lifex
can read a number into doubles one unit apart in the last place (R's parser accumulates the digits
in a `long double`, which on Apple Silicon is a `double`), and then their prepared data differ in
the last bit.

The countries of the estimation are taken in file order, then the prediction-only countries in
file order, as bayesLife takes them; the order affects nothing but the order of the output.

Unlike bayesLife, lifex does not look the codes up in WPP's location table: any whole numbers
will do. To run the same file in R, use WPP's location codes or give bayesLife a
`my.locations.file` (section 10).

### 4.2 Female e0: a long CSV

If your data are in a database or a data frame, a long CSV may be easier: comma-separated, one row
per country and year, with the columns `country_code`, `name`, `include_code`, `year`, `e0`, and
optionally `last.observed`. lifex turns it into the layout above: the years run from the earliest
to the latest in the file, a country's missing years are missing, and the countries keep the order
of their first rows. A country's name and include code must be the same on all its rows. lifex
recognises the layout from the header (`year` and `e0` columns and no year columns); give
`format = "long"` (or `--format long`) to say so.

A WPP download can be written in this layout. With WPP 2024's demographic indicators
(`WPP2024_Demographic_Indicators_Medium.csv.gz`; WPP's column names change between revisions, so
check yours), in R:

```r
w <- read.csv("WPP2024_Demographic_Indicators_Medium.csv.gz")
w <- subset(w, LocTypeID == 4 & Time <= 2023)          # countries; the estimates
for (sex in c("Female", "Male"))
  write.csv(data.frame(country_code = w$LocID, name = w$Location, include_code = 2,
                       year = w$Time, e0 = w[[paste0("LEx", sex)]]),
            paste0("e0", substr(sex, 1, 1), ".csv"), row.names = FALSE)
```

and in Python:

```python
import pandas as pd
w = pd.read_csv("WPP2024_Demographic_Indicators_Medium.csv.gz", low_memory=False)
w = w[(w.LocTypeID == 4) & (w.Time <= 2023)]
for sex in ["Female", "Male"]:
    pd.DataFrame({"country_code": w.LocID, "name": w.Location, "include_code": 2,
                  "year": w.Time, "e0": w["LEx" + sex]}).to_csv(f"e0{sex[0]}.csv", index=False)
```

Set the include codes to what your study needs (bayesLife's own WPP runs leave out small
countries and, by default, the countries with a generalised HIV/AIDS epidemic).

### 4.3 Male e0

The gap model and the male projection need male e0 in the same layout (wide or long), with a row
for every country of the run; its include codes are not read. Without a male file, lifex projects
female e0 only.

### 4.4 Include code 3

WPP's include tables give code 3 to the countries with a generalised HIV/AIDS epidemic, and
bayesLife leaves them out of its fit unless `mcmc.options$include.hiv.countries` is `TRUE`; then
they join the estimation in their place in the file. lifex does the same with
`include_hiv_countries` (default `false`). A country with code 3 that is left out of the fit can
be added after it with `lifex extra`, as bayesLife's `run.e0.mcmc.extra` adds it. `lifex check`
lists the countries with code 3.

### 4.5 Checking a file: `lifex check`

```sh
lifex check --e0 e0F.txt --start 1950 --present 2020 --male e0M.txt
lifex check --config run.toml
```

reports the file's layout and years; how many countries have each include code; the window of
years used; the gains outside bayesLife's outlier bounds (-5 and 5 years, which bayesLife treats
as missing); how many countries enter the estimation and how many are projected only; the
countries left out of the fit; those whose data end before the present year; whether the male
file covers every country; and anything that would stop bayesLife (too few observations, a level
outside bayesLife's spread table, years that are not consecutive, an include code lifex does not
read). It ends with `OK` (exit status 0) or the problems (exit status 1). `--start` and
`--present` default to bayesLife's 1873 and 2020; data before the start year are not used, and
bayesLife drops them without a message (bayesLife issue #15).

### 4.6 Per-country bounds and supplemental data

* **Per-country bounds** (bayesLife's `country.overwrites`): a file with a `country_code` column
  and columns named as bayesLife names the bounds (`Triangle_1.c.prior.low` to
  `Triangle_4.c.prior.up`, `k.c.prior.low`, `k.c.prior.up`, `z.c.prior.low`, `z.c.prior.up`), one
  row per country, `NA` (or empty) leaving a bound as it is. Give it as `[data]
  country_overwrites`. Rows of countries not in the run are ignored, as in bayesLife; a column
  lifex does not know is an error (bayesLife ignores it without a message: `docs/fidelity.md`).
* **Supplemental data** (what bayesLife reads from WPP 2022 and later for the years before 1950):
  a file in the e0 file's layout whose years come before the main file's; give it as `[data]
  supplemental`. It enters the estimation only. lifex refuses supplemental data together with
  `lifex extra`.

## 5. The settings file

A run's settings are a TOML file. Every key has bayesLife's default, so a file can be as short as

```toml
[data]
female = "e0F.txt"
```

Paths are relative to the settings file's folder. On Windows, write a path with forward slashes
(`"C:/data/e0F.txt"`) or in single quotes (`'C:\data\e0F.txt'`): inside double quotes TOML reads
a backslash as the start of an escape. A misspelt key is an error, not ignored. The
tables and their keys, each with its default and bayesLife's argument; a line commented out (`#`)
is a setting with no default, absent unless you give it:

```toml
[data]                        # run.e0.mcmc's data arguments
female = "e0F.txt"            # my.e0.file (required)
# male = "e0M.txt"            # the male file of e0.predict / e0.jmale.predict
# format = "wide"             # "wide" or "long" (default: detected from the header)
start_year = 1873             # start.year
present_year = 2020           # present.year
constant_variance = false     # constant.variance
include_hiv_countries = false # mcmc.options$include.hiv.countries
# country_overwrites = "bounds.csv"   # mcmc.options$country.overwrites
# supplemental = "suppl.txt"  # supplemental data

[mcmc]                        # run.e0.mcmc's sampler arguments
nr_chains = 3                 # nr.chains
iter = 160000                 # iter (or "auto", bayesLife's automatic run)
thin = 10                     # thin
# seed = 1                    # seed (default: lifex picks one and records it)
# threads = 3                 # lifex: threads (default: one per chain, at most the cores);
                              # the results do not depend on them
kernel = "fast"               # lifex: "fast" or "exact" (bayesLife's C code, step by step)
convergence = "none"          # lifex: "none", "bayeslife-auto" or "mdmx" (section 7)

[mcmc.auto]                   # e0mcmc.options()$auto.conf, for iter = "auto"
max_loops = 5
iter = 160000
iter_incr = 20000
nr_chains = 3
thin = 225                    # e0.diagnose's thin
burnin = 10000                # e0.diagnose's burnin

[mcmc.mdmx]                   # MDMx's loop, for convergence = "mdmx" (section 7)
iter_incr = 160000
max_loops = 5
rhat_max = 1.05
tol_median = 0.10
tol_bounds = 0.20
diag_thin = 100
# check_year = 2100           # default: [predict] end_year
# burnin = 10000              # default: [predict] burnin

[mcmc_options]                # mcmc.options, by e0mcmc.options()'s names; empty: bayesLife's
                              # defaults, e0mcmc.options(annual = TRUE)

# [extra]                     # run.e0.mcmc.extra: `lifex run` runs it when this table is present
# e0 = "e0F.txt"              # my.e0.file (default: [data] female)
# countries = [840]           # countries (default: none listed)
# burnin = 0                  # burnin (default 0)
# thin = 1                    # thin (default 1)
# country_overwrites = "extra-bounds.csv"   # country.overwrites
# seed = 1                    # default: [mcmc] seed, plus the number of earlier extra steps

[predict]                     # e0.predict's arguments
end_year = 2100               # end.year
burnin = 10000                # burnin
# nr_traj = 2000              # nr.traj (default: the smaller of the stored draws after
                              # burn-in and 2000)
# seed = 1                    # seed (default: [mcmc] seed)
jmale = true                  # predict.jmale (needs [data] male)
trajectories = false          # lifex: also write every trajectory (trajectories.csv.gz)
run = true                    # lifex: whether `lifex run` predicts

[gap]                         # e0.jmale.estimate / e0.jmale.predict
max_e0_eq1 = 83               # max.e0.eq1
max_e0_eq1_pred = 86          # max.e0.eq1.pred
gap_lim = [0, 18]             # gap.lim

[diagnose]                    # e0.diagnose's arguments
thin = 225
burnin = 10000
run = true                    # lifex: whether `lifex run` diagnoses

[fixes]                       # section 9; every fix is off by default
# lower_bound = { value = 0, max_tries = 50 }

# profile = "mdmx"            # (at the top of the file) a set of fixes, section 9

[output]
# dir = "lifex.output"        # the run folder (default: lifex.output beside this file)
replace = false               # replace.output
```

An example that changes a few of them: male data, per-country bounds, a narrower prior for the
countries' D's, and the extra step for one country:

```toml
[data]
female = "e0F.txt"
male = "e0M.txt"
start_year = 1950
country_overwrites = "bounds.csv"

[mcmc]
seed = 1

[mcmc_options]
"Triangle.c.prior.up" = [90, 95, 45, 95]   # bayesLife's default is [100, 100, 50, 100]
# the same name may be written as a TOML table: [mcmc_options.Triangle.c] prior.up = [...]

[extra]                       # present, so `lifex run` adds the populations after the fit
countries = [840]
```

**`[mcmc_options]`** takes the names of `e0mcmc.options(annual = TRUE)`, nested names joined by
dots, with as many values as bayesLife's: `a`, `delta`, `tau` (6 each), `Triangle.prior.low`
(4), `k.prior.up` (1), `sumTriangle.lim` (2), `outliers` (2), `k.c.ini.norm` (mean and sd) and
so on; the 59 names are listed in `docs/formats.md`. As in bayesLife, a setting replaces only its
own value: nothing derived from a default is recomputed. Starting values (`Triangle.ini.T1`,
`k.ini`, `omega.ini`, ...) take one value per chain or one for every chain. bayesLife's other
options are elsewhere: `auto.conf` is `[mcmc.auto]`, `country.overwrites` a file in `[data]`,
`include.hiv.countries` a key of `[data]`; `buffer.size` and the R functions have no meaning in
lifex.

## 6. The commands, step by step

`lifex run` does a whole run. The same steps can be taken one at a time, as an R script calls
bayesLife's functions in turn; each command records itself in the run's `manifest.json`.

```sh
lifex fit --config run.toml                # run.e0.mcmc: makes the run folder
lifex continue --run DIR --iter 20000      # continue.e0.mcmc
lifex extra --run DIR                      # run.e0.mcmc.extra
lifex diagnose --run DIR                   # e0.diagnose
lifex predict --run DIR                    # e0.predict, with the male projection
lifex gap estimate --run DIR               # e0.jmale.estimate
lifex gap predict --run DIR                # e0.jmale.predict
```

**`lifex fit --config FILE [--out DIR] [--replace] [--threads N] [--profile P] [--fix F]`** makes
the run folder, copies the inputs into it, and runs the chains with the convergence rule of the
settings. As in bayesLife, the starting state is the first stored draw, and a chain stores every
`thin`-th iteration and its last; an `iter` below `thin` is raised to `thin` with bayesLife's
warning. An existing folder is replaced only with `--replace`, and lifex only deletes a folder it
made (one with a `manifest.json`). When per-country bounds are in force, `fit` says which
populations and which bounds they change, and how many rows it ignores because their population
is not in the run.

**`lifex continue --run DIR --iter N`** runs N more iterations of every chain. Each chain goes on
from its saved state and random streams, so a run continued in steps equals a run without a stop,
bit for bit (if each stop falls on a multiple of `thin`; otherwise the draws are the same and the
stops are stored too, as in bayesLife). `--iter auto` is bayesLife's `continue.e0.mcmc(iter =
"auto")`. Continue a run before adding populations with `lifex extra`: bayesLife would sample the
added populations along with the world model after that, which lifex does not port.

**`lifex extra --run DIR [--e0 FILE] [--countries C1,C2] [--burnin B] [--thin T]
[--country-overwrites FILE] [--seed S] [--fix extra_from_all_chains]`** samples populations given
the world model's draws. As in bayesLife with a file: every population of the file that is not in
the estimation is processed, those already in the run (the prediction-only ones) sampled again
with the file's data, the others appended in file order; the file defaults to the run's female
file, so its include-code-0 (and code-3) rows are added and its prediction-only rows sampled
again. In every chain, each iteration takes the world parameters of a stored draw picked from
chain 1's draws after the burn-in (bayesLife issue #12; the fix `extra_from_all_chains`, given to
`extra` itself or to `fit`, picks from every chain), and each chain gets as many draws of the
added populations as it has stored draws. The file must have the run's years.

**`lifex diagnose --run DIR [--thin T] [--burnin B]`** is bayesLife's `e0.diagnose`: the
Raftery-Lewis diagnostic of every world and country parameter through bayesTFR's code, with
bayesLife's defaults (`thin = 225`, `burnin = 10000`), and bayesLife's verdict (green when no
parameter needs more iterations). It writes `convergence.json` and `diagnostics.csv`, which also
has the Gelman-Rubin R-hat and the effective sample size of every parameter. bayesLife's
diagnosis fails when the chains are too short for it ("Problem in e0.raftery.diag"); lifex
reports the failure in the same words, then how many draws each chain has after the burn-in and
thinning, how many Raftery-Lewis needs (600 per chain with bayesLife's settings) and what to do.
It still writes `convergence.json` (with `status` `error`) and records the step, and then exits
with status 1, as bayesLife's `e0.diagnose` stops with an error; `lifex run` goes on to the
prediction after a failed diagnosis, as bayesLife's automatic run does. The R-hat and effective
sizes of `diagnostics.csv` are written either way.

**`lifex predict --run DIR [--end-year Y] [--burnin B] [--nr-traj N] [--seed S] [--no-male]
[--trajectories] [--replace]`** is `e0.predict`: the chains' draws after the burn-in are pooled
and thinned to `nr_traj` trajectories as bayesLife thins them, each country is projected from its
last observation, the years between it and the present year are filled by the projection's
medians, and, with male data, the gap model is estimated (`gap.csv`) and male e0 projected from
each female trajectory. The command-line values override `[predict]`. `--trajectories` also
writes every trajectory (large: countries x years x trajectories values per sex). The projection
runs on one thread, drawing its random numbers from one stream in bayesLife's order (`--threads`
belongs to `fit` and `continue`). A trajectory that falls below e0 0 is the subject of the next
subsection.

**`lifex gap estimate --run DIR`** estimates the gap model alone; **`lifex gap predict --run DIR
[--seed S]`** projects male e0 from the female trajectories a `predict --trajectories` kept, with
the estimates in `gap.csv`.

**`lifex check`** is section 4.5; **`lifex mortcast`** section 11.

### Trajectories that fall below e0 0

bayesLife puts no lower bound on a projected female trajectory (bayesLife issue #9). Each year's
error has a spread that bayesLife looks up, by the previous year's e0, in a table that covers e0 0
to 999, so below 0 there is no spread (lifex's messages say "outside the spread table"). What
happens then depends on the year, and lifex does what bayesLife does:

* **Below 0 in a year before the second-to-last projected year:** the next year cannot be
  projected, and the whole prediction stops with an error ("country C: a trajectory reached e0
  X, outside the spread table, so its next year cannot be projected").
* **Below 0 in the year before the last projected year:** R's `rnorm` gets no spread, returns
  NaN without drawing a number and warns "NAs produced", so the trajectory's last year is NaN
  and the prediction goes on. lifex warns "NAs produced" once, with the number of such years;
  counts them in the manifest (the `predict` step's `nan_trajectory_years`); writes them as `NA`
  in `trajectories.csv.gz`; and leaves them out of the quantiles, means and standard deviations,
  as bayesLife's `na.rm = TRUE` does (a year with no other value is `NA`).
* **The male projection** (`predict` with male data, or `gap predict`) then stops at the first
  population with such a year, as bayesLife's `.do.jmale.predict` stops ("missing value where
  TRUE/FALSE needed"): lifex's error begins "female e0 is NaN in population C". The female
  prediction is already written.
* **Below 0 in the last projected year:** nothing follows it, so the value stays as it is,
  below 0, in the trajectories and the summaries.
* With `constant_variance = true` the spread is not looked up, so no trajectory stops, whatever
  its level.

The options: the fix `lower_bound=VALUE[:TRIES]` redraws a year's error that would take e0
below VALUE, up to TRIES draws in all, and then sets e0 to VALUE (MDMx uses `0:50`); the fix
`stop_negative_e0` stops the prediction in the year before the last too, as in every earlier year;
`--no-male` predicts female e0 without the male projection. `docs/fidelity.md`, section 2, says
how this was checked against R.

## 7. Convergence

`[mcmc] convergence` (or `iter = "auto"`) chooses when the chains stop:

* **`none`** (bayesLife's default): `iter` iterations.
* **`bayeslife-auto`** (bayesLife's `iter = "auto"`): `[mcmc.auto]`'s `iter` iterations in
  `[mcmc.auto]`'s `nr_chains` chains (bayesLife ignores `iter` and `nr.chains` here, and so does
  lifex), then `e0.diagnose(thin, burnin)`; while it is not green, or fails, `iter_incr` more
  iterations and another diagnosis, at most `max_loops` diagnoses. Each check is a row of
  `convergence.csv`.
* **`mdmx`**: the rule of the MDMx project. After `iter` iterations, the chains have converged
  when every world parameter but k and lambda_k has an R-hat at most `rhat_max` and, each chain
  projecting every country's female e0 to the check year from all its stored draws after burn-in
  with the same random numbers, the chains' medians lie within `tol_median` years of each other
  and their 2.5 % and 97.5 % points within `tol_bounds`; otherwise `iter_incr` more iterations,
  at most `max_loops` checks. The rows are in `convergence_mdmx.csv`.

`lifex diagnose` can be run on any run, whatever its rule.

**The world k and lambda_k (bayesLife issue #8).** In the annual model with many countries,
bayesLife's Metropolis-Hastings step for lambda_k (the precision of the countries' k around the
world k) almost never accepts a proposal, so lambda_k stays at its starting value, and the world
k moves very slowly. lifex has the same sampler, so its chains do the same
(`docs/upstream-issues.md`, the row of bayesLife #8). Two consequences:

* In `diagnostics.csv`, lambda_k has R-hat `Inf`, effective size 0 and `NA` in every
  Raftery-Lewis column: bayesTFR's diagnosis leaves out a parameter that is constant in a chain
  (`docs/formats.md`, section 2.5).
* k mixes so slowly that the iterations Raftery-Lewis asks for are out of reach: in a run on the
  example's data (3 chains of 30,000 iterations, seed 4711, diagnosed with thin 10 and burn-in
  10,000) it asked for about 16 million iterations for k (15,977,600). In the runs made for lifex
  so far, bayesLife's rule (`bayeslife-auto`, and the verdict of `lifex diagnose`) therefore
  stayed red: the runs would have had to be far longer than is practical for it to turn green.

The MDMx project's rule, `convergence = "mdmx"`, is lifex's documented way around this: it leaves
k and lambda_k out of its R-hat check and judges the chains by what they are for, their
projections (the chains' medians and 95 % bounds of every country's female e0 at the check year
must agree). It changes neither the sampler nor any default. A sampler that mixes k and lambda_k
(a slice step) is planned as a separately named sampler, never the default.

## 8. Random numbers and reproducibility

Every chain draws from its own random streams (ChaCha20), derived from the run's seed and the
chain's number; the countries of an iteration each have their own stream. So a run is the same,
draw for draw, whatever the number of threads, and the same on every computer of a system type;
the same seed gives the same run. On other systems the arithmetic of a few functions can differ
in the last bit (`docs/fidelity.md`), which can change a draw after many iterations. Without a
seed lifex picks one and records it in `manifest.json`.

These are not R's random numbers, so a lifex run does not reproduce an R run draw for draw; its
results differ from R's as R's differ between two seeds.

`manifest.json` records everything needed to repeat a run: lifex's version and commit, the
compiler and system, every setting with the defaults in force filled in (every one of
`[mcmc_options]`, the seed, the file's layout, the prediction's seed, the `mdmx` rule's check
year and burn-in), the fixes in force, the seeds, the SHA-256 of every input, and each command run
with its time and details. Two settings stay as given: `threads`, on which the results do not
depend, and `[predict] nr_traj`, whose default depends on the chains' length when predicting
(each prediction records the number it used).

## 9. Fixes and profiles

By default lifex reproduces bayesLife 5.3-1, bayesTFR 7.4-5 and MortCast 2.8-0 as published,
including their known problems. Each change lifex offers is a named option, off by default, tied
to the issue reported upstream. Most repair a published behaviour that stops a run or leaves a
value missing where the model has an answer; three are alternatives to a choice the published
model makes on purpose, which the MDMx project needed for its data (`stop_negative_e0`,
`gap_ref_year` and `mortcast_ax`; `docs/fidelity.md`, section 3, gives the kind of each). The
command line calls them all fixes:

| Fix | What it changes | Acts in | Issue |
|---|---|---|---|
| `lower_bound=VALUE[:TRIES]` | a year's error that would take projected female e0 below VALUE is redrawn, up to TRIES draws in all (default 50), then e0 is set to VALUE (bayesLife's behaviour: section 6, "Trajectories that fall below e0 0") | `predict` | bayesLife #9 |
| `stop_negative_e0` | a trajectory below 0 in the year before its last stops the prediction, rather than leaving its last year NaN (section 6) | `predict` | bayesLife #9 |
| `gap_ref_year=YEAR` or `=mdmx` | the gap model's covariate year when the data begin after 1953 or end before it (`mdmx`: MDMx's rule) | `predict`, `gap estimate`, `gap predict` | bayesLife #10 |
| `gap_min_e0d75=N` or `=mdmx` | equation 1 without its (e0F - 75)+ term when fewer than N population-years have it | `predict`, `gap estimate`, `gap predict` | bayesLife #11 |
| `gap_eq2_sigma_fallback[=VALUE]` | equation 2's sigma when the data cannot estimate it (default value bayesLife's annual 0.3429213) | `predict`, `gap estimate`, `gap predict` | bayesLife #11 |
| `impute_male_beyond_projection` | the male projection fills every male year between a population's last male observation and the present year, however many, rather than stopping as bayesLife does when there are more of them than projected years | `predict`, `gap predict` | not reported |
| `extra_from_all_chains` | `lifex extra` picks world draws from every chain, not chain 1's only | `extra` | bayesLife #12 |
| `raftery_skip_constant` | Raftery-Lewis skips parameters constant in a chain and reports chains too short for it | `diagnose` (and `fit`'s convergence rules) | bayesTFR #15 |
| `mortcast_ax=last` | MortCast's a_x from the last year of the rates, not the mean over every year | `mortcast` | MortCast #6 |
| `mortcast_unreachable=report` or `=error` | a target e0 the schedule cannot reach is reported or stops the run (MortCast returns the schedule at its bound, silently) | `mortcast` | MortCast #7 |

Give a fix to the command it acts in, as `--fix NAME[=VALUE]` (repeatable), where it acts on that
command only; or give it to `fit` or `run` (`--fix`, or the `[fixes]` table:
`lower_bound = { value = 0, max_tries = 50 }`, `extra_from_all_chains = true`,
`gap_ref_year = 1960`), where it stays in force for the run's later commands. A command refuses a
fix that does nothing there, and says where it acts. `lifex mortcast` does not read a run folder,
so MortCast's two fixes are given to it alone. Every fix in force is written to `manifest.json`.
`docs/fidelity.md` says what each fix does in detail.

**`--profile mdmx`** (or `profile = "mdmx"` in the settings file) turns on the set the MDMx
project uses: `lower_bound=0:50`, `gap_ref_year=mdmx`, `gap_min_e0d75=mdmx`,
`gap_eq2_sigma_fallback` and `mortcast_ax=last`.

## 10. Comparing with R bayesLife

The same files run in R bayesLife, so you can check lifex on your own data. With the example's
settings:

```r
library(bayesLife)
m <- run.e0.mcmc(sex = "Female", annual = TRUE, my.e0.file = "e0F.txt", use.wpp.data = FALSE,
                 start.year = 1950, present.year = 2020, nr.chains = 3, iter = 4000, thin = 2,
                 seed = 2019, output.dir = "bayesLife.output")
p <- e0.predict(sim.dir = "bayesLife.output", end.year = 2100, burnin = 1000, nr.traj = 1000,
                seed = 2019, my.e0.file = "e0M.txt")
```

(bayesLife looks the country codes up in WPP 2019's location table; codes that are not WPP's need
a `my.locations.file` with `country_code`, `name` and `location_type` columns.) The prepared
data are the same bit for bit; the chains and projections differ as two R runs with different
seeds differ. To compare, set the burn-in, iterations and trajectories alike and compare
quantiles, allowing for the Monte Carlo error of runs this short.

## 11. MortCast

`lifex mortcast DIR` runs MortCast's `lileecarter.estimate` and `mortcast` (with rotation, by
default) on a work folder holding `rates.csv` (pop, sex, year, age, mx: each population's
single-year death rates over its fitting window) and `e0.csv` (pop, year, female, male: the target
e0), and writes `mx.csv` (pop, sex, year, age, mx). It is the layout of the MDMx project's MortCast
step, described in `docs/formats.md`. By default a_x is MortCast's own (the mean over every year of
the rates); `--fix mortcast_ax=last` or `--profile mdmx` takes it from the last year, and
`--fix mortcast_unreachable=report` writes `shortfall.csv` with every target the schedules
cannot reach (MortCast issue #7).

## 12. MDMx and development commands

`lifex --help` lists them after the public commands: `run-job` (one of MDMx's bayesLife runs, from
MDMx's `settings.json`), `forecast-from-r` (MDMx's final forecast from R bayesLife's stored
chains, with R's generators), `replay` (one chain with R's generators, compared with R's chain),
`check-prepared` (lifex's data preparation against bayesLife's, bit for bit), `prepare`, `mcmc`
(chains without a run folder, for benchmarks) and `geweke` (Geweke's joint-distribution test of
the sampler). They serve the MDMx project and lifex's own parity checks, and keep their names and
files so that those scripts keep working. They are for developers: the scripts that use them are
in the repository's `bench/` folder (described in its `README.md`), which the release archives do
not include.

## 13. When something goes wrong

* **"... exists and is not empty"**: give another `--out`, or `--replace` to replace a lifex run.
* **"The number of simulations is 0. Burnin might be larger than the number of simulated
  values"** (bayesLife's words): the prediction's burn-in (default 10,000) is at least the chains'
  length; lower `[predict] burnin` or `--burnin`.
* **"Problem in e0.raftery.diag"**: the chains are too short for Raftery-Lewis at this thinning
  (each chain needs 600 draws after burn-in and thinning; the message gives the number each chain
  has); lower `--thin` or `--burnin`, or run longer with `lifex continue`. `lifex diagnose` then
  exits with status 1 (section 6). If the chains are long enough, a parameter is constant within
  a chain (bayesTFR issue #15; the fix `raftery_skip_constant`).
* **R-hat `Inf`, effective size 0 and `NA` for lambda_k** in `diagnostics.csv`, and a red
  verdict that asks for millions of iterations for k: bayesLife issue #8 (section 7).
* **"a trajectory reached e0 ..., outside the spread table"**, or **"NAs produced"** and then
  **"female e0 is NaN in population ..."**: a projected trajectory fell below e0 0; bayesLife
  does the same. Section 6, "Trajectories that fall below e0 0", says what happens in each case
  and what to do.
* **"population ...'s male e0 ends N years before the present year, more than the M years the
  prediction projects"**: bayesLife's male projection stops here too ("missing value where
  TRUE/FALSE needed"), because it fills those male years with weights that run out after M
  years. Predict at least N years ahead, give male e0 nearer the present year, or use the fix
  `impute_male_beyond_projection`, which fills every year.
* **"the gap model's covariate year ... is not in the data"** or **"equation 1 cannot be
  fitted"**: bayesLife issues #10 and #11; see the fixes `gap_ref_year` and `gap_min_e0d75`, or
  predict with `--no-male`.
* **"unknown field"** in the settings: a misspelt key; the message names it.
* **"include_code must be 0, 1, 2 or 3"**: lifex does not read WPP's include table; give every
  country its code.

A run's `manifest.json` lists every step that finished. A step that fails is not recorded there,
but may have written some of its files: run it again (with `--replace` for `predict`).
