# Benchmarks and parity checks

These scripts compare lifex with R bayesLife 5.3-1. They read their inputs at run time and write
only to a folder you name, which must be **outside this repository**: an input or a chain derived
from the Human Mortality Database must never enter it. bayesLife's bundled wpp2019 data is the
public test set and can be used anywhere.

| Script | What it does |
|---|---|
| `r_time_mcmc.R` | Times R's MCMC (`run.e0.mcmc(annual = TRUE)`, one chain, `parallel = FALSE`, thin 20) at a given number of iterations, on wpp2019 or on an e0 file; the set-up cancels by differencing two run lengths |
| `time_lifex.sh` | Times lifex's MCMC at the same iterations, with both kernels, one thread and four |
| `r_dump_prepared.R` | Dumps bayesLife's prepared data at full precision, for `lifex check-prepared`: from an R simulation's `bayesLife.mcmc.meta.rda`, or built from an e0 file without the MCMC |
| `check_prepared_all.sh` | Runs that comparison on every run of an MDMx batch folder |
| `r_rerun_mcmc.R` | Reruns R's MCMC with another seed (the R-against-R yardstick) |
| `parity_chains.R` | The spread of chain means within and between engines, and R-hat over all chains |
| `mortcast_inputs.py` | Rebuilds the MortCast inputs (`rates.csv`, `e0.csv`, `settings.json`) of each bayesLife run of an MDMx book's chapter 12, as `mdmx.bayeslife.schedules` builds them for its first call, from MDMx's artefact store (read only; run with MDMx's Python) |
| `mortcast_parity_all.sh` | Runs MDMx's own `R/mortcast_schedules.R`, `lifex mortcast` and `r_mortcast_17.R` on every run folder, then `compare_mortcast.py` |
| `r_mortcast_17.R` | The same MortCast calls as MDMx's script, writing the rates at 17 significant digits (MDMx's `fwrite` writes 15) |
| `compare_mortcast.py` | Compares lifex's `mx.csv` with R's in every run folder: largest differences, rates beyond 1e-12, rates equal at R's 15 digits and bit-identical to R's full precision (`mortcast_parity.csv`) |
| `parity_zstats.R` | Compares lifex's chains with R's stored chains: means, sds and quantiles of every world and country parameter, by z-statistics with Monte Carlo standard errors from coda's effective sample sizes |
| `lifexR_speed.R` | Times bayesLife and lifexR (lifex's streams on one and four threads; R's random numbers) step by step on wpp2019, annual model: the MCMC, the added aggregates, the female and male projections (the performance report's table; needs R with bayesLife 5.3-1 and lifexR) |
| `lifexR_spread.sh`, `lifexR_spread.R`, `lifexR_spread_compare.R` | Three bayesLife runs and three lifexR runs of wpp2019 annual with different seeds, forecast, and compared pairwise as R is compared with itself (plan, section 6) |
| `kblock_runs.R`, `r_replay_run.R` | R's chains for the k-block question and for lifex's replay mode (`lifex replay`) |
| `r_gap_estimates.R` | R's gap-model estimates of a run (with MDMx's patches where its driver applies them) |
| `compare_forecasts.R` | Compares two `forecasts.csv` quantile by quantile (R's 15 digits) |
| `forecast_parity_all.sh` | `lifex forecast-from-r` on every run of a batch from R's chains, compared with R's forecasts; with `GAP=own` lifex estimates the gap model itself and `compare_gap_estimates.py` compares its estimates with R's |
| `forecast_yardstick.R` | Forecasts of independent runs against a reference, by sex, horizon band and quantile, beside MDMx's tolerances |
| `native_all.sh` | `lifex run-job` on every run of a batch, with R's chains forecast again with other trajectory seeds as a yardstick |
| `r_rerun_job.sh` | MDMx's own R driver on one job with another seed (run where the batch is), the whole-run R-against-R yardstick |
| `yardstick_reruns.sh` | lifex, R's rerun and R's same chains against R's stored forecast, on the rerun jobs |
| `collect_reruns.sh` | Copies R's reruns back from the M4 and forecasts their chains with R's seeds (exactness) and unrelated seeds (the yardstick); `OFFSET=n` for a rerun made with seed + n |
| `e0_scores.py` | The e0 errors of R's, lifex's and R's same chains' forecasts against the e0 observed after each origin |
| `compare_raftery.py` | lifex's Raftery-Lewis on R's chains against the R driver's last check |
| `summarise_native.py` | Pools the per-run yardsticks into one table, with lifex's and R's loops and run times |
| `ch12_scores.py` | MDMx's chapter 12 (the forecast evaluation) run cell by cell in a book's own checkout, read only, with the forecasts of named bayesLife runs replaced (lifex's, or R's rerun); every number the chapter reports, the per-point measures of the bayesLife entries and every overall comparison (run with the book's Python) |
| `ch12_compare.py` | A reference run of `ch12_scores.py` against the book's published numbers, and the variants against the reference |
| `ch12_verdict.py` | The stop rule on the scores: per run and per job, lifex against R beside R against itself, with a permutation test |

## Typical use (from the repository root)

```
cargo build --release
OUT=/path/outside/the/repository

# timing at equal iterations
Rscript --vanilla bench/r_time_mcmc.R wpp  $OUT 600 100
Rscript --vanilla bench/r_time_mcmc.R file $OUT 3000 500 <female.tsv> <locations.tsv> 1751 2015
bash bench/time_lifex.sh $OUT/lifex <female.tsv> 1751 2015

# exact data parity with an R run
Rscript --vanilla bench/r_dump_prepared.R <R simulation folder> $OUT/prepared
target/release/lifex check-prepared --e0 <female.tsv> --start 1751 --present 2015 \
    --r-dldata $OUT/prepared/r_dldata.csv

# posterior parity: lifex's chains from R's starting values, then the z-statistics
target/release/lifex mcmc --e0 <female.tsv> --start 1751 --present 2015 --iter 160000 --thin 20 \
    --chains 3 --threads 3 --init-from-r <R simulation folder> --out $OUT/lifex-chains
Rscript --vanilla bench/parity_zstats.R <R simulation folder> $OUT/lifex-chains $OUT/parity 10000

# MortCast on MDMx's 48 HMD runs (data stay under MDMx's work/)
W=<MDMx>/work/lifex/mortcast
(cd <MDMx> && MDMX_PROJECT=companion MDMX_SCRATCH=$W/scratch \
    .venv/bin/python <lifex>/bench/mortcast_inputs.py --out $W/hmd)
bash bench/mortcast_parity_all.sh $W/hmd <MDMx> 2

# chapter 12's scores with lifex's forecasts (from the book's checkout, with its Python; read only)
S=<MDMx>/work/lifex/scores
(cd <MDMx> && MDMX_PROJECT=companion MDMX_SCRATCH=$S/scratch/hmd-reference .venv/bin/python \
    <lifex>/bench/ch12_scores.py --chapter companion/analysis/12-evaluation.qmd --out $S/hmd/reference \
    --mode reference --verify-recompute)
(cd <MDMx> && MDMX_PROJECT=companion MDMX_SCRATCH=$S/scratch/hmd-lifex .venv/bin/python \
    <lifex>/bench/ch12_scores.py --chapter companion/analysis/12-evaluation.qmd --out $S/hmd/lifex \
    --mode variant --ref $S/hmd/reference --sub '<native outdir>/{run}/native/forecasts.csv' --runs all)
<MDMx>/.venv/bin/python bench/ch12_compare.py --published <MDMx>/companion/results/numbers.json \
    --ref $S/hmd/reference --variant lifex=$S/hmd/lifex --out $S/hmd/compare
<MDMx>/.venv/bin/python bench/ch12_verdict.py --book $S/hmd --all lifex:rsame \
    --matched lifex8:rerun8:rsame8 --runs <the rerun jobs>
```

`ch12_scores.py` replaces `mdmx.artifacts.stage` with a version that loads a stored step when its
cache key is the reference run's and otherwise computes it in memory, only for the steps keyed on
bayesLife's forecasts (MortCast's schedules); every writer of the book (tables, figures, numbers,
provenance, the store) is disabled. Each run needs its own `MDMX_SCRATCH` (R's work folders).

**Give lifex the file that bayesLife read.** MDMx's runs pass bayesLife a tab-separated file
written by data.table's `fwrite`, with 15 significant digits. Read from that file, lifex's prepared
data are bit-identical to bayesLife's. Read from a file with 16 or 17 digits, they can differ in
the last bit: R's parser (`R_strtod`) accumulates the digits in a `long double`, which is a
`double` on Apple Silicon, so beyond 15 digits it can land one unit in the last place away from
the correctly rounded value that lifex reads.

Keep runs moderate on a shared machine: at most four cores, in the background, with a log.
