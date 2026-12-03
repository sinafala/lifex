# Phase 1, first milestone: the record

December 2026. What was built, how it was checked, and what was measured. Runs on the Human
Mortality Database (HMD) are reported here only as timings and test statistics; their inputs,
chains and parameter values stay on the machine that ran them.

## What exists

| Crate | Modules | What they do |
|---|---|---|
| `lifex-core` | `nmath` | R 4.5.3's `pnorm` (Cody), `dnorm`, `dgamma`, ported |
| | `spread` | bayesLife's spread table `loess_sd` and `loess.lookup()` |
| | `dl` | the double-logistic `g.dl6`; a country's log-density, exact kernel (bayesLife's C order) and fast kernel (log scale, cached logistic terms); the world-level log-densities |
| | `options` | `e0mcmc1y.options()`: priors, bounds, slice widths |
| | `data` | the data preparation of `run.e0.mcmc(annual = TRUE, my.e0.file = ...)` |
| | `samplers` | bayesLife's slice sampler, `rnorm.trunc`, `rgamma.ltrunc` |
| | `mcmc` | the sweep as public steps, in bayesLife's order; starting values; a chain |
| | `rng` | ChaCha20 streams: one per chain for the world steps, one per country |
| | `geweke` | Geweke's joint-distribution test |
| `lifex-io` | | e0 files in bayesLife's layout; R's stored starting values; chains as CSV |
| `lifex-cli` | | `lifex prepare`, `check-prepared`, `mcmc`, `geweke` |

34 tests (and one long report test, run with `--ignored`), run by CI on macOS, Linux and Windows.

## Exact tests against R (scoping plan, section 6.1)

Fixtures from the installed R packages (`fixtures/make_fixtures.R`). On macOS:

| Piece | Values | Result |
|---|---|---|
| `pnorm` | 1,145 | all bit-identical |
| `dnorm` | 1,151 | all bit-identical |
| `dgamma` | 304 | largest relative difference 1.7e-13 (R's `ebd0` not ported) |
| `dnorm.trunc`, `par.integral` | 604 | all bit-identical |
| spread look-up (`cut()` index and value) | 5,107 | all identical, including every break point, both ends and values outside |
| `g.dl6` | 1,320 | all bit-identical |
| a country's log-density, exact kernel | 360 | all bit-identical (49 of them are -Inf in R) |
| the same, fast kernel | 360 | largest relative difference 3.5e-15 |
| `logdensity.Triangle.k.z` | 200 | all bit-identical |
| `logdensity.lambda` | 200 | largest relative difference 5.1e-15 (through `dgamma`) |
| `e0mcmc1y.options()` | 104 | all bit-identical |
| data preparation, wpp2019 | 180 countries, 12,235 gains, 12,420 observed values | all bit-identical |
| data preparation, synthetic (gaps, outliers, include codes 0-2, `last.observed`, a window) | 6 countries, 202 gains | all bit-identical |
| data preparation, MDMx's 48 HMD runs (local, `bench/check_prepared_all.sh`) | 9 to 36 populations per run; 912 population-runs, 60,494 gains | all bit-identical |

On Linux and Windows, where the system maths library differs from macOS's, the numerical pieces
agree with R's macOS values to 3.3e-16 relative or better; the data preparation is bit-identical.

The HMD check reads the tab-separated file that bayesLife read (15 significant digits). From
MDMx's CSV of the same data (16-17 digits) only 54 of the 3,371 gains are bit-identical: R's
parser accumulates digits in a `long double`, a `double` on Apple Silicon, and so differs from
correct rounding in the last bit beyond 15 digits.

## Step tests (section 6.2)

Every step, applied once to 40,000 exact draws of its conditional (from the known distribution or
by inverting a fine quadrature of a density written in the test), leaves that conditional
unchanged: Kolmogorov-Smirnov p-values between 0.04 and 0.91 for the slice sampler (truncated
normal, two widths; gamma on (0, inf)), `rnorm.trunc`, `rgamma.ltrunc`, world D1-D4, world k
(Metropolis-Hastings), world z, the six country coordinates (fast kernel; three also with the
exact kernel), omega (Gibbs), lambda_1, lambda_3, lambda_z and lambda_k (Metropolis-Hastings).

## Geweke's joint-distribution test (section 6.3)

Four synthetic countries, six gains each; 38 statistics (each world parameter and its square, the
countries' average of each parameter and of its square).

| Design | Draws | Largest \|z\| |
|---|---|---|
| fast kernel, sum limits that never bind | 400,000 | 1.99 |
| exact kernel, the same | 200,000 | 2.06 |
| bayesLife's sum limits [30, 86], against the joint its conditionals define | 200,000 | 2.76 |
| the same, longer, another seed | 1,600,000 | 2.84 |
| the same, longer, another seed | 6,400,000 | 2.05 |

**bayesLife's effective prior.** bayesLife's world-level steps normalise the countries' truncated
normals over their bounds only, while its country steps also keep D1 + D2 + D3 + D4 within
[30, 86]. These conditionals belong to a joint distribution in which the stated prior of the
world parameters is multiplied by K^C, K being the probability that a country's D1..D4, drawn
within their bounds, sum to within the limits, and C the number of countries. Against the stated
hierarchical prior (each country redrawn until its sum is within the limits) the sampler's
moments differ by |z| up to 147 in the test's prior-dominated setting: the world D means lower,
the lambdas higher. This is a property of bayesLife's sampler, which lifex reproduces; how much
it matters with real data (where the gains pin the countries' parameters) is a question for
Phase 2.

**bayesLife's ten-try rule.** `rnorm.trunc` and `rgamma.ltrunc` test their counter after the
loop, so when the tenth draw is the first inside the bounds, R still replaces it by the bound
(and warns). lifex keeps this rule and counts each occurrence. It never occurred in the HMD and
wpp2019 runs below.

## Speed (section 5): the MCMC at equal iterations

One chain, thin 20, on Sam's M1 Max shared with other work (load average 5-9). R:
`run.e0.mcmc(annual = TRUE, parallel = FALSE)`, cost per iteration from the difference of two run
lengths. lifex: the sweeps of `lifex mcmc`.

| Data | Iterations | R | lifex fast, 1 thread | lifex exact, 1 thread | lifex fast, 4 threads |
|---|---|---|---|---|---|
| wpp2019 (bundled), 180 countries, 12,235 gains | 600 | 61.8 ms | 2.36 ms (26x) | 10.98 ms (5.6x) | 0.81 ms (76x) |
| HMD job `full-2015`, 36 populations, 3,371 gains | 3,000 | 13.03 ms | 0.604 ms (21.6x) | 2.57 ms (5.1x) | 0.228 ms (57x) |
| HMD job `win-2015`, 36 populations, 1,708 gains | 3,000 | 11.55 ms | 0.359 ms (32x) | 1.78 ms (6.5x) | 0.151 ms (77x) |
| WPP job `full-2010` (MDMx's WPP book), 170 countries, 10,175 gains | 600 | 58.9 ms | 2.05 ms (29x) | 10.43 ms (5.6x) | 0.71 ms (83x) |

The stop rule's gate (the MCMC at least 5x faster than R on `full-2015` at equal iterations) is
passed by the fast kernel on one thread (21.6x); the exact kernel, which follows bayesLife's C
code operation by operation, is about as fast as bayesLife's own C arithmetic (5.1x overall).

Per country and iteration (wpp2019, `full-2015`): R 344 and 362 us; lifex fast 13.1 and 16.8 us. Longer lifex runs
(6,000 and 30,000 iterations) give the same costs within 2 %. R's full `full-2015` run (three
chains of 160,000 iterations in parallel, on the M4 under batch load) spent 2,008 s in the MCMC;
lifex's three chains of 160,000 iterations took 99 s of wall time on three threads.

The draws do not depend on the number of threads (tested), so the four-thread figures change
nothing but time.

## First posterior parity (section 6.5): HMD job `full-2015`

lifex ran three chains of 160,000 iterations (thin 20) from R's own starting values (the first
stored draw of each of R's chains), on the file bayesLife read; R's stored chains are the
reference; burn-in 10,000 iterations, so 7,500 draws per chain. z = (R - lifex) /
sqrt(MCSE_R^2 + MCSE_lifex^2), with Monte Carlo standard errors from coda's effective sample
sizes. The same comparison of lifex with itself (another seed, the same starting values) is the
yardstick of how far a correct sampler differs from itself.

Run-to-run yardsticks: R's rerun with another seed and its own random starts
(`bench/r_rerun_mcmc.R`, 2,188 s of MCMC on the M1), and a second lifex run with another seed.

| Comparison | World, max \|z\| (k, lambda_k left out) | z of k's mean | z of lambda_k's mean | Country z of the means: sd | Country z (864): share \|z\| > 3 |
|---|---|---|---|---|---|
| R vs R (another seed) | 1.53 | -0.15 | 0.10 | 0.81 | 0.12 % |
| lifex A vs lifex B | 2.68 | 4.02 | 3.98 | 1.63 | 2.89 % |
| R vs lifex A | 1.82 | 3.29 | 3.06 | 1.35 | 1.16 % |
| R vs lifex B | 2.12 | -0.35 | -1.12 | 0.97 | 0.23 % |
| R (another seed) vs lifex A | 1.97 | 3.31 | 2.69 | 1.20 | 0.46 % |
| R (another seed) vs lifex B | 3.14 | -0.17 | -1.03 | 1.12 | 0.35 % |

Section 6.5's criteria (world \|z\| <= 4 apart from k and lambda_k; at most 1 % of the country z
beyond 3) are met by every comparison except those with lifex's run A. Run A's chain 2 spent a
long stretch in the region of small lambda_k where bayesLife's independence Metropolis-Hastings
step for lambda_k is almost never accepted (the countries' truncation constants, to the power -C,
dominate). Its k block was then far from the other runs', and the countries' k, z and D4 moved
with it; per-parameter effective sample sizes do not see so slow a mode, so the z-statistics of
everything coupled to it are inflated, against R and against lifex's own run B alike.

The k block across runs (six R chains in two runs; 24 lifex chains in eight runs, all from R's
starting values): the chain means of k and lambda_k do not differ significantly between the
engines (Welch p = 0.28 and 0.38; F test of their spreads p = 0.29 and 0.19). Leaving the shared
starting value of chain 2 (at the bottom of bayesLife's starting range for lambda_k) took R 8,240
iterations and lifex 400 to 83,320, R's value being the median of lifex's eight. After burn-in,
lifex's chains spent more of their draws in the sticky region than R's in this sample (12 % of
draws against 3.5 %), which is not significant with six R chains and is the open question of this
milestone. The k and lambda_k steps keep their exact conditionals in that region with 36 countries
(a step test, KS p = 0.83 and 0.56; the lambda_k step accepts 3.3 % of proposals there), so a
difference, if real, is in how the chains move between regions, which only more R chains (or the
replay of section 6.4) can measure.

The draws behind these numbers stay on the machine that ran them.

## Replay against R (section 6.4): the k-block question settled

lifex's replay mode draws from R's own generators (`crates/core/src/rrng.rs`: the
Mersenne-Twister with `set.seed`'s scrambling, inversion normals, `exp_rand`, `rgamma`), in
bayesLife's order of draws, so that one chain can be compared with R's sequential chain
(`run.e0.mcmc(nr.chains = 1, parallel = FALSE, seed = ...)`) draw by draw. Against R, 12,338 draws
of the generators are bit-identical; that needed the fused multiply-adds that clang uses when it
compiles R on Apple Silicon (in `qnorm`, `exp_rand`, `rgamma` and the `runif` and `rnorm`
wrappers).

| Data | Iterations (draws compared) | Agreement with R's chain |
|---|---|---|
| wpp2019, 180 countries | 300 (every draw) | every parameter of every draw within 5.1e-15 (R writes 15 digits) |
| the synthetic file, 6 countries (a CI test on Apple Silicon) | 200 (every draw), both kernels | within 4.9e-15 |
| HMD job `full-2015`, lambda_k started at R's chain-2 start, in the sticky region | 40,000 (every draw), both kernels | within 5.2e-15 |

In that last run R's chain stays at its starting lambda_k for 24,645 iterations, accepts one
proposal and stays at the new value to the end, with world k moving in 61 % of the iterations;
lifex reproduces the iteration of the escape and the value reached. So lifex's sampler is R's
transition kernel, draw for draw, through the region where the lambda_k step sticks, and R's own
chains stay there as long as lifex's did (24,645 iterations here, against 8,240 in R's stored
chain 2 and up to 83,300 in lifex's): the difference in time at low lambda_k between the samples of
chains above was chance in heavy-tailed sojourns, not a difference between the engines. With the
fast kernel the replay also agrees through 40,000 iterations: its rounding differences never
changed a decision there.

## Next

* Phase 2: continuation and MDMx's convergence loop, the extra populations
  (`run.e0.mcmc.extra`), projection with the lower bound, the gap model, MortCast, coda-compatible
  diagnostics, the CLI writing MDMx's files, parity on all 48 HMD runs and some WPP runs.
* Parquet output; a pure-Rust `libm` for the same bits on every system.
