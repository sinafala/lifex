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
| The gap model's estimation (`e0.jmale.estimate`, hett's `tlm`) | `gap::estimate` | wpp2019 (`fixtures/gap_wpp2019_*`) | coefficients within 1.4e-9 to 1.9e-6, degrees of freedom within 4.0e-6, equation 2's σ bit-identical: hett estimates the degrees of freedom with R's `nlm`, which is not yet ported |
| The male prediction (`.do.jmale.predict`) | `gap::predict_male` | `e0.predict(seed = 13, predict.jmale = TRUE)` on wpp2019 with R's estimates | 5,940 female and 5,940 male trajectory values, all bit-identical |
| `run.e0.mcmc.extra` (the populations added after the world fit) | `extra` | the synthetic file, two chains (`fixtures/extra_synth.csv`) | 720 values within 5.0e-15 |
| MDMx's final forecast (each chain predicts from all its stored draws after burn-in with seed + chain; pooled quantiles, low tail, gap σs, the bound's counts) | `forecast`, `lifex forecast-from-r` | the HMD runs below | see below |

Found while replaying `run.e0.mcmc.extra`: with a user's file, bayesTFR counts every row as
"replaced", so the extra step processes every population of the file outside the estimation,
whether or not it was asked for, re-initialising and re-sampling the prediction-only ones. MDMx's
HMD runs are unaffected (their include-code-0 rows are exactly the populations asked for).

## MDMx's final forecasts recomputed from R's chains

`lifex forecast-from-r` reads a run's stored R chains and recomputes MDMx's `forecasts.csv` with
R's generators and seeds; `bench/forecast_parity_all.sh` compares every run with R's file
(R's gap estimates from `bench/r_gap_estimates.R`).

See the results table, added when the batch completes.

## Not yet done

* R's `nlm` (UNCMIN), so that lifex's own gap estimates equal R's to rounding (with them the male
  quantiles of `full-2015` differ from R's by at most 0.011 years; the female ones are exact).
* The native runner: MDMx's convergence loop (world R-hat, the chains' forecasts at the check
  year) with continuation, and the files `diagnostics.csv` and `timing.csv`; the Raftery-Lewis
  diagnostic (bayesTFR #15).
* MortCast 2.8-0 (`lileecarter.estimate`, `mortcast`), with MortCast #6-#9 as options.
* Parity on WPP and US runs; R-against-R reruns as the yardstick for runs lifex samples itself.
* The parity report.
