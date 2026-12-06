# The issues reported to bayesLife, bayesTFR, MortCast and snowFT, and what lifex does

I reported these issues to the packages' maintainers while building lifex for the MDMx project:
the first round on 3 December 2026, the second (bayesLife #18-#21, bayesTFR #17-#19, MortCast #10,
snowFT #2 and comments on five issues of the first round) on 4 December. The behaviours in the
later sections, found since, have not been reported yet; they are listed here for the packages'
maintainers as much as for lifex's users. By default lifex reproduces the packages as published (bayesLife
5.3-1, bayesTFR 7.4-5, MortCast 2.8-0), so that the faithful mode stays the reference for parity
with R. Where MDMx fixed or worked around an issue, lifex offers the fix as a named option. Neither
changes anything else.

The program's fixes are named in `docs/guide.md`, section 9. Names written as Rust paths
(`projection::LowerBound`, `mcmc::step_lambda_k`, ...) are the items of lifex's library that do
the work, in the repository's source (`crates/core`), for developers; so are the files of
`fixtures/` and `bench/` named below, which the release archives do not include.

| Issue | What it is | lifex by default (as R) | lifex's option (MDMx's fix) | Status in lifex |
|---|---|---|---|---|
| [bayesLife #8](https://github.com/PPgp/bayesLife/issues/8) | Annual model: λ_k is (almost) never updated with many countries; world k nearly stops | The same independence Metropolis–Hastings step (`mcmc::step_lambda_k`); the replay reproduces R's stuck stretches draw for draw. What it does to the diagnostics and to bayesLife's convergence rule, and the `mdmx` rule around it: `docs/guide.md`, section 7 | none yet (a slice step for k and λ_k is planned as a separate, clearly named sampler) | ported |
| [bayesLife #9](https://github.com/PPgp/bayesLife/issues/9) | e0 trajectories that fall below 0 end the whole prediction | No lower bound: a trajectory below 0 stops the prediction, or, in the year before its last, leaves that year NaN ("NAs produced"), and the male projection then stops (every case: `docs/guide.md`, section 6, "Trajectories that fall below e0 0") | the fix `lower_bound` (`projection::LowerBound`: redraw below the bound, up to `max_tries`, then the bound); the fix `stop_negative_e0` stops in the year before the last too | ported |
| [bayesLife #10](https://github.com/PPgp/bayesLife/issues/10) | Gap model: the 1953 covariate year fails before 1953, can make equation 1 singular, differs between estimation and prediction | Covariate year 1953; an error if the data do not include it | `gap::GapOptions::ref_year` | ported |
| [bayesLife #11](https://github.com/PPgp/bayesLife/issues/11) | Gap model fails without female e0 above 75; equation 2's σ is NaN without female e0 above 83 | An error when equation 1 is singular; σ₂ NaN | `GapOptions::min_n_e0d75` and `GapOptions::eq2_sigma_fallback` (bayesLife's annual value 0.3429213) | ported |
| [bayesLife #12](https://github.com/PPgp/bayesLife/issues/12) | `run.e0.mcmc.extra`: every chain's added countries take their world parameters from chain 1 only | The same: every chain's added populations are sampled with world parameters drawn from chain 1 (`extra::sample_extra_chain`) | `extra::ExtraOptions::from_all_chains` | ported |
| [bayesLife #13](https://github.com/PPgp/bayesLife/issues/13), with a [comment](https://github.com/PPgp/bayesLife/issues/13#issuecomment-7411729320) | Parallel runs with the same seed pick the same socket port and fail. The comment: what the fix suggested in the issue (loading snowFT before `set.seed`) would change, and a version in bayesTFR's `bDem.performParallel()` that avoids its gaps | Not applicable: lifex runs chains in threads | none | not applicable |
| [bayesLife #14](https://github.com/PPgp/bayesLife/issues/14), with a [comment](https://github.com/PPgp/bayesLife/issues/14#issuecomment-7411716236) | The saved random-number state is never restored; `continue.e0.mcmc` and `run.e0.mcmc.extra` take no seed. The comment: the restore suggested in the issue would not be safe either (chain 1's saved end state is chain 2's starting state; parallel chains store the worker's generator; at the start of sampling it would rewind the generator over the starting values) | none | lifex's streams are seeded per chain and per country and can be checkpointed | design |
| [bayesLife #15](https://github.com/PPgp/bayesLife/issues/15) | `start.year` drops earlier data without a message; `output.dir`'s parent is not created; `replace.output` deletes the chains | `start.year` windows the data as bayesTFR does | none | ported (the windowing) |
| [bayesLife #16](https://github.com/PPgp/bayesLife/issues/16) | `loess.lookup` sorts the 1,551 break points at every call | The same intervals as `cut()`, found by binary search (identical results, tested on 5,107 values) | none | ported |
| [bayesLife #17](https://github.com/PPgp/bayesLife/issues/17) | Gap model fitted on data up to the 1950s–1970s widens without bound (for information) | The model as published | none | ported |
| [bayesLife #18](https://github.com/PPgp/bayesLife/issues/18) | `run.e0.mcmc`: from the second run in an R session, the starting values stay in the options and later runs reuse them whatever the seed | Not applicable: lifex keeps no options between runs; each run draws its starting values from its own seed (`mcmc::initial_state`), as a run in a new R process does. MDMx's driver starts each run in its own R process, so its runs are not affected | none | not applicable |
| [bayesLife #19](https://github.com/PPgp/bayesLife/issues/19) | `run.e0.mcmc.extra` with `my.e0.file`: every population of the file outside the estimation is sampled again, not only the countries asked for | The same union: the prediction-only populations already in the run are processed again with the appended ones (`extra::extra_indices`) | none | ported |
| [bayesLife #20](https://github.com/PPgp/bayesLife/issues/20) | `rnorm.trunc` and `rgamma.ltrunc`: when the tenth draw is the first inside the bounds, it is replaced by a bound | The same rule, each occurrence counted (`samplers::Events`; below) | none | ported |
| [bayesLife #21](https://github.com/PPgp/bayesLife/issues/21) | For information: the sum limits on the country Δ's change the prior of the world Δ's and λ's by a factor K^C | The same sampler; Geweke's test checks it against the joint distribution its conditionals define (below) | none | ported |
| [bayesTFR #15](https://github.com/PPgp/bayesTFR/issues/15) | Raftery–Lewis diagnostic fails when a parameter is constant in some chains, and on short chains | `raftery::e0_diagnose` (bayesTFR's `.do.diagnose` and `tfr.raftery.diag` over coda's `raftery.diag`) fails in the same cases with R's messages: `DiagnoseError::DifferentVariables` ("Different number of variables in each chain") and `DiagnoseError::Problem` ("Problem in e0.raftery.diag"); `DiagnoseError::mdmx_note` gives the note MDMx records | `RafteryOptions::fix_bayestfr_15`: the parameters constant in any chain are dropped from every chain and listed (`E0Diagnosis::constant`); short chains give `DiagnoseError::TooShort` with the minimum and the draws | ported |
| [bayesTFR #16](https://github.com/PPgp/bayesTFR/issues/16), with a [comment](https://github.com/PPgp/bayesTFR/issues/16#issuecomment-7411726829) | The saved random-number state is never restored. The comment: it is never updated either (each chain keeps the state `mcmc.ini()` gave it), so the restore suggested in the issue would make continued runs replay their first iterations' random numbers | See bayesLife #14 | | design |
| [bayesTFR #17](https://github.com/PPgp/bayesTFR/issues/17) | `run.tfr.mcmc` and `run.e0.mcmc` with `parallel = TRUE` and no seed: every run uses the same random-number streams | Not applicable: lifex always takes a seed and runs chains in threads, each with streams from the run's seed and the chain (`rng::stream`) | none | not applicable |
| [bayesTFR #18](https://github.com/PPgp/bayesTFR/issues/18) | `run.tfr.mcmc.extra`: every chain's added countries take their world parameters from chain 1 only | Not applicable: lifex has no TFR model; bayesLife's counterpart is #12 above | none | not applicable |
| [bayesTFR #19](https://github.com/PPgp/bayesTFR/issues/19) | `rnorm.trunc` and `rgamma.trunc` with two bounds: when the tenth draw is the first inside, the upper bound is returned | Not applicable: bayesTFR's functions of its phase III sampler, which bayesLife's e0 model does not call; bayesLife's own are #20 above | none | not applicable |
| [MortCast #6](https://github.com/PPgp/MortCast/issues/6) | Documentation: a_x's default averages over every input year; `mortcast()` meets the target e0 in its own life table | `mortcast::AxIndex::All` is MortCast's default; e0 is met to 0.01 years in MortCast's life table (`lifetable`: a0 by Andreev-Kingkade, a_x = 0.5, the open interval at the last age), documented on both | `AxIndex::Last` (MDMx's `ax.index = ncol(mx)`; `lifex mortcast --ax-index last`, the default of the command, which mirrors MDMx's script) | ported (documentation) |
| [MortCast #7](https://github.com/PPgp/MortCast/issues/7), with a [comment](https://github.com/PPgp/MortCast/issues/7#issuecomment-7411734770) | `mortcast()`: an unreachable target e0 gives schedules stuck at a ceiling with no warning. The comment adds the floor side, a missing target's uninformative error and the bisection's loop without a cap (below) | `UnreachableTarget::Ceiling`: the schedule at the bound of k (either bound), silently, after `LC`'s one retry; lifex's result also carries each year's k, e0 reached and status (`TargetStatus::AboveCeiling`, `BelowFloor`) | `UnreachableTarget::Report` (the shortfall per year and sex; `--unreachable report` writes `shortfall.csv`) and `UnreachableTarget::Error` | ported |
| [MortCast #8](https://github.com/PPgp/MortCast/issues/8) | `life.table()`: `abridged = TRUE` by default gives a wrong e0 for single-year rates | `lifetable::life_table` ports `life.table()` (both kinds, the `open.age` truncation) but has no default: the caller says whether the rates are abridged | none | ported (no default) |
| [MortCast #9](https://github.com/PPgp/MortCast/issues/9) | `leecarter.estimate()`: a zero or missing rate stops with an uninformative error | The same inputs are refused (any rate not finite and positive), with `MortcastError::Rate` naming the sex, age and period (`lifex mortcast`: the population and year); a b_x that is NaN for another reason (k_t zero in every period) stops as R does, with `BxUndefined` | none | ported |
| [MortCast #10](https://github.com/PPgp/MortCast/issues/10) | `life.table(abridged = TRUE)` with fewer than seven age groups: a_x of the last closed group uses an uninitialised variable (e0 is NaN) | Refused: `lifetable::life_table_abridged_into` needs at least seven age groups | none | ported (refused) |
| [snowFT #1](https://github.com/hanase/snowFT/issues/1), with a [comment](https://github.com/hanase/snowFT/issues/1#issuecomment-7411740073) | `performParallel()`: management files written to the working directory by default, and workers' warnings are lost. The comment: runs from the same folder resize each other's clusters | Not applicable: lifex does not use snowFT | none | not applicable |
| [snowFT #2](https://github.com/hanase/snowFT/issues/2) | `clusterApplyFT()`: a larger cluster size while every replicate is running stops the computation with "Error in received results" | Not applicable: lifex does not use snowFT | none | not applicable |

Behaviours found while porting that lifex reproduces and records:

* `rnorm.trunc` and `rgamma.ltrunc` test their counter after the loop, so when the tenth draw is
  the first inside the bounds R still replaces it by the bound (and warns). lifex keeps the rule
  and counts each occurrence (`samplers::Events`). Reported as bayesLife #20 (bayesTFR's
  two-bounded versions as bayesTFR #19).
* The world-level steps normalise the countries' truncated normals over their bounds only, while
  the country steps also keep D1 + D2 + D3 + D4 within [30, 86]; the prior that bayesLife's sampler
  actually uses for the world parameters is therefore the stated prior times K^C (see
  `docs/phase-1.md`, Geweke's test). Reported for information as bayesLife #21.
* hett 0.3-3's `dof.profile`, which bayesLife's gap model maximises with `nlm`, forms the n x n
  matrix `Z %*% crossprod(solve(crossprod(Z)), t(Z))` at every evaluation. With wpp2019's 11,900
  rows that is 1.1 GB per evaluation and 93 evaluations, about 26 s in all; with a constant scale
  model every entry of the product is the same sum, which lifex computes once (the same bits).
  This is hett's, not bayesLife's, and has not been reported.

## Further behaviours found while porting MortCast, coda and bayesTFR

lifex's own notes. The first four were reported on 4 December 2026, in the comment on MortCast #7
and as MortCast #10; the others have not been reported yet.

* MortCast #7 has a second side: a target e0 below the e0 of the highest-mortality schedule
  `.kranges()` allows is met just as silently, by the schedule at that bound. lifex reports both
  sides (`mortcast::TargetStatus::AboveCeiling` and `BelowFloor`). In the comment on #7.
* MortCast's `LCEoKtC` bisects on k with no limit on its iterations: if the interval can no longer
  be split while the schedule's e0 is still more than 0.01 years from the target, R's loop does not
  return. lifex stops with `MortcastError::BisectionStalled`. In the comment on #7.
* A target e0 that is NaN stops `mortcast()` (with the rotation) with a message about something
  else, "number of items to replace is not a multiple of replacement length" (checked with
  wpp2019's rates). In the comment on #7 (without the rotation, R refuses the NA in `.C()`).
* MortCast's abridged life table (`doLifeTable`) reads an uninitialised correction factor when it
  has fewer than seven age groups; lifex's `lifetable::life_table_abridged_into` refuses such
  tables. MortCast #10.
* bayesTFR's `tfr.raftery.diag` stops with "Problem in e0.raftery.diag" not only when the chains
  are shorter than the method's minimum but also when a block has a single non-constant
  parameter left (coda loses the name of a one-column matrix); MDMx's driver records both as "too
  few draws".
* coda's `raftery.diag` can run out of draws in its search for the thinning; R then stops inside
  `table()` with "all arguments must have the same length". lifex returns
  `raftery::RlError::Exhausted`.
* data.table's `fwrite`, which MDMx's R scripts use, writes 15 significant digits with its own
  rounding, which differs from `sprintf("%.15g")` in the last digit for some values (313 of 3,880
  in one test). Parity checks therefore compare R's results written with 17 digits
  (`bench/r_mortcast_17.R`), or read the very file R read.

## Behaviours found while porting bayesLife's settings (phase 1.1)

Not reported yet. lifex reproduces the first two; the third is a reading of the code that has not
been tested.

* `e0.mcmc.ini.extra` clamps the starting values of the populations that `run.e0.mcmc.extra`
  processes again to the options' bounds (`opts$Triangle.c$prior.low` and the like), and those of
  the appended populations to their own (`meta$country.bounds`). With `country.overwrites` a
  population processed again can therefore start outside its own bounds; its first update moves
  k and z inside, while its D's can stay outside theirs for some iterations, because the slice
  for a D is widened to include the current value. lifex does the same (`extra::initial_extra`),
  and the test `settings` replays R's draws in such a case.
* `.do.country.specific.ini` calls `warnings()`, which prints the last warnings, where it means
  `warning()`: a column of `country.overwrites` that is not a bound, or a country that is not in
  the run, is ignored without a message. lifex ignores rows of other countries too, but
  `options::CountryOverwrite::from_r_columns` refuses a column that is not a bound.
* **A reading of the code, not tested.** `e0.mcmc.meta.ini.extra`, with supplemental data (WPP
  2022 and later), appears to index the appended populations by their position among all the
  populations it processes
  (`seq(meta$nr.countries + 1, new.meta$nr.countries)[suppl.is.new]` and
  `index.from.all.countries[meta$nr.countries + suppl.is.new]`), which would be off by the number
  of populations processed again that come before them in the file, and could drop or misplace
  their supplemental gains. Not tested: it needs `wpp2022` or `wpp2024`. lifex's own preparation
  refuses supplemental data with added populations (`data::DataError::SupplementalWithExtra`);
  through lifexR, bayesLife's own code prepares them, so lifexR would reproduce whatever it does.

## Behaviours found while packaging the program (phase 1.2)

Not reported yet. lifex reproduces the second; the first it avoids by not offering the argument.

* `run.e0.mcmc.extra(iter = ...)`: `e0.mcmc.sampling.extra` sets `niter <- mcmc$iter` and uses the
  number of stored draws (`mcmc$length`) only when `iter` is `NULL`, so a given `iter` is not the
  number of iterations: each chain runs its own total number of iterations and stores a draw at
  each.  Checked in R (bayesLife 5.3-1, the synthetic file, one chain of 50 iterations with thin
  5): with `iter = 3` the added population's trace has 50 rows and the world's 11, so the two no
  longer line up.  `lifex extra` has no `iter` and always does what bayesLife does with `NULL`.
* `run.e0.mcmc.extra(thin = ...)`: with `thin` above the chains' own, the posterior draws are
  `unique(round(seq(thin, total.iter, by = thin / mcthin)))`, which starts at `thin` rather than
  at the first draw, and a `thin` above the number of stored draws after burn-in stops in
  `seq()` ("wrong sign in 'by' argument").  lifex does the same
  (`extra_cmd::posterior_index`, tested against R on 48 cases, `fixtures/cli_post_idx.csv`).

A note on R's arithmetic, not a problem: on Apple Silicon R's `sd()` (through `cov.c`) fuses each
squared deviation into its running sum, so `e0.predict`'s standard deviations need the same fused
multiply-add to agree to the last bit (`predict::sd_r`); its means and quantiles involve no
products to fuse.

## Behaviours found while building lifexR (phase 3)

Not reported yet. lifexR reproduces each, because bayesLife's own R code runs them; the first was
lifex's own difference from R, now reproduced.

* **A trajectory below 0 in the year before its last.** When a female trajectory falls below e0
  0 at the second-to-last projected year, R's `generate.e0.trajectory` gives NaN for the last
  year with the warning "NAs produced" (the spread look-up returns NA and `rnorm` NaN, drawing no
  random number; no later step calls the compiled `g.dl6`, which is what stops R otherwise), and
  `e0.predict` goes on, its quantiles, means and standard deviations ignoring the NaN
  (`na.rm = TRUE`); `e0.jmale.predict` then stops at that population ("missing value where
  TRUE/FALSE needed", in its `if (ftraj[time] <= maxe0)`).  lifex stopped the prediction with an
  error.  **Reproduced since 5 December 2026** (lifex's rule: faithful by default): lifex and
  lifexR leave the NaN, warn and go on, and the male projection stops where bayesLife's does;
  the old error is the fix `stop_negative_e0`.  Checked against R with R's generator
  (`fixtures/make_fixtures_negative.R`; `docs/fidelity.md`, section 2).
* bayesLife 5.3-1 **cannot merge a user's e0 file with WPP's data in an annual run**: bayesTFR's
  `get.observed.time.matrix.and.regions` stops with "missing value where TRUE/FALSE needed" for
  the five-year template, a file of `last.observed` only, or an annual file (in `run.e0.mcmc`,
  `run.e0.mcmc.extra` and, for a male file, `e0.predict.extra`).  Annual runs from user files
  alone (`use.wpp.data = FALSE`) work.
* `compute.residuals` fails on an annual run with missing e0 (`g.dl6` called on NA), for example
  a run with aggregates added by `run.e0.mcmc.extra`.
* bayesTFR's `store.traj.ascii` (behind `convert.e0.trajectories` and `save.as.ascii`) grows its
  table with `rbind` in a loop: with `e0.jmale.predict`'s default `save.as.ascii = 1000` it takes
  87 % of the male projection's time on wpp2019 annual (134 s of 153 s with lifexR; the same in
  bayesLife).  Like bayesLife #16, a speed-up that would help bayesLife's users directly.

## Behaviours found while making the fidelity change (5 December 2026)

Not reported yet.

* **`.do.jmale.predict` stops when it imputes more male years than the prediction projects.**
  The male years between a population's last male observation and the present year are imputed
  by `predict.one.trajectory(G1, e0f.data[imp.index, icountry], determ = TRUE)`, which multiplies
  each year's gap by `W[time]`; `W <- rep(1, e0.pred$nr.projections)` (the adjustment factors'
  weights) has one value per projected year, so when more years are imputed than projected the
  extra weights are NA, the present year's male e0 is NA, and the projection stops in equation
  1's `while` ("missing value where TRUE/FALSE needed").  Found in R (bayesLife 5.3-1) on the
  synthetic file of `fixtures/make_fixtures_negative.R` predicted two years ahead, with male data
  ending three years before the present year for population 90002 (the fixture now gives male
  data to the present year, to reach the case it is about).  It needs a projection shorter than
  the gap between the male data and the present year, which MDMx's runs never have.  lifex
  imputed those years without the weights and went on; lifexR ran bayesLife's own imputation but
  then passed the NA gap to lifex, whose comparisons with NaN are false rather than errors, so it
  wrote NaN male trajectories for that population and went on.  **Reproduced since 5 December
  2026** (lifex's rule: faithful by default): lifex stops at that population
  (`gap::GapError::ImputedBeyondProjection`, with R's message), and lifexR lets bayesLife's own
  first step of the first trajectory raise R's error, message and call.  The old imputation is
  the fix `impute_male_beyond_projection` (weight 1 for every year filled, in lifex and lifexR).
  Checked against R with `fixtures/make_fixtures_male_imputation.R` (synthetic data;
  `docs/fidelity.md`, section 2).
