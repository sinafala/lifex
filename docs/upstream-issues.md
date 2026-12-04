# The issues reported to bayesLife, bayesTFR and MortCast, and what lifex does

MDMx reported these issues to the packages' maintainers. By default lifex reproduces the
packages as published (bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0), so that the faithful mode
stays the reference for parity with R. Where MDMx fixed or worked around an issue, lifex offers the
fix as a named option. Neither changes anything else.

| Issue | What it is | lifex by default (as R) | lifex's option (MDMx's fix) | Status in lifex |
|---|---|---|---|---|
| [bayesLife #8](https://github.com/PPgp/bayesLife/issues/8) | Annual model: λ_k is (almost) never updated with many countries; world k nearly stops | The same independence Metropolis–Hastings step (`mcmc::step_lambda_k`); the replay reproduces R's stuck stretches draw for draw | none yet (a slice step for k and λ_k is planned as a separate, clearly named sampler) | ported |
| [bayesLife #9](https://github.com/PPgp/bayesLife/issues/9) | e0 trajectories that fall below 0 end the whole prediction | No lower bound; a trajectory that leaves the spread table stops the prediction with an error | `projection::LowerBound` (MDMx's BL-16: redraw below the bound, up to `max_tries`, then the bound) | ported |
| [bayesLife #10](https://github.com/PPgp/bayesLife/issues/10) | Gap model: the 1953 covariate year fails before 1953, can make equation 1 singular, differs between estimation and prediction | Covariate year 1953; an error if the data do not include it | `gap::GapOptions::ref_year` (MDMx's BL-5) | ported |
| [bayesLife #11](https://github.com/PPgp/bayesLife/issues/11) | Gap model fails without female e0 above 75; equation 2's σ is NaN without female e0 above 83 | An error when equation 1 is singular; σ₂ NaN | `GapOptions::min_n_e0d75` (MDMx's BL-6) and `GapOptions::eq2_sigma_fallback` (bayesLife's annual value 0.3429213) | ported |
| [bayesLife #12](https://github.com/PPgp/bayesLife/issues/12) | `run.e0.mcmc.extra`: every chain's added countries take their world parameters from chain 1 only | The same: every chain's added populations are sampled with world parameters drawn from chain 1 (`extra::sample_extra_chain`) | `extra::ExtraOptions::from_all_chains` | ported |
| [bayesLife #13](https://github.com/PPgp/bayesLife/issues/13) | Parallel runs with the same seed pick the same socket port and fail | Not applicable: lifex runs chains in threads | none | not applicable |
| [bayesLife #14](https://github.com/PPgp/bayesLife/issues/14) | The saved random-number state is never restored; `continue.e0.mcmc` and `run.e0.mcmc.extra` take no seed | none | lifex's streams are seeded per chain and per country and can be checkpointed | design |
| [bayesLife #15](https://github.com/PPgp/bayesLife/issues/15) | `start.year` drops earlier data without a message; `output.dir`'s parent is not created; `replace.output` deletes the chains | `start.year` windows the data as bayesTFR does | none | ported (the windowing) |
| [bayesLife #16](https://github.com/PPgp/bayesLife/issues/16) | `loess.lookup` sorts the 1,551 break points at every call | The same intervals as `cut()`, found by binary search (identical results, tested on 5,107 values) | none | ported |
| [bayesLife #17](https://github.com/PPgp/bayesLife/issues/17) | Gap model fitted on data up to the 1950s–1970s widens without bound (for information) | The model as published | none | ported |
| [bayesTFR #15](https://github.com/PPgp/bayesTFR/issues/15) | Raftery–Lewis diagnostic fails when a parameter is constant in some chains, and on short chains | `raftery::e0_diagnose` (bayesTFR's `.do.diagnose` and `tfr.raftery.diag` over coda's `raftery.diag`) fails in the same cases with R's messages: `DiagnoseError::DifferentVariables` ("Different number of variables in each chain") and `DiagnoseError::Problem` ("Problem in e0.raftery.diag"); `DiagnoseError::mdmx_note` gives the note MDMx records | `RafteryOptions::fix_bayestfr_15`: the parameters constant in any chain are dropped from every chain and listed (`E0Diagnosis::constant`); short chains give `DiagnoseError::TooShort` with the minimum and the draws | ported |
| [bayesTFR #16](https://github.com/PPgp/bayesTFR/issues/16) | The saved random-number state is never restored | See bayesLife #14 | | design |
| [MortCast #6](https://github.com/PPgp/MortCast/issues/6) | Documentation: a_x's default averages over every input year; `mortcast()` meets the target e0 in its own life table | `mortcast::AxIndex::All` is MortCast's default; e0 is met to 0.01 years in MortCast's life table (`lifetable`: a0 by Andreev-Kingkade, a_x = 0.5, the open interval at the last age), documented on both | `AxIndex::Last` (MDMx's `ax.index = ncol(mx)`; `lifex mortcast --ax-index last`, the default of the command, which mirrors MDMx's script) | ported (documentation) |
| [MortCast #7](https://github.com/PPgp/MortCast/issues/7) | `mortcast()`: an unreachable target e0 gives schedules stuck at a ceiling with no warning | `UnreachableTarget::Ceiling`: the schedule at the bound of k, silently, after `LC`'s one retry; lifex's result also carries each year's k, e0 reached and status | `UnreachableTarget::Report` (the shortfall per year and sex; `--unreachable report` writes `shortfall.csv`) and `UnreachableTarget::Error` (MDMx's BL-22) | ported |
| [MortCast #8](https://github.com/PPgp/MortCast/issues/8) | `life.table()`: `abridged = TRUE` by default gives a wrong e0 for single-year rates | `lifetable::life_table` ports `life.table()` (both kinds, the `open.age` truncation) but has no default: the caller says whether the rates are abridged | — | ported (no default) |
| [MortCast #9](https://github.com/PPgp/MortCast/issues/9) | `leecarter.estimate()`: a zero or missing rate stops with an uninformative error | The same inputs are refused (any rate not finite and positive), with `MortcastError::Rate` naming the sex, age and period (`lifex mortcast`: the population and year); a b_x that is NaN for another reason (k_t zero in every period) stops as R does, with `BxUndefined` | — | ported |

Two further behaviours of bayesLife that lifex reproduces and records, found while porting:

* `rnorm.trunc` and `rgamma.ltrunc` test their counter after the loop, so when the tenth draw is
  the first inside the bounds R still replaces it by the bound (and warns). lifex keeps the rule
  and counts each occurrence (`samplers::Events`).
* The world-level steps normalise the countries' truncated normals over their bounds only, while
  the country steps also keep D1 + D2 + D3 + D4 within [30, 86]; the prior that bayesLife's sampler
  actually uses for the world parameters is therefore the stated prior times K^C (see
  `docs/phase-1.md`, Geweke's test).
* hett 0.3-3's `dof.profile`, which bayesLife's gap model maximises with `nlm`, forms the n x n
  matrix `Z %*% crossprod(solve(crossprod(Z)), t(Z))` at every evaluation. With wpp2019's 11,900
  rows that is 1.1 GB per evaluation and 93 evaluations, about 26 s in all; with a constant scale
  model every entry of the product is the same sum, which lifex computes once (the same bits).
  This is hett's, not bayesLife's, and has not been reported.
