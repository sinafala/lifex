# Where to resume (6 December 2026)

Everything is committed on `main` and pushed to `sinafala/lifex` (public since 23 December 2026, Sam). The parity testing is finished:
`docs/parity-report.md` section 9 gives the evaluation's scores from lifex's forecasts and the stop rule's verdict.
**Verdict: lifex passes.** Nothing in its forecasts or scores differs from R by more than R differs from itself
without a match in R's own runs; three findings beyond a single R rerun are each matched (section 9.6).

Nothing runs for lifex on the M1 or the M4. R's last rerun (seed + 4 of US `full-1990`, four loops) finished
after the verdict was written and is in section 9.4's table; it confirms the verdict.

## lifexR on Windows: lifexR 0.1.2 (7 December 2026)

For Patrick Gerland, who works on Windows (Sam). **Released as "lifexR 0.1.2"** (tag `lifexR-v0.1.2`,
not marked latest; the program is unchanged, its archives in lifex 0.1.1): binary packages for macOS
on Apple Silicon and Windows x86_64, each for R 4.5 and R 4.6 (`lifexR_0.1.2-<R version>.tgz` and
`.zip`), the source package and `SHA256SUMS`.

* **How:** `r/lifexR/src/Makevars.win` builds the crate for `x86_64-pc-windows-gnu`, which Rtools
  links (an empty `libgcc_eh` as extendr's template has; Rust's standard library needs
  `-lsynchronization` and `-ldbghelp`). `lifexR.yml` now builds the source package once on Linux
  (`build-source.sh` runs there: `perl -pi` in place of BSD `sed -i ''`), then checks and packages it
  on macOS and Windows; by hand, R version and systems are inputs, and runs of different versions do
  not cancel each other.
* **On the tag (run 47884492622):** macOS R 4.5.3 and 4.6.2, 2,828 tests passed each; Windows R 4.5.3
  and 4.6.2, 783 passed each (5 skipped: the same-seed tests, Apple Silicon only), the binary
  installed in a new library and run three times.
* **What differs on Windows** (lifexR's README): R there rounds without the fused multiply-adds lifex
  reproduces from R on Apple Silicon, so the gap model's estimates agree with bayesLife's to about
  7e-7 relatively (the test's tolerance off Apple Silicon is 1e-5) and `rng = "R"` does not reproduce
  bayesLife file for file.
* **Found on the way:** R on Windows takes a binary package's name from the file's name less a final
  `_` and version (utils' `sub("_[0-9.-]+$", "")`), hence the names `lifexR_<version>-<R version>`;
  a multi-line `Rscript -e` does not reach R whole on Windows (in one run it crashed R before any
  output), so the workflow's R steps are script files; `.libPaths()` drops a path written with
  backslashes.
* **CI minutes:** about 690 billed for this work (ten Windows rounds by hand while developing, then
  the tag: the macOS jobs about 190).
* **Next:** Sam invites Patrick and sends the email (drafted in the session).

## Phase 4, "For Hana" (6 December 2026): released as 0.1.1, waiting for Sam's review

Sam: assume Hana has an Apple-silicon Mac and current R (4.6.2); he invites her to the repository
himself, after his review. **lifex 0.1.1 is published** (the latest release; collaborators only):
the program's four archives, lifexR's binary packages for R 4.5 and R 4.6 on Apple Silicon
(`lifexR_0.1.1_R-4.x_arm64.tgz`), its source package, and `SHA256SUMS` for all seven. No computed
result changed from 0.1.0.

* **lifexR under R 4.6.2:** `lifexR.yml` checks lifexR under R 4.5.3 and R's release on a tag (by
  hand, the `r_version` given), builds `lifexR_<v>_R-<x.y>_arm64.tgz`, installs it in a new library,
  runs it, and keeps the packages as artifacts; they are added to the release by hand (`gh release
  upload`, with their lines appended to `SHA256SUMS`). On the v0.1.1 tag (run 47715019973): both
  versions 2,828 tests passed, 0 failed, 1 NOTE (the `:::` calls). The source package on the
  release is the R 4.5.3 job's.
* **The independent read as a bayesLife user** (on v0.1.0): 2 blockers, 7 major findings and points
  on how bayesLife is described, all acted on in 0.1.1 (`35bb499`; CHANGELOG 0.1.1). Not acted on,
  for Sam: bayesLife's gap-fit warnings are documented, not reproduced; whether to report the
  behaviours of `docs/upstream-issues.md` marked "not reported yet".
* **The performance report** (`docs/performance.md`, `docs/performance/`): the M4, wpp2019 at
  bayesLife's default length. Same seed: lifexR with `rng = "R"` is bayesLife's run file for file
  (2,192 text files, 955 MB, and 367 `.rda` objects). Seeds: nine runs of bayesLife (six made with
  `rng = "R"`), nine of lifexR, five of the program; the labels' permutation test cannot tell them
  apart (lifexR 1.0006, p 0.39; program 1.005, p 0.21); lifexR's median lower by up to 0.006 years at
  51-80 years ahead for men (2.2 SE; the program's -0.0002), read as chance. Times: the whole run 5.9
  hours with bayesLife on one core, 15.0 minutes with lifexR (24x), 13.2 with the program (27x); on
  three cores 2.3 hours, 7.4 and 4.7 minutes. A second independent check of the report's numbers
  found seven errors and some overstatements, all fixed (`683ab75`), and proposed the permutation
  test and the run-level standard errors now in `bench/perf_summarise.R`.
* **The one-page overview** for Hana and other bayesLife users: `docs/overview.md`.
* **CI minutes, 6 December:** about 90 billed for the R 4.6 check by hand, 15 for CI on `main` and
  367 for the v0.1.1 tag (Release 177, of which the Intel Mac 130; lifexR 190).
* **On the M4:** `~/Data/lifex-perf-20261206` (35 GB of run folders, summarised in the report) was
  deleted on 7 December (Sam); `docs/performance/` keeps the summaries and the scripts that remake it.
* **Next:** Sam sent Hana and Patrick the emails and invited them (7 December); we wait for their
  replies. Then phase 2 (MDMx on lifex).
* **Patrick on Windows (9 December):** the 0.1.1 zip's `lifex check` and `lifex run` on the wpp2019
  example worked on his machine (57 s); every number printed equals the released macOS binary's run
  (Raftery-Lewis 79,116; the gap model's sigma 0.0728001292823674). The Windows paths print with
  the `\\?\` prefix of `fs::canonicalize` (`crates/cli/src/config.rs`, `runfolder.rs`): cosmetic,
  to fix in the next release. Also for then: `lifex check ... | head` panics on the closed pipe
  ("failed printing to stdout: Broken pipe"); exit quietly instead, as Unix tools do.
* **Branches:** every merged branch on GitHub deleted on 7 December (Sam); only `main` is left.

## Done

* Every deterministic piece of bayesLife 5.3-1, its gap model, MortCast 2.8-0's `mortcast()` and the
  Raftery-Lewis check is exact (sections 3 and 5); the sampler is R's (section 4).
* The forecasts from R's chains are exact on all 48 HMD, 6 US and 11 distinct WPP runs (section 5).
* lifex alone against R and against R's reruns, forecast by forecast: 48 HMD, 6 US and 3 WPP runs; R's
  reruns of 8 HMD jobs (twice), all 6 US runs and WPP `full-2010` (section 6).
* The evaluation's scores (section 9): `bench/ch12_scores.py` runs each MDMx book's chapter 12 read only with
  lifex's forecasts, or R's reruns', in place of R's; it reproduces every published number of the three
  chapters from R's forecasts; `bench/ch12_compare.py` and `bench/ch12_verdict.py` summarise. Outputs in
  `MDMx/work/lifex/scores/` (its `README.md`).

## Next

* **Branch `lifexr-exact-continuation` (6 December 2026), to review and merge:** a lifexR run
  continued in steps with lifex's streams now stores the draws of one run without a stop (section
  "lifexR's exact continuation, 2026-12-06" below). Checked locally only (no CI minutes left this
  month).
* **Phases 1 and 3 are merged into `main` and pushed (5 December 2026).** Merge commits `98e793b` (branch
  `phase-1-cli`: the program's commands, TOML settings, run folder, fixes and `lifex check`; the guide, formats,
  fidelity notes and changelog; `examples/wpp2019/`; version 0.1.0 and the release workflow) and `063d3bf`
  (branch `phase-3-lifexr`: lifexR, `r/lifexR/`, record `docs/phase-3.md`). One conflict, both branches'
  sections appended to `docs/upstream-issues.md` (both kept); lifexR's `Cargo.lock` updated to lifex-core 0.1.0,
  the workspace's version after phase 1.4 (lifexR builds with `--locked`). Then `0b9db77` (the fidelity change
  below) and `7c246b9` (authors, roles and citation: `CITATION.cff`, `NOTICE`, the README sections, lifexR's
  ORCID, a test that they agree). On `main` at `7c246b9`: CI green on macOS, Linux and Windows (run 47585169161); lifexR's workflow green
  (run 47585169150: `R CMD check` 1 NOTE, the `:::` calls as before; tests 2,226 passed, 0 failed, 1 skipped).
  Locally the same: `cargo test --workspace` 114 passed (the Geweke report, ignored by default, run too), clippy
  and fmt clean, the wpp2019 example runs, lifexR's `R CMD check` from an offline source build 1 NOTE with the
  same test counts.
  **No tag and no release** (Sam's gate). The branches stay on GitHub; their worktrees (`../lifex-cli`,
  `../lifexR`) were removed after the push.
* **The fidelity change (`0b9db77`, Sam's rule: faithful by default, fixes as named options).** A female
  trajectory that falls below e0 0 in the year before its last is NaN in its last year, as in bayesLife: lifex
  and lifexR warn "NAs produced" (lifexR with R's own call), count the years (`nan_trajectory_years` in the
  manifest), write `NA` and leave them out of the summaries (`na.rm = TRUE`), and the male projection stops at
  that population, as bayesLife's does ("missing value where TRUE/FALSE needed"). The old error is the fix
  `stop_negative_e0` (CLI `--fix`, `[fixes]`, `lifexR.options(fixes = ...)`), off by default. Proved against R
  4.5.3 + bayesLife 5.3-1 (private library) with `fixtures/make_fixtures_negative.R` (synthetic data): R's
  generator in 60 streams (488 values, 19 NaN last years, 45 streams stopped where R stops) and an
  `e0.predict` with 17 NaN years (1,050 trajectory values, 378 reconstructed values and 399 summaries
  bit-identical; the male projection stops at the same population after the same two); lifexR with
  `rng = "R"` gives bayesLife's trajectories, summaries, warnings and error, `identical()`. No other number
  moved: every earlier test passes, and the wpp2019 example writes the same files byte for byte (run times
  apart). Records: `docs/fidelity.md` section 2, `CHANGELOG.md`, `docs/upstream-issues.md`.
* **Merged into `main` and pushed (5 December 2026, `c508916`):** branch `faithful-male-stop-credits`
  (`e9a729b` the male stop, `d6c101b` the credits), below. On `main` at `c508916`: CI green on macOS,
  Linux and Windows (run 47590432521); lifexR's workflow green (run 47590432503: `R CMD check` 1 NOTE,
  the `:::` calls as before; tests 2,244 passed, 0 failed, 1 skipped). Locally the same: `cargo test
  --workspace` 126 passed, 1 ignored (116 before), clippy and fmt clean; lifexR's `R CMD check` from an
  offline source build 1 NOTE, the same test counts. The development library's lifexR is reinstalled
  from `c508916`. The testing scratch (a worktree of `main` and its build, the two wpp2019 and male
  runs compared, the source builds, R's, bayesLife's and the other packages' tarballs and sources) is
  deleted; the branch stays on GitHub.
* **The male stop, faithful by default (5 December 2026, branch `faithful-male-stop-credits`).**
  bayesLife's `.do.jmale.predict` stops at a population whose male e0 ends more years before the
  present year than the prediction projects (its weights `W` are NA beyond the projection's
  length). lifex now stops there too (`GapError::ImputedBeyondProjection`, R's message in its own),
  and lifexR lets bayesLife's own first step of the first trajectory raise R's error, message and
  call. The old behaviour is the fix `impute_male_beyond_projection` (CLI `--fix`, `[fixes]`,
  `lifexR.options(fixes = ...)`), off by default; in lifexR it fills every year as lifex does
  (lifexR's old NaN trajectories are gone). Proved against R 4.5.3 + bayesLife 5.3-1 with
  `fixtures/make_fixtures_male_imputation.R` (synthetic data): the stop at 90002 after 90001, and
  with the fix 900 male trajectory values bit-identical to bayesLife's with its weights extended
  to every year it fills; lifexR `identical()` to bayesLife with `rng = "R"`, the error's call and
  R's generator after it included. With the fix, the CLI writes the same files as before, byte for
  byte; the wpp2019 example is byte-identical (run times apart).
* **Credits (5 December 2026, the same branch).** `NOTICE`, `CITATION.cff` (`references`), both
  READMEs, lifexR's `DESCRIPTION` (`cph` persons) and its new `inst/COPYRIGHTS` now credit every
  source lifex ports: bayesLife, bayesTFR, MortCast, hett, coda, R 4.5.3 (the R Core Team and the
  others its files' copyright lines name) and the reference BLAS routines R ships, whose licence
  (LAPACK's modified BSD licence) `NOTICE` and `COPYRIGHTS` reproduce. `crates/cli/tests/metadata.rs`
  checks that they agree.
* **Merged into `main` and pushed (5 December 2026, `0a7f5f7`):** branch `female-nan-call-roles`,
  three small fixes. (1) `32f5300`, faithful by default: at a NaN female year lifexR's male
  projection now raises bayesLife's own error, message and call (`if (ftraj[time] <= maxe0)
  ...`, from bayesLife's `predict.one.trajectory`), with R's generator where bayesLife leaves it
  (`lx_male_trajectories` stops where bayesLife stops and returns the year and trajectory);
  `test-negative.R` compares the condition objects and R's generator after the stop, and failed
  on both before the change (the call, and `.Random.seed` at position 43 against bayesLife's 89).
  (2) `7646669`: Sam is lifexR's author, maintainer and copyright holder (`role = c("aut", "cre",
  "cph")`; lifexR's README and vignette too), checked by `crates/cli/tests/metadata.rs` (the
  `person()` and the row of both READMEs). (3) `8dd68c1`: the negative run-folder test removes
  its temporary folder; no `lifex-test-*` folder was left in TMPDIR to delete. No estimate moved:
  lifex's source is unchanged but for two test files; a lifexR run on wpp2019 (two chains, the
  extra step, predictions with the male projection) gives the same 296,478 summary values in
  both random modes before and after, and 2,030 of its 2,033 files byte for byte (the other three
  differ only in the run folder's path and a stored function's environment). On `main` at
  `0a7f5f7`: CI green on macOS, Linux and Windows (run 47593900355); lifexR's workflow green (run
  47593900449: `R CMD check` 1 NOTE, the `:::` calls; tests 2,246 passed, 0 failed, 1 skipped).
  Locally the same: `cargo test --workspace` 126 passed, 1 ignored, clippy and fmt clean (lifexR's
  crate too); lifexR's `R CMD check` from an offline source build 1 NOTE, the same test counts.
* **For Sam:**
  * **Done (Sam, 2026-12-06: yes).** lifexR's continuation with lifex's streams started a new stream
    (seeded from R's generator), so a lifexR run continued in steps was not the draws of one run
    without a stop. It now keeps each chain's stream positions with the run, beside bayesLife's
    objects, and is exact (section "lifexR's exact continuation, 2026-12-06" below).
  * **Decided (Sam, 2026-12-06): keep exit status 1.** `lifex diagnose` exits with status 1 when
    Raftery-Lewis cannot be computed (the independent check's m3), matching bayesLife's
    `e0.diagnose`, which stops with an error. No code change.
  * lifexR's source package also ships its 47 crates.io dependencies, vendored (MIT or Apache-2.0
    for most; one Zlib, one with Unicode-3.0, all compatible with GPL-3); CRAN would want their
    authors and licences listed (for example in `inst/AUTHORS`) before a submission.
* **What is next, in order:**
  1. The independent check of phase 1 is done (below, "Independent check, 2026-12-05"). The release
     rehearsal's archives (run 47573371575, built from `443ec40`) predate the merges of 5 December; a new
     rehearsal (since 6 December started by hand: Actions, Release, "Run workflow") would give current
     archives.
  2. **Done 6 December 2026 (Sam's word):** tag `v0.1.0` on `00aadf7` (the changelog dated). Release run
     47657841015 made the draft release `lifex 0.1.0` with the four archives and `SHA256SUMS`; lifexR's
     check 47657840904 and CI 47657838422 green; about 233 billed minutes in all. The draft is
     published by hand.
  3. Phase 2, MDMx on lifex (in MDMx; `docs/plan-packaging.md` section 4.7).
  4. Phase 4, for Hana (the performance report, the packages, the one-page note).
* The development library is `~/Library/R/lifexR-dev/4.5` (R 4.5.3; bayesLife 5.3-1, bayesTFR 7.4-5, wpp2019
  1.1-1 from CRAN's tarballs, and lifexR, reinstalled from `main` at `abc4fbf` on 6 December; `main` at `a59594c` pushed the same day, CI
  run 47656564351 green on Linux and Windows, the first under the new triggers); build lifexR with
  `bash r/lifexR/tools/build-source.sh <out> --binary`. R fixtures: `fixtures/make_fixtures_*.R`, run with
  `R_LIBS` set to that library.
* Not yet shown (section 10): lifex's own runs of the other eight distinct WPP runs; the WPP book's HIV batch and
  the US book's national runs end to end.
* If MDMx's US book is ever rendered with lifex (or a second run of R), its recorded look readings change in their
  last digit (section 9.5).

## lifexR's exact continuation, 2026-12-06

Sam's word on the first "For Sam" item (2026-12-06: yes). Branch `lifexr-exact-continuation`, from
`195c788`; not merged (the main session merges after review) and not pushed: the month's GitHub
Actions minutes are used up, so every check ran locally (below).

* **What changed.** With lifex's streams (lifexR's default), `continue.e0.mcmc` now goes on with each
  chain's streams where they stood, so a run continued in steps stores the draws of one run without a
  stop, for every chain. At the end of each chain, after bayesLife has stored the last draw, lifexR
  writes the chain's entry in `lifexR-streams.json`, at the top of the run folder beside `lifexR.json`:
  its iteration, seed (decimal), world parameters (the 16 hexadecimal digits of each double's bits),
  country codes, and the ChaCha20 word positions of the world stream and of each country's (decimal
  strings, as `state.json` has them). The file is written whole to a temporary file and renamed. A
  continuation uses an entry only if it is the chain's: the iteration is bayesLife's stored
  `finished.iter`, the countries are the same, and the world parameters equal the stored chain's, bit
  for bit. The chain then also keeps its stored `rng.state` (R's generator where its streams were
  seeded), as one run does, so the chains' objects are the same too.
* **Fallback.** Without a matching entry the chain starts new streams seeded from R's generator,
  exactly as before: a run that bayesLife made or advanced, an older lifexR's run, a step with
  `rng = "R"`, a call stopped part way (its entry is of an earlier iteration, so it can never claim a
  later position than the stored draws), populations added by `run.e0.mcmc.extra`. Decided: no
  message, as bayesLife prints nothing there; `lifexR.json` records each chain's `"streams"`
  (`"new"` or `"continued"`) and, when an entry did not match, `"streams.why"`. With `rng = "R"`
  nothing is written or read, so the replay tests are unchanged. bayesLife's files do not change, and
  bayesLife alone still reads and continues the run.
* **Also changes:** an `iter = "auto"` run, whose later loops are bayesLife's own continuations through
  lifexR's sampler, now goes on with the streams too, so its draws differ from those of lifexR before
  (both are valid runs).
* **lifex-core.** The stream positions are now the core's: `StreamPositions` (with its exact decimal
  form), `ChainRng::positions` and `set_positions`, `ChainRunner::resume_at` and `positions`, and
  `PositionsError`. `lifex continue` uses them for `state.json` (format unchanged); lifexR's crate has
  `lx_streams_save` and `lx_streams_find`, and `lx_chain_new` takes the positions.
* **Tests.** lifexR's new `tests/testthat/test-continuation.R` (wpp2019, 2 chains, thin 3, each step
  in its own R process, `set.seed()` before each continuation): 30 iterations in one run against
  12 + 9 + 9 (the second step in the run's session, the third in another, on 3 threads) and against
  12, then chain 2 alone and chain 1 alone 18 more each (`chain.ids`, each in its own session). Every
  file of the three folders is the same: 1,094 trace files byte for byte (11 draws of 1,093 values
  per chain, 13,116 of them made by the continuations), both chains' `bayesLife.mcmc.rda` and the meta
  as objects, and `lifexR-streams.json` byte for byte. The matching itself (another iteration, chain,
  set of countries, world parameter in its last bits, a missing or broken file) and the fallbacks (no
  state; a state that bayesLife's own continuation made stale, which then gives exactly the
  continuation without a state; a step with `rng = "R"`, which leaves the file as it was) are tested
  too. Without the fix the new test fails (13 failures and 2 errors with `main`'s lifexR: trace files
  after iteration 12 differ, no state file). lifex-core: `stream_positions_round_trip_through_their_decimal_form`,
  `streams_set_to_their_positions_draw_what_they_would_have_drawn` and
  `a_chain_resumed_at_its_stream_positions_is_one_run_without_a_stop` (1 and several threads).
* **Checked against `main`'s lifexR** (the development library's, from `cf0a7bb`), by hand: a run
  without a stop writes the same files (1,097, all but `lifexR.json` and the new file), and a
  continuation without a state is the old continuation, draw for draw (1,096 chain files the same).
* **Test helpers.** `load_rda` (now in `helper-lifexR.R`) replaces the run folder's path as given as
  well as normalised: bayesLife keeps the path given, and macOS's temporary folders sit under a link
  (`/var` to `/private/var`). The new test compares the chains' components by name: bayesLife's sampler
  (and lifexR's) stores `as.list()` of an environment, which reverses their order at each call, so a
  chain stored after two calls has them in the opposite order to one stored after one or three.
* **Checks (local; no CI).** `cargo test --workspace` 134 passed, 0 failed, 1 ignored (131 before);
  clippy (`-D warnings`) and fmt clean, lifexR's crate too (its clippy as CI runs it, `--release`).
  lifexR's `R CMD check --no-manual` from an offline source build (`tools/build-source.sh`, a fresh
  `CARGO_HOME`, `NOT_CRAN=true`): 1 NOTE, the `:::` calls as before; tests 2,828 passed, 0 failed, 1
  skipped (2,795 before, plus the new test's 33), the replay tests among them; the 5 warnings are
  bayesLife's own, in `test-api.R` (hett's "NaNs produced" and "iter is smaller than thin").
  The development library's lifexR was not reinstalled (it is still `cf0a7bb`'s): the branch's was
  installed into a temporary library for the tests, deleted afterwards.

## Independent check, 2026-12-05

A fresh agent ran `docs/brief-independent-check.md` on `c38ff1e`: no blocker, two major and ten minor
findings, all resolved on branch `independent-check` (`d00cb5f` M2, `846c5e8` the program, `cf0a7bb` the
documents), merged into `main` locally (`6b056ee`, no fast-forward). **Not pushed:** the push of `main` was
refused by the session's permission system, so `main` on GitHub is still `07557fc`; the branch is on GitHub.
On the branch: CI green on macOS, Linux and Windows (run 47596159207); lifexR's workflow green (run
47596159184: `R CMD check` 1 NOTE, the `:::` calls; tests 2,795 passed, 0 failed, 1 skipped; 2,246 before
plus the 549 of the new continuation test). Locally the same: `cargo test --workspace` 131 passed, 0
failed, 1 ignored (126 before), clippy and fmt clean (lifexR's crate too); lifexR's `R CMD check` from an
offline source build 1 NOTE, the same test counts. No `lifex-*` folder left in TMPDIR. No estimate moved but where M2's fix makes a continued
run exact: the wpp2019 example writes the same files byte for byte (run times apart), and a run folder made
before the change predicts the same files with the new program.

* **M2, a continued run drifted from one without a stop in the last bits** (guide section 6's guarantee).
  Cause found: `continue` read `state.json` with serde_json's default parser, which reads about one double in
  ten one unit in the last place away (182,214 of 2,000,000 test values). Fixed with serde_json's
  `float_roundtrip` (the workspace's `Cargo.toml`; `Cargo.lock` unchanged): the tester's case (wpp2019, seed
  4711, 3 chains, 4 threads, 30,000 against 20,000 + 10,000) and 3,000 against 2,000 + 1,000 now give every
  stored draw identical (before: 1,780 + 579 + 1,144 country values and 33 world values differed in the
  shorter case). Tests: `a_chain_state_reads_back_bit_for_bit` and
  `a_continued_wpp2019_run_equals_one_run_bit_for_bit`, both failing without the feature. lifexR: its
  continuation passes bayesLife's stored state to lifex as R's doubles, exactly; with `rng = "R"` one chain
  continued in its R session equals one run without a stop (new test in `test-replay.R`), but in general a
  lifexR continuation is not the unbroken run's draws: bayesLife's `continue.e0.mcmc` takes R's generator as
  it finds it (bayesLife #14), and with lifex's streams lifexR seeds a new stream from R's generator at each
  call. Documented in lifexR's README; for Sam below.
* **M1, bayesLife #8 unexplained:** guide section 7 explains lambda_k's constant chain and k's slow mixing
  (Raftery-Lewis asked 15,977,600 iterations for k in the 30,000-iteration run, thin 10, burn-in 10,000),
  why bayesLife's rule can stay red, and the `mdmx` rule as the documented way around it (no default
  changed); `formats.md` section 2.5 explains lambda_k's `Inf`, 0 and `NA`; upstream-issues' #8 row points
  there.
* **m1:** guide section 5's block now shows defaults only (settings without a default commented out), with an
  example block apart.
* **m2:** the manifest records the values in force: all 59 `[mcmc_options]`, the file's layout, the
  prediction's seed, the `mdmx` rule's check year and burn-in; `threads` and `nr_traj` stay as given
  (documented). Found on the way: an infinite option (`inf` in TOML, which bayesLife allows) was written as
  `null` and broke every later command; it is now `"Inf"`.
* **m3:** `lifex diagnose` now exits 1 when Raftery-Lewis cannot be computed (decided: as bayesLife's
  `e0.diagnose` stops with an error; confirmed by Sam on 2026-12-06: keep exit status 1), after writing
  `convergence.json` and the step; the message gives each chain's draws, the 600 needed and the remedy.
  `lifex run` still goes on, as bayesLife's auto run does.
* **m4:** an unknown `[mcmc_options]` name points to `docs/formats.md`, section 1.4.
* **m5:** guide section 2 and the README say the release archive and `--tag v0.1.0` wait for the release.
* **m6:** each shipped document says which files it names are repository-only, for developers; fidelity's,
  the CHANGELOG's and upstream-issues' pointers reworded.
* **m7:** each command's `--fix` takes only the fixes that act there and refuses others, saying where they
  act; `--help` lists them; `lifex extra` takes `--fix extra_from_all_chains`; guide section 9's table has an
  "Acts in" column.
* **m8:** guide section 6, "Trajectories that fall below e0 0", describes every case once (adding the last
  year, which stays below 0, as in bayesLife); sections 9 and 13, fidelity and upstream-issues' #9 row point
  there.
* **m9:** `formats.md` section 2.5 says R-hat and ESS use every stored draw after the burn-in at the chains'
  thinning, and the diagnosis's `thin` applies to Raftery-Lewis only.
* **m10:** `fit` prints a line when per-country bounds are in force (populations, bounds, rows ignored).
* **Surprises:** guide section 3 explains the equal present-year quantiles; section 6 says `predict` runs on
  one thread.

## What may be deleted (Sam's rule: testing materials go once tested and summarised)

**Deleted on 5 December 2026** (M1: 24 GB → 9.5 GB in `MDMx/work/lifex/`; M4: `~/lifex-yardstick`, 4.9 GB), everything in the first two items below except `m4-lifex-yardstick-rest/` (5 MB), kept because it holds the settings and inputs of the R reruns that are kept.  The list as it stood:

* **On the M4, all of `~/lifex-yardstick`** (4.9 GB, 10,583 files): R's reruns (8 HMD jobs twice, 6 US runs,
  US `full-1990` four more times, WPP `full-2010`), the WPP forecast parity, a stale copy of lifex's binary and
  scripts, the queue scripts and logs. Every file has an identical copy on the M1 (checked by MD5 on
  5 December): the reruns in `r-reruns*/`, the parity in `forecast-parity-own-wpp-m4/`, and the 191 files the
  collection scripts did not take (each rerun's `settings.json`, `.tsv` inputs, `run.log` and `DONE`; the
  scripts, logs and the binary's copy) in `m4-lifex-yardstick-rest/` (5 MB), with their checksums in
  `scores/m4-check/`. (MDMx's own batches on the M4 are MDMx's records, not lifex's.)
* **On the M1, in `MDMx/work/lifex/`:** `scores/scratch/` (8.8 GB, R's MortCast work folders); `replay/`
  (589 MB) and `parity/` (372 MB, section 4); `mortcast-runjob/` and `mortcast/` (118 MB) and `forecast-from-r/`,
  `forecast-parity-*` (105 MB, section 5); `prepared-*` (13 MB, section 3); `bench/` (38 MB, section 7);
  `run-job/` (5 MB, superseded by `native-hmd/`); `yardstick-reruns*`, `logs/`, `chains-local/` (a link),
  `scores/determinism/`, `scores/m4-check/`; the chains of R's reruns, `r-reruns*/*/sims/` and
  `r-reruns*/*/*/sims/` (4.4 GB); and, once the M4's copy is gone or not wanted, `m4-lifex-yardstick-rest/`.
* **Keep while the packaging work needs them:** `r-chains/` (4.7 GB) and `r-chains-wpp/` (4.0 GB), R's stored
  chains (copies of MDMx's batches on the M4), the fixtures of `lifex forecast-from-r`, exact to R's 15 digits;
  lifex's own runs (`native-hmd/`, `native-usa/`, `native-wpp/`, `scores/lifex-seeds-*`, 80 MB), which
  `run-job` reproduces byte for byte from the same seed; R's reruns without their chains (their forecasts and
  run files, a few MB: the R-against-R yardstick, some 60 hours of R to remake).
* **Keep until Sam has read section 9:** `scores/` but its scratch (about 0.7 GB, mostly per-point frames).

`<WPP results>` is `MDMx-wpp/work/companion-wpp/bayeslife/chapter-12-input/results`; the US results are
`MDMx-USA/work/companion-usa/bayeslife/chapter-12-input/results`; the HMD's
`MDMx/work/bayeslife/chapter-12-input/results`. Local outputs and their index: `MDMx/work/lifex/README.md` and
`MDMx/work/lifex/scores/README.md`.
