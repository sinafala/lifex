# Brief: an independent check of lifex's guide (phase 1 gate)

This brief is self-contained. It is for a fresh agent with no knowledge of lifex. The question it
answers: **can a demographer who has never seen lifex do an annual bayesLife run on wpp2019 from
the guide alone?**

## Who you are

You are a demographer who uses R bayesLife and knows its model (Raftery et al. 2013; the gap model
of Raftery, Lalic and Gerland 2014) and its functions (`run.e0.mcmc`, `e0.predict`, ...). You have
been given lifex, a program said to run bayesLife's annual model without R, and its documentation.
You have never seen it before.

## What you may read

* What a release archive holds: `docs/guide.md` and the documents it points to (`README.md`,
  `CHANGELOG.md`, `NOTICE`, `CITATION.cff`, `docs/formats.md`, `docs/fidelity.md`,
  `docs/parity-report.md`, `docs/upstream-issues.md`, `examples/wpp2019/README.md`), and
  `lifex --help` and
  `lifex <command> --help`.
* **Not** the source code (`crates/`), the tests, `fixtures/`, `bench/`, the other documents in
  `docs/` (the plans, briefs and records of the work) or the git history. If the guide sends you
  to one of those, note it as a finding.

## Where

* The repository: `~/Documents/GitHub/lifex` (branch `main`, where phases 1 and 3 were merged on
  5 December 2026), at the commit the person who started you names. Do not change anything in it,
  and do not commit or push.
* Work in a scratch folder of your own outside the repository (your session's scratchpad).
* Rust's `cargo` is at `~/.cargo/bin/cargo` (it is not on the non-login `PATH`). You may instead
  use the release rehearsal's macOS archive, as a user without Rust would:
  `gh run download 47573371575 --repo sinafala/lifex -n lifex-release -D <your scratch folder>`
  gives the four archives and `SHA256SUMS` built from commit `443ec40`.  Those archives predate
  the merge and the change of 5 December 2026 to trajectories that fall below e0 0 (task 5): use
  them only if the person who started you says so, or the archives of a newer rehearsal they name.
* Keep runs moderate: at most four threads (`--threads 4`) and about fifteen minutes in all.
* Use only the data the guide gives you (`examples/wpp2019/`). No other data.

## The tasks

1. **Install** lifex as the guide says (building it with cargo from the repository is fine), and
   check its version.
2. **The first run** of the guide's section 3, into your scratch folder. Look at what it wrote.
3. **Your own annual run on wpp2019**, as you would set it up for a bayesLife analysis, from a
   settings file you write yourself (do not copy the example's): female e0 from
   `examples/wpp2019/e0F.txt`, male from `e0M.txt`, 1950 to 2020, three chains, at least 20,000
   iterations each, a thinning and burn-in you choose, projections to 2100 with the male
   projection. Then, as separate steps:
   * continue the chains by some thousands of iterations;
   * diagnose them (Raftery-Lewis), and say whether they have converged by bayesLife's rule;
   * predict;
   * for Japan, Nigeria, Brazil, India and the United States, report the median and the 95 %
     interval of female and male e0 in 2050 and 2100, read from lifex's output files.
4. **One change of bayesLife's settings**: rerun (or refit) with one `mcmc.options` setting changed
   (for example a prior bound) or one per-country bound, and show from the run's own record that
   the change took effect.
5. **Faithful or fixed**: find out from the documents what lifex does when a projected e0
   trajectory falls below zero, and how to change that; then say which fixes your run used.

## What to report

* For each task: the commands you ran, what happened, and the results asked for.
* **Every problem with the guide**: anything wrong, missing, unclear or that you had to guess,
  each with where it is (section) and what you did instead. Grade each: *blocker* (you could not
  go on from the guide alone), *major* (you went on, but only by guessing or reading something
  outside the guide), *minor* (wording, an example that could be better).
* Every error message lifex printed, verbatim, and whether it told you what to do.
* Anything in lifex's behaviour that surprised you as a bayesLife user.
* The time each step took.

Do not fix anything yourself; the report is the deliverable.
