# lifexR 0.1.1

* The packages are on lifex's releases page: binary packages for macOS on Apple Silicon for R 4.5
  and R 4.6 (`lifexR_0.1.1_R-4.x_arm64.tgz`) and the source package. Tested with R 4.5.3 and R
  4.6.2.
* `citation("lifexR")` gives lifexR, bayesLife and the papers that describe the methods (Raftery,
  Chunn, Gerland and Ševčíková 2013; Raftery, Lalic and Gerland 2014).
* The file `THIRD-PARTY-LICENSES` lists the Rust crates lifexR's compiled code is built from, with
  their licences; `COPYRIGHTS` points to it. The DESCRIPTION has `URL` and `BugReports`.
* Documentation only otherwise; no computed result changes. The help for `e0.predict` now says
  what happens to a trajectory that falls below e0 0 as the rest of the documentation does; the
  README says how to tell a lifexR run apart, which versions of bayesLife lifexR works with, and
  two bayesLife behaviours users meet on short runs; the start-up message gives the address for
  reports.

# lifexR 0.1.0

* The first version: lifexR runs scripts written for bayesLife 5.3-1's annual model with lifex
  doing the computing, masking seven of bayesLife's functions (`run.e0.mcmc`,
  `continue.e0.mcmc`, `run.e0.mcmc.extra`, `e0.predict`, `e0.predict.extra`,
  `e0.jmale.estimate`, `e0.jmale.predict`). With `lifexR.options(rng = "R")` a sequential run is
  bayesLife's for the same seed, every file the same; with lifex's streams (the default) the
  results do not depend on the number of threads, and a run continued in steps equals one run.
