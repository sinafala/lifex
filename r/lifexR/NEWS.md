# lifexR 0.1.2

* Windows: lifexR builds on Windows (x86_64) with Rtools and Rust, and its releases have a binary
  package for each R version it is built for (`lifexR_0.1.2-4.x.zip`), which installs without
  Rust. The binary packages are now named `lifexR_<version>-<R version>` (`.tgz` for macOS on
  Apple Silicon, `.zip` for Windows), because R on Windows reads the package's name from the file's
  name less a final "_" and version. Checked on Windows under R 4.5.3 and R 4.6.2. lifexR with R's random
  numbers (`rng = "R"`) reproduces bayesLife's runs file for file on Apple Silicon only (lifex
  reproduces the fused arithmetic of R on Apple Silicon); on Windows use lifex's streams, the
  default.
* No computed result changes; lifex-core is 0.1.1's.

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
