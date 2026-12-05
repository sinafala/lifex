# A run on wpp2019

* `e0F.txt`, `e0M.txt`: female and male life expectancy at birth of the 180 countries of
  bayesLife's annual wpp2019 run, interpolated to single years as bayesLife does for
  `run.e0.mcmc(annual = TRUE, wpp.year = 2019)`: columns 1950-2020 with values to 2018, as
  bayesLife's interpolation gives them, in bayesLife's `my.e0.file` layout (tab-separated, 15
  significant digits, include code 2 for every country). Written by `make_example.R`, with R
  4.5.3 and bayesLife 5.3-1.
* `run.toml`: the settings of a short run (`docs/guide.md`, section 3).

Source: United Nations, Department of Economic and Social Affairs, Population Division (2019),
*World Population Prospects 2019*, through the R data package wpp2019 1.1-1. Licensed under
Creative Commons Attribution 3.0 IGO (<https://creativecommons.org/licenses/by/3.0/igo/>).
Changes from the original: the interpolation to single years.

The files are also valid input for R bayesLife (`docs/guide.md`, section 10).
