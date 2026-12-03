# Writes bayesLife's gap-model estimates for a simulation, with 17 significant digits, so that
# `lifex forecast-from-r --gap-estimates` replays the male prediction with R's own estimates.
# As MDMx's R/bayeslife_forecast.R calls it for origins from 1953 (without its patches).
# Writes only <out file> (outside the repository: the estimates come from HMD data).
# Usage: Rscript --vanilla bench/r_gap_estimates.R <simulation folder> <male tsv> <locations tsv> <out file>
suppressPackageStartupMessages(library(bayesLife))
a <- commandArgs(trailingOnly = TRUE)
est <- bayesLife:::e0.jmale.estimate(get.e0.mcmc(a[1]), my.e0.file = a[2], my.locations.file = a[3])
co <- est$eq1$coefficients
write.csv(data.frame(name = c(paste0("eq1.", names(co)), "eq1.sigma", "eq1.dof", "eq2.Gprev", "eq2.sigma"),
                     value = sprintf("%.17g", c(co, est$eq1$sigma, est$eq1$dof,
                                                est$eq2$coefficients[["Gprev"]], est$eq2$sigma))),
          a[4], row.names = FALSE, quote = FALSE)
