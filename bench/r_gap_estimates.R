# Writes bayesLife's gap-model estimates for a simulation, with 17 significant digits, so that
# `lifex forecast-from-r --gap-estimates` replays the male prediction with R's own estimates.
# As MDMx's R/bayeslife_forecast.R calls it: for origins before 1953 with MDMx's patch
# (patch_jmale(ref.year), BL-5 and BL-6), given its patches file and the run's female file.
# Writes only <out file> (outside the repository: the estimates come from HMD data).
# Usage: Rscript --vanilla bench/r_gap_estimates.R <simulation folder> <male tsv> <locations tsv> \
#            <out file> [<bayeslife_patches.R> <female tsv> <origin>]
suppressPackageStartupMessages({ library(bayesLife); library(data.table) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) >= 7 && as.integer(a[7]) < 1953) {
    fem <- fread(a[6])
    yc <- setdiff(names(fem), c("country_code", "name", "include_code"))
    ref <- max(apply(as.matrix(fem[, ..yc]), 1, function(v) as.integer(yc[which(!is.na(v))[1]])))
    source(a[5])
    patch_jmale(ref)
}
est <- bayesLife:::e0.jmale.estimate(get.e0.mcmc(a[1]), my.e0.file = a[2], my.locations.file = a[3])
co <- est$eq1$coefficients
write.csv(data.frame(name = c(paste0("eq1.", names(co)), "eq1.sigma", "eq1.dof", "eq2.Gprev", "eq2.sigma"),
                     value = sprintf("%.17g", c(co, est$eq1$sigma, est$eq1$dof,
                                                est$eq2$coefficients[["Gprev"]], est$eq2$sigma))),
          a[4], row.names = FALSE, quote = FALSE)
