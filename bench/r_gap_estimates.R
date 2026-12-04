# Writes bayesLife's gap-model estimates for a simulation, with 17 significant digits, so that
# `lifex forecast-from-r --gap-estimates` replays the male prediction with R's own estimates.
# As MDMx's R/bayeslife_forecast.R calls it, given its patches file and the run's female file:
# MDMx's patch (patch_jmale(ref.year); BL-5, BL-6 and BL-19) whenever bayesLife's covariate year,
# max(1953, the data's first year), is observed in fewer than half of the run's populations, with
# ref.year the latest first observed year.  That is every origin before 1953 and WPP's 50-year
# windows at the origins 2005 and 2010 (bayesLife issue #10), and no other run of MDMx's.
# Writes only <out file> (outside the repository: the estimates come from HMD, WPP or US data).
# Usage: Rscript --vanilla bench/r_gap_estimates.R <simulation folder> <male tsv> <locations tsv> \
#            <out file> [<bayeslife_patches.R> <female tsv>]
suppressPackageStartupMessages({ library(bayesLife); library(data.table) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) >= 6) {
    fem <- fread(a[6])
    yc <- setdiff(names(fem), c("country_code", "name", "include_code"))
    first_obs <- apply(as.matrix(fem[, ..yc]), 1, function(v) as.integer(yc[which(!is.na(v))[1]]))
    bl_year <- as.character(max(1953L, as.integer(yc[1])))
    bl_share <- if (bl_year %in% yc) mean(!is.na(fem[[bl_year]])) else 0
    if (bl_share < 0.5) {
        source(a[5])
        patch_jmale(max(first_obs))
    }
}
est <- bayesLife:::e0.jmale.estimate(get.e0.mcmc(a[1]), my.e0.file = a[2], my.locations.file = a[3])
co <- est$eq1$coefficients
write.csv(data.frame(name = c(paste0("eq1.", names(co)), "eq1.sigma", "eq1.dof", "eq2.Gprev", "eq2.sigma"),
                     value = sprintf("%.17g", c(co, est$eq1$sigma, est$eq1$dof,
                                                est$eq2$coefficients[["Gprev"]], est$eq2$sigma))),
          a[4], row.names = FALSE, quote = FALSE)
