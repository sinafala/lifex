# Dumps the prepared data held in a bayesLife simulation's meta (bayesLife.mcmc.meta.rda): each
# country's gains, levels and spread (get.DLdata.for.estimation), with 17 significant digits, so
# that `lifex check-prepared` can compare lifex's preparation with bayesLife's bit for bit.
#
# It writes only to <outdir> (keep it outside the repository: the meta of an HMD run holds HMD
# values).
#
# Usage:  Rscript --vanilla bench/r_dump_prepared.R <simulation folder> <outdir>
#   or    Rscript --vanilla bench/r_dump_prepared.R --file <e0 file> <locations file> <start> \
#             <present> <outdir>
# The second form builds the meta from an e0 file as run.e0.mcmc(annual = TRUE,
# use.wpp.data = FALSE) does, without running the MCMC.

suppressPackageStartupMessages(library(bayesLife))
args <- commandArgs(trailingOnly = TRUE)
if (args[1] == "--file") {
    out <- args[6]
    meta <- bayesLife:::e0.mcmc.meta.ini(sex = "F", nr.chains = 1, start.year = as.integer(args[4]),
                                         present.year = as.integer(args[5]), wpp.year = 2019,
                                         annual.simulation = TRUE, my.e0.file = args[2],
                                         my.locations.file = args[3], use.wpp.data = FALSE,
                                         mcmc.options = e0mcmc.options(annual = TRUE),
                                         constant.variance = FALSE, output.dir = tempfile())
} else {
    out <- args[2]
    e <- new.env()
    load(file.path(args[1], "bayesLife.mcmc.meta.rda"), envir = e)
    meta <- e$bayesLife.mcmc.meta
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
C <- meta$nr.countries
codes <- meta$regions$country_code
DL <- bayesLife:::get.DLdata.for.estimation(meta, 1:C)
num <- function(x) sprintf("%.17g", x)
rows <- do.call(rbind, lapply(seq_len(C), function(i) {
    d <- DL[[i]]
    if (ncol(d) == 0) return(NULL)
    yr <- as.integer(rownames(meta$d.ct)[which(!is.na(meta$d.ct[, i]))])
    data.frame(country_code = codes[i], year = yr, e0 = num(d["e0", ]), dct = num(d["dct", ]),
               loess = num(d["loess", ]), row.names = NULL)
}))
write.csv(rows, file.path(out, "r_dldata.csv"), row.names = FALSE, quote = FALSE)
smry <- data.frame(key = c("nr_countries", "nr_countries_estimation", "years", "first_year", "last_year"),
                   value = c(C, meta$nr.countries.estimation, nrow(meta$e0.matrix),
                             rownames(meta$e0.matrix)[1], rownames(meta$e0.matrix)[nrow(meta$e0.matrix)]))
write.csv(smry, file.path(out, "r_summary.csv"), row.names = FALSE, quote = FALSE)
cat("countries", C, "gains", nrow(rows), "\n")
