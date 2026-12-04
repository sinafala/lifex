# The MortCast calls of MDMx's R/mortcast_schedules.R, with the rates written at full precision
# (17 significant digits, where the script's fwrite writes 15): for bit-for-bit parity checks.
#
#   Rscript --vanilla bench/r_mortcast_17.R <work folder>      (writes <work folder>/mx17.csv)
#
# The same inputs (rates.csv, e0.csv, settings.json), the same matrices (dcast age ~ year, ages and
# years in order), lileecarter.estimate(m_male, m_female, nx = 1, ax.index = ncol) and
# mortcast(e0m, e0f, lc, rotate = isTRUE(cfg$rotate)).  The folder holds data derived from the
# HMD or WPP: keep it outside the lifex repository.
suppressPackageStartupMessages({ library(MortCast); library(data.table); library(jsonlite) })
stopifnot(as.character(packageVersion("MortCast")) == "2.8.0")
work <- commandArgs(trailingOnly = TRUE)[1]
cfg <- fromJSON(file.path(work, "settings.json"))
rate_matrix <- function(r) {
    w <- dcast(r, age ~ year, value.var = "mx")
    m <- as.matrix(w[, -1, with = FALSE]); rownames(m) <- w$age
    if (anyNA(m) || any(m <= 0)) stop("rates missing or not positive")
    m
}
rates <- fread(file.path(work, "rates.csv")); e0 <- fread(file.path(work, "e0.csv"))
out <- list()
for (p in unique(e0$pop)) {
    r <- rates[pop == p]
    m_male <- rate_matrix(r[sex == "male"]); m_female <- rate_matrix(r[sex == "female"])
    lc <- lileecarter.estimate(m_male, m_female, nx = 1, ax.index = ncol(m_male))
    e <- e0[pop == p][order(year)]
    pred <- mortcast(e$male, e$female, lc, rotate = isTRUE(cfg$rotate))
    for (sex in c("female", "male")) {
        m <- pred[[sex]]$mx
        out[[length(out) + 1]] <- data.table(pop = p, sex = sex, year = rep(e$year, each = nrow(m)),
                                             age = rep(lc$ages, times = ncol(m)), mx = sprintf("%.17g", as.vector(m)))
    }
}
fwrite(rbindlist(out), file.path(work, "mx17.csv"), quote = FALSE)
