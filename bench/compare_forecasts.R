# Compares two of MDMx's forecasts.csv (R bayesLife's and lifex's) quantile by quantile: how many
# agree to R's 15 significant digits, and the largest differences, by sex.  Reads both at run
# time, writes nothing.
# Usage: Rscript --vanilla bench/compare_forecasts.R <R forecasts.csv> <lifex forecasts.csv> \
#            [<summary csv to append to> <run name>]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
r <- fread(a[1]); l <- fread(a[2])
q <- c("median", "q10", "q90", "q025", "q975")
m <- merge(r, l, by = c("country_code", "sex", "year"), suffixes = c(".r", ".l"))
cat(sprintf("rows: R %d, lifex %d, matched %d\n", nrow(r), nrow(l), nrow(m)))
summ <- list()
for (s in unique(m$sex)) {
    d <- m[sex == s]
    rel <- unlist(lapply(q, function(x) abs(d[[paste0(x, ".l")]] - d[[paste0(x, ".r")]]) / abs(d[[paste0(x, ".r")]])))
    ab <- unlist(lapply(q, function(x) abs(d[[paste0(x, ".l")]] - d[[paste0(x, ".r")]])))
    cat(sprintf("%-6s %6d quantiles: %6d within 1e-14 relative (R's 15 digits), largest relative difference %.2e, largest absolute %.2e years\n",
                s, length(rel), sum(rel <= 1e-14), max(rel), max(ab)))
    summ[[length(summ) + 1]] <- data.table(sex = s, quantiles = length(rel), within_1e14 = sum(rel <= 1e-14),
                                           max_rel = max(rel), max_abs = max(ab))
}
if (length(a) >= 4) {
    out <- cbind(run = a[4], rows_r = nrow(r), rows_lifex = nrow(l), rows_matched = nrow(m), rbindlist(summ))
    fwrite(out, a[3], append = file.exists(a[3]))
}
