# Forecasts of independent runs against a reference (scoping plan, section 6.5): for each candidate
# (lifex's own run, R's rerun with another seed), the absolute differences from the reference's
# quantiles, by sex and horizon, beside MDMx's convergence tolerances (0.1 years for the median,
# 0.2 for the 2.5 % and 97.5 % points).  R against R is the yardstick: lifex should differ from R
# no more than R differs from itself.  Reads the files at run time; writes only <out csv>.
# Usage: Rscript --vanilla bench/forecast_yardstick.R <reference forecasts.csv> <out csv> \
#            <name>=<forecasts.csv> [<name>=<forecasts.csv> ...]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
ref <- fread(a[1]); out <- a[2]
cands <- lapply(a[-(1:2)], function(x) { kv <- strsplit(x, "=", fixed = TRUE)[[1]]; list(name = kv[1], d = fread(kv[2])) })
common <- Reduce(function(x, y) merge(x, y, by = c("country_code", "sex", "year")),
                 c(list(ref[, .(country_code, sex, year)]), lapply(cands, function(c) c$d[, .(country_code, sex, year)])))
q <- c("median", "q10", "q90", "q025", "q975")
res <- rbindlist(lapply(cands, function(c) {
    m <- merge(merge(common, ref, by = c("country_code", "sex", "year")), c$d,
               by = c("country_code", "sex", "year"), suffixes = c(".ref", ".c"))
    origin <- min(m$year) - 1
    m[, horizon := year - origin]
    m[, band := ifelse(horizon <= 15, "1-15", "16-50")]
    rbindlist(lapply(q, function(x) {
        m[, .(candidate = c$name, quantile = x, cells = .N,
              mean_signed = mean(get(paste0(x, ".c")) - get(paste0(x, ".ref"))),
              mean_abs = mean(abs(get(paste0(x, ".c")) - get(paste0(x, ".ref")))),
              p95_abs = quantile(abs(get(paste0(x, ".c")) - get(paste0(x, ".ref"))), 0.95),
              max_abs = max(abs(get(paste0(x, ".c")) - get(paste0(x, ".ref")))),
              within_tol = mean(abs(get(paste0(x, ".c")) - get(paste0(x, ".ref"))) <=
                                    if (x == "median") 0.1 else 0.2)),
          by = .(sex, band)]
    }))
}))
fwrite(res, out)
cat(sprintf("%d population-sex-year cells in common\n", nrow(common)))
print(res[quantile %in% c("median", "q025", "q975"),
          .(candidate, sex, band, quantile, mean_signed = round(mean_signed, 4), mean_abs = round(mean_abs, 4), p95_abs = round(p95_abs, 4),
            max_abs = round(max_abs, 4), within_tol = round(within_tol, 4))], nrows = 200)
