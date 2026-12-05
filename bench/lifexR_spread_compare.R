# Compares the runs of lifexR_spread.sh: for each pair of runs, the mean absolute difference of
# each quantile of e0 over the countries and the years of a horizon band, by sex; bayesLife
# against bayesLife (3 pairs), lifexR against lifexR (3) and bayesLife against lifexR (9).
#   Rscript --vanilla bench/lifexR_spread_compare.R <outdir>
out <- commandArgs(TRUE)[1]
runs <- list.files(out, pattern = "^(bayesLife|lifex)-[0-9]+$")
q <- lapply(runs, function(r) utils::read.csv(file.path(out, r, "quantiles.csv")))
names(q) <- runs
keep <- function(d) d[d$quantile %in% c(0.025, 0.1, 0.5, 0.9, 0.975) & d$year > 2020, ]
q <- lapply(q, keep)
band <- function(y) cut(y, c(2020, 2035, 2070, 2100), labels = c("1-15", "16-50", "51-80"))
pairs <- utils::combn(runs, 2, simplify = FALSE)
rows <- list()
for (p in pairs) {
    a <- q[[p[1]]]; b <- q[[p[2]]]
    stopifnot(identical(a[, c("sex", "country", "quantile", "year")], b[, c("sex", "country", "quantile", "year")]))
    kind <- paste(sort(sub("-[0-9]+$", "", p)), collapse = " vs ")
    d <- data.frame(kind = kind, sex = a$sex, quantile = a$quantile, band = band(a$year),
                    diff = abs(a$e0 - b$e0))
    rows[[length(rows) + 1]] <- stats::aggregate(diff ~ kind + sex + quantile + band, d, mean)
}
all <- do.call(rbind, rows)
tab <- stats::aggregate(diff ~ kind + sex + quantile + band, all, function(x) c(min = min(x), mean = mean(x), max = max(x)))
tab <- do.call(data.frame, tab)
tab <- tab[order(tab$sex, tab$band, tab$quantile, tab$kind), ]
names(tab)[5:7] <- c("min", "mean", "max")
tab[5:7] <- round(tab[5:7], 4)
utils::write.csv(tab, file.path(out, "compare.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
for (r in runs) cat(readLines(file.path(out, r, "time.txt")), "\n")

# Bias: the mean signed difference of the median, lifexR minus bayesLife, over the 9 cross pairs,
# beside the spread of the same between bayesLife's runs.
med <- lapply(q, function(d) d[d$quantile == 0.5, ])
cross <- list()
for (a in grep("^bayesLife", runs, value = TRUE)) for (b in grep("^lifex", runs, value = TRUE)) {
    x <- med[[a]]; y <- med[[b]]
    cross[[length(cross) + 1]] <- data.frame(sex = x$sex, band = band(x$year), d = y$e0 - x$e0)
}
if (length(cross) > 0) {
    cr <- do.call(rbind, cross)
    bias <- stats::aggregate(d ~ sex + band, cr, function(v) round(c(mean = mean(v), sd = stats::sd(v)), 4))
    cat("\nlifexR minus bayesLife, median e0 (mean and sd over countries, years and the 9 pairs):\n")
    print(do.call(data.frame, bias), row.names = FALSE)
}
