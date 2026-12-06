# Summarises bench/perf_report.sh's runs (and bench/perf_more_seeds.sh's, if made): writes
# <out>/timing.csv, <out>/same-seed.txt, <out>/spread.csv, <out>/bias.csv and <out>/engines.txt
# (the permutation test of the engines' labels), and prints them.  The
# timing table leaves out the runs labelled "-extra-" (they ran side by side); the seed-to-seed
# comparison counts them, a "bayesLife-extra-rngR" run as bayesLife's (lifexR with rng = "R" gives
# bayesLife's run for the same seed, file for file, as the same-seed comparison shows).
#   Rscript --vanilla bench/perf_summarise.R <out>
out <- commandArgs(TRUE)[1]
runs <- list.files(out, pattern = "^(bayesLife|lifexR|lifex)-")
runs <- runs[file.exists(file.path(out, runs, "time.csv"))]
group <- function(r) ifelse(grepl("^bayesLife", r), "bayesLife",
                     ifelse(grepl("^lifexR-rngR", r), "lifexR rng = R",
                     ifelse(grepl("^lifexR", r), "lifexR", "lifex program")))

# The times, and each against bayesLife's on as many cores
timed_runs <- runs[!grepl("-extra-", runs)]
tm <- do.call(rbind, lapply(timed_runs, function(r) utils::read.csv(file.path(out, r, "time.csv"))))
tm$group <- group(tm$label)
tm$minutes <- round(tm$seconds / 60, 2)
# Each step against bayesLife's: the MCMC on as many cores; the projections (one thread in both) against
# every bayesLife run; the lifex program's fit against the MCMC, its predict (the male projection
# inside) against e0.predict and the male step together, its whole run (with e0.diagnose, which the R
# runs do not do) against bayesLife's three steps
blt <- tm[tm$group == "bayesLife", ]
mc <- stats::aggregate(seconds ~ cores, blt[blt$step == "mcmc", ], mean)
pr <- mean(blt$seconds[blt$step == "predict"])
ml <- mean(blt$seconds[blt$step == "male"])
mcmc_on <- function(cores) mc$seconds[match(cores, mc$cores)]
tm$bayesLife.seconds <- NA_real_
r <- tm$step %in% c("mcmc", "fit"); tm$bayesLife.seconds[r] <- mcmc_on(tm$cores[r])
tm$bayesLife.seconds[tm$step == "predict" & tm$group != "lifex program"] <- pr
tm$bayesLife.seconds[tm$step == "male"] <- ml
tm$bayesLife.seconds[tm$step == "predict" & tm$group == "lifex program"] <- pr + ml
r <- tm$step == "run (all steps)"; tm$bayesLife.seconds[r] <- mcmc_on(tm$cores[r]) + pr + ml
tm$speedup <- round(tm$bayesLife.seconds / tm$seconds, 1)
tm <- tm[order(tm$group != "bayesLife", tm$group, tm$cores, tm$label, tm$step), ]
utils::write.csv(tm, file.path(out, "timing.csv"), row.names = FALSE)
cat("== Times (wall clock)\n")
print(tm[, c("label", "step", "cores", "minutes", "speedup")], row.names = FALSE)

# Same seed: lifexR with rng = "R" against bayesLife on one core, every file of the run folders
load_rda <- function(file, dir) {
    env <- new.env()
    load(file, envir = env)
    full <- normalizePath(dir)
    fix <- function(s) gsub(dir, "<dir>", gsub(full, "<dir>", s, fixed = TRUE), fixed = TRUE)
    rapply(as.list(env), fix, classes = "character", how = "replace")
}
a <- file.path(out, "bayesLife-1core-s1", "run")
b <- file.path(out, "lifexR-rngR-1core-s1", "run")
lines <- character()
if (dir.exists(a) && dir.exists(b)) {
    fa <- sort(list.files(a, recursive = TRUE))
    fb <- sort(list.files(b, recursive = TRUE))
    extra <- setdiff(fb, fa)
    missing <- setdiff(fa, fb)
    rda <- grepl("[.]rda$", fa)
    same_txt <- vapply(fa[!rda & fa %in% fb], function(f)
        identical(readBin(file.path(a, f), "raw", file.size(file.path(a, f))),
                  readBin(file.path(b, f), "raw", file.size(file.path(b, f)))), logical(1))
    same_rda <- vapply(fa[rda & fa %in% fb], function(f)
        identical(load_rda(file.path(a, f), a), load_rda(file.path(b, f), b),
                  ignore.environment = TRUE, ignore.bytecode = TRUE, ignore.srcref = TRUE),
        logical(1))
    bytes <- sum(file.size(file.path(a, fa[!rda])))
    lines <- c(sprintf("files in bayesLife's run: %d (%d text, %.0f MB; %d .rda)", length(fa),
                       sum(!rda), bytes / 1e6, sum(rda)),
               sprintf("only in lifexR's run: %s", paste(extra, collapse = ", ")),
               sprintf("only in bayesLife's run: %s", if (length(missing)) paste(missing, collapse = ", ") else "none"),
               sprintf("text files identical byte for byte: %d of %d", sum(same_txt), length(same_txt)),
               sprintf(".rda objects identical (the folders' paths aside): %d of %d", sum(same_rda), length(same_rda)))
    if (!all(same_txt)) lines <- c(lines, "differ:", names(same_txt)[!same_txt])
    if (!all(same_rda)) lines <- c(lines, "differ:", names(same_rda)[!same_rda])
}
writeLines(lines, file.path(out, "same-seed.txt"))
cat("\n== Same seed (lifexR, rng = \"R\", against bayesLife, one core, seed 1)\n")
writeLines(lines)

# Seed to seed: every pair of independent runs, the mean absolute difference of five quantiles of
# e0 over the countries and the years of a horizon band, by sex
indep <- runs[group(runs) != "lifexR rng = R"]
q <- lapply(indep, function(r) {
    d <- utils::read.csv(file.path(out, r, "quantiles.csv"))
    d[d$quantile %in% c(0.025, 0.1, 0.5, 0.9, 0.975) & d$year > 2020, ]
})
names(q) <- indep
band <- function(y) cut(y, c(2020, 2035, 2070, 2100), labels = c("1-15", "16-50", "51-80"))
rows <- list(); cross <- list()
for (p in utils::combn(indep, 2, simplify = FALSE)) {
    m <- merge(q[[p[1]]], q[[p[2]]], by = c("sex", "country", "quantile", "year"))
    stopifnot(nrow(m) == nrow(q[[p[1]]]), nrow(m) == nrow(q[[p[2]]]))
    g <- sort(group(p))
    kind <- paste(g, collapse = " vs ")
    d <- data.frame(kind = kind, sex = m$sex, quantile = m$quantile, band = band(m$year),
                    diff = abs(m$e0.x - m$e0.y))
    rows[[length(rows) + 1]] <- stats::aggregate(diff ~ kind + sex + quantile + band, d, mean)
    if (sum(group(p) == "bayesLife") == 1) {
        sgn <- if (group(p[1]) == "bayesLife") 1 else -1
        med <- m$quantile == 0.5
        cross[[length(cross) + 1]] <- data.frame(other = setdiff(group(p), "bayesLife"),
                                                 sex = m$sex[med], band = band(m$year[med]),
                                                 d = sgn * (m$e0.y[med] - m$e0.x[med]))
    }
}
all <- do.call(rbind, rows)
tab <- stats::aggregate(diff ~ kind + sex + quantile + band, all,
                        function(x) c(pairs = length(x), min = min(x), mean = mean(x), max = max(x)))
tab <- do.call(data.frame, tab)
names(tab)[5:8] <- c("pairs", "min", "mean", "max")
tab[6:8] <- round(tab[6:8], 6)
tab <- tab[order(tab$sex, tab$band, tab$quantile, tab$kind), ]
utils::write.csv(tab, file.path(out, "spread.csv"), row.names = FALSE)
cat("\n== Seed to seed: mean absolute difference of e0 quantiles (years)\n")
print(tab, row.names = FALSE)
# The median's signed difference, the other engine minus bayesLife, by sex and band: each run's mean
# median over the band's countries and years, then the difference of the engines' means with its
# standard error from the runs (the runs are the independent units, not the pairs)
runmean <- do.call(rbind, lapply(indep, function(r) {
    d <- q[[r]][q[[r]]$quantile == 0.5, ]
    d$band <- band(d$year)
    a <- stats::aggregate(e0 ~ sex + band, d, mean)
    a$run <- r
    a$group <- group(r)
    a
}))
bias <- list()
for (other in setdiff(unique(group(indep)), "bayesLife")) {
    for (k in unique(paste(runmean$sex, runmean$band))) {
        x <- runmean[paste(runmean$sex, runmean$band) == k, ]
        a <- x$e0[x$group == "bayesLife"]
        b <- x$e0[x$group == other]
        d <- mean(b) - mean(a)
        se <- sqrt(stats::var(a) / length(a) + stats::var(b) / length(b))
        bias[[length(bias) + 1]] <- data.frame(other = other, sex = x$sex[1], band = x$band[1],
                                               runs = length(b), bayesLife.runs = length(a),
                                               d.mean = round(d, 6), se = round(se, 6),
                                               t = round(d / se, 2))
    }
}
bias <- do.call(rbind, bias)
utils::write.csv(bias, file.path(out, "bias.csv"), row.names = FALSE)
cat("\n== Median e0, the other engine minus bayesLife (difference of the runs' means, its SE, t)\n")
print(bias, row.names = FALSE)

# The engines' labels: D(a, b) is the mean absolute difference between runs a and b over every
# kept row (sexes, the five quantiles, countries, years 2021-2100).  For two engines, the statistic
# is the mean D between them over the mean D within each; the labels are permuted (the sizes
# kept) to see how often a statistic as large comes from runs of one engine.
keys <- function(d) paste(d$sex, d$country, d$quantile, d$year)
k0 <- keys(q[[1]])
M <- sapply(q, function(d) {
    k <- keys(d)
    stopifnot(length(k) == length(k0), !anyDuplicated(k), all(k0 %in% k))
    d$e0[match(k0, k)]
})
D <- matrix(0, length(indep), length(indep), dimnames = list(indep, indep))
for (i in seq_along(indep)) for (j in seq_along(indep)) D[i, j] <- mean(abs(M[, i] - M[, j]))
lines <- character()
set.seed(20261206)
for (other in setdiff(unique(group(indep)), "bayesLife")) {
    use <- group(indep) %in% c("bayesLife", other)
    lab <- group(indep)[use]
    Dk <- D[use, use]
    rat <- function(l) {
        cross <- outer(l, l, "!="); within <- outer(l, l, "==") & !diag(length(l))
        mean(Dk[cross]) / mean(Dk[within])
    }
    obs <- rat(lab)
    perm <- replicate(2000, rat(sample(lab)))
    lines <- c(lines, sprintf(
        "bayesLife (%d runs) and %s (%d runs): between / within = %.4f; permutations (2,000) as large: %.3f",
        sum(lab == "bayesLife"), other, sum(lab == other), obs, mean(perm >= obs)))
}
bl <- indep[group(indep) == "bayesLife"]
own <- bl[!grepl("-extra-", bl)]
viaR <- bl[grepl("-extra-", bl)]
mD <- function(a, b) {
    x <- D[a, b, drop = FALSE]
    if (identical(a, b)) mean(x[upper.tri(x)]) else mean(x)
}
if (length(own) > 1 && length(viaR) > 1)
    lines <- c(lines, sprintf(paste("bayesLife's runs: mean D among the %d it made itself %.4f, between",
                                    "those and the %d made by lifexR with rng = \"R\" %.4f, among the latter %.4f"),
                              length(own), mD(own, own), length(viaR), mD(own, viaR), mD(viaR, viaR)))
writeLines(lines, file.path(out, "engines.txt"))
cat("\n== The engines' labels (D: mean absolute difference over all kept rows, years)\n")
writeLines(lines)
