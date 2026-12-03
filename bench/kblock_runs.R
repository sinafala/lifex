# The slow k block across runs: for each chain of each run (R simulation folders or lifex chains
# folders), the mean of k and lambda_k after burn-in.  bayesLife's k and lambda_k mix slowly, so a
# single run's comparison with another is dominated by where its chains happened to wander; this
# compares the distribution of chain means between the engines instead (a Welch test of the means
# and an F test of the spreads, chains as the units).
#
# Writes only to <outdir> (outside the repository).
# Usage: Rscript --vanilla bench/kblock_runs.R <outdir> <burn-in> <thin> R:<folder> ... lifex:<folder> ...
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]; burnin <- as.numeric(a[2]); thin <- as.numeric(a[3]); srcs <- a[-(1:3)]
chain_means <- function(engine, src, p) {
    if (file.exists(file.path(src, "world.csv"))) {
        w <- fread(file.path(src, "world.csv"))
        return(sapply(sort(unique(w$chain)), function(ch) mean(w[chain == ch & iter > burnin][[p]])))
    }
    chs <- list.files(src, pattern = "^mc[0-9]+$")
    sapply(chs, function(ch) {
        x <- fread(file.path(src, ch, paste0(p, ".txt")), header = FALSE)[[1]]
        mean(x[c(1, seq_len(length(x) - 1) * thin) > burnin])
    })
}
rows <- rbindlist(lapply(srcs, function(s) {
    engine <- sub(":.*", "", s); src <- sub("^[^:]*:", "", s)
    data.table(engine = engine, run = basename(src), chain = seq_along(chain_means(engine, src, "k")),
               k = chain_means(engine, src, "k"), lambda.k = chain_means(engine, src, "lambda.k"))
}))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(rows, file.path(out, "kblock_chain_means.csv"))
for (p in c("k", "lambda.k")) {
    x <- rows[engine == "R"][[p]]; y <- rows[engine == "lifex"][[p]]
    cat(sprintf("\n%s, chain means after burn-in\n  R:     %d chains, mean %.4f, sd %.4f, range %.3f to %.3f\n  lifex: %d chains, mean %.4f, sd %.4f, range %.3f to %.3f\n",
                p, length(x), mean(x), sd(x), min(x), max(x), length(y), mean(y), sd(y), min(y), max(y)))
    cat(sprintf("  Welch test of the means: p = %.3f;  F test of the spreads: p = %.3f\n",
                t.test(x, y)$p.value, var.test(x, y)$p.value))
}
