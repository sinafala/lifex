# How much the chains of each engine disagree among themselves, beside how much the engines
# disagree: per-chain means of every world and country parameter after burn-in, Gelman-Rubin
# R-hat within R's chains, within lifex's and over all six, and a z-statistic of the engines'
# difference whose standard error comes from the spread of the chain means (it captures slow
# modes that per-parameter effective sample sizes miss, but has few degrees of freedom).
#
# Writes only to <outdir> (outside the repository).
# Usage: Rscript --vanilla bench/parity_chains.R <R simulation folder> <lifex chains folder> \
#            <outdir> <burn-in iterations> [<thin>]
suppressPackageStartupMessages({ library(coda); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
rsim <- args[1]; lx <- args[2]; out <- args[3]; burnin <- as.numeric(args[4])
thin <- if (length(args) >= 5) as.numeric(args[5]) else 20
world_names <- c(paste0("Triangle_", 1:4), "k", "z", paste0("lambda_", 1:4), "lambda.k", "lambda.z", "omega")
country_names <- c(paste0("Triangle.c_", 1:4), "k.c", "z.c")
lxw <- fread(file.path(lx, "world.csv")); lxc <- fread(file.path(lx, "countries.csv"))
chains <- sort(unique(lxw$chain)); codes <- unique(lxc$country_code)
read_r <- function(ch, file) {
    m <- as.matrix(fread(file.path(rsim, paste0("mc", ch), file), header = FALSE))
    m[c(1, seq_len(nrow(m) - 1) * thin) > burnin, , drop = FALSE]
}
rw <- lapply(chains, function(ch) cbind(read_r(ch, "Triangle.txt"), read_r(ch, "k.txt"), read_r(ch, "z.txt"),
    read_r(ch, "lambda.txt"), read_r(ch, "lambda.k.txt"), read_r(ch, "lambda.z.txt"), read_r(ch, "omega.txt")))
lw <- lapply(chains, function(ch) as.matrix(lxw[chain == ch & iter > burnin, ..world_names]))
rhat <- function(lst) gelman.diag(mcmc.list(lapply(lst, function(x) mcmc(as.matrix(x)))), autoburnin = FALSE)$psrf[, 1]
one <- function(rl, ll, names, kind, code = NA) {
    rbindlist(lapply(seq_along(names), function(j) {
        rm <- sapply(rl, function(m) mean(m[, j])); lm <- sapply(ll, function(m) mean(m[, j]))
        se <- sqrt(var(rm) / length(rm) + var(lm) / length(lm))
        data.table(kind = kind, country_code = code, parameter = names[j],
                   r_chain_means = paste(signif(rm, 5), collapse = " "),
                   lifex_chain_means = paste(signif(lm, 5), collapse = " "),
                   rhat_r = rhat(lapply(rl, function(m) m[, j])), rhat_lifex = rhat(lapply(ll, function(m) m[, j])),
                   rhat_all6 = rhat(c(lapply(rl, function(m) m[, j]), lapply(ll, function(m) m[, j]))),
                   z_between = (mean(rm) - mean(lm)) / se)
    }))
}
res <- one(rw, lw, world_names, "world")
for (code in codes) {
    rc <- lapply(chains, function(ch) cbind(read_r(ch, paste0("Triangle.c_country", code, ".txt")),
        read_r(ch, paste0("k.c_country", code, ".txt")), read_r(ch, paste0("z.c_country", code, ".txt"))))
    lc <- lapply(chains, function(ch) as.matrix(lxc[chain == ch & country_code == code & iter > burnin, ..country_names]))
    res <- rbind(res, one(rc, lc, country_names, "country", code))
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(res, file.path(out, "parity_chains.csv"))
print(res[kind == "world", .(parameter, r_chain_means, lifex_chain_means, rhat_r, rhat_lifex, rhat_all6, z_between)], digits = 4)
print(res[kind == "country", .(rhat_r_max = max(rhat_r), rhat_lifex_max = max(rhat_lifex), rhat_all6_max = max(rhat_all6),
                               rhat_all6_median = median(rhat_all6), sd_z_between = sd(z_between),
                               n_abs_z_between_gt3 = sum(abs(z_between) > 3)), by = parameter], digits = 4)
