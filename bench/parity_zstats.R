# Statistical parity of lifex's chains with R bayesLife's (scoping plan, section 6.5): for each
# world and country parameter, the posterior mean, sd and the 2.5 %, 50 % and 97.5 % points of the
# pooled chains after burn-in, compared by
#     z = (R - lifex) / sqrt(MCSE_R^2 + MCSE_lifex^2),
# with Monte Carlo standard errors from coda's effective sample sizes (the mean: sd / sqrt(ESS);
# a quantile q_p: sqrt(p (1 - p) / ESS) / f(q_p), with f a kernel density estimate).
#
# It reads both sets of chains at run time and writes only to <outdir> (keep it outside the
# repository: chains of an HMD run are derived from HMD data).  The table it writes holds the
# z-statistics and summaries of the parameters, not data.
#
# Usage:  Rscript --vanilla bench/parity_zstats.R <reference chains> <lifex chains folder> \
#             <outdir> <burn-in iterations> [<thin>]
# The reference is an R simulation folder (mc1, mc2, ...) or another lifex chains folder (for the
# lifex-against-lifex yardstick); "r_" in the output names the reference.

suppressPackageStartupMessages({ library(coda); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
rsim <- args[1]; lx <- args[2]; out <- args[3]; burnin <- as.numeric(args[4])
thin <- if (length(args) >= 5) as.numeric(args[5]) else 20
dir.create(out, recursive = TRUE, showWarnings = FALSE)

world_names <- c(paste0("Triangle_", 1:4), "k", "z", paste0("lambda_", 1:4), "lambda.k",
                 "lambda.z", "omega")
country_names <- c(paste0("Triangle.c_", 1:4), "k.c", "z.c")

lxw <- fread(file.path(lx, "world.csv"))
lxc <- fread(file.path(lx, "countries.csv"))
chains <- sort(unique(lxw$chain))
codes <- unique(lxc$country_code)

# R's stored draw k (1-based) is iteration 1 for k = 1, else (k - 1) * thin
r_iters <- function(n) c(1, (seq_len(n - 1)) * thin)
read_r <- function(ch, file, ncol) {
    m <- as.matrix(fread(file.path(rsim, paste0("mc", ch), file), header = FALSE))
    stopifnot(ncol(m) == ncol)
    keep <- r_iters(nrow(m)) > burnin
    m[keep, , drop = FALSE]
}
ref_is_lifex <- file.exists(file.path(rsim, "world.csv"))
if (ref_is_lifex) {
    refw <- fread(file.path(rsim, "world.csv")); refc <- fread(file.path(rsim, "countries.csv"))
}
r_world <- lapply(chains, function(ch) {
    if (ref_is_lifex) return(as.matrix(refw[chain == ch & iter > burnin, ..world_names]))
    cbind(read_r(ch, "Triangle.txt", 4), read_r(ch, "k.txt", 1), read_r(ch, "z.txt", 1),
          read_r(ch, "lambda.txt", 4), read_r(ch, "lambda.k.txt", 1), read_r(ch, "lambda.z.txt", 1),
          read_r(ch, "omega.txt", 1))
})
lx_world <- lapply(chains, function(ch) {
    d <- lxw[chain == ch & iter > burnin]
    as.matrix(d[, ..world_names])
})
r_country <- function(code) lapply(chains, function(ch) {
    if (ref_is_lifex)
        return(as.matrix(refc[chain == ch & country_code == code & iter > burnin, ..country_names]))
    cbind(read_r(ch, paste0("Triangle.c_country", code, ".txt"), 4),
          read_r(ch, paste0("k.c_country", code, ".txt"), 1),
          read_r(ch, paste0("z.c_country", code, ".txt"), 1))
})
lx_country <- function(code) lapply(chains, function(ch) {
    d <- lxc[chain == ch & country_code == code & iter > burnin]
    as.matrix(d[, ..country_names])
})

summ <- function(lst, j) {
    x <- lapply(lst, function(m) m[, j])
    v <- unlist(x)
    ess <- sum(sapply(x, function(y) if (sd(y) > 0) effectiveSize(y) else NA_real_))
    s <- sd(v)
    q <- quantile(v, c(0.025, 0.5, 0.975), names = FALSE)
    dens <- density(v)
    f <- approx(dens$x, dens$y, xout = q, rule = 2)$y
    p <- c(0.025, 0.5, 0.975)
    list(mean = mean(v), sd = s, q = q, ess = ess, n = length(v),
         se_mean = s / sqrt(ess), se_q = sqrt(p * (1 - p) / ess) / f)
}
compare <- function(rl, ll, names, kind, code = NA) {
    rbindlist(lapply(seq_along(names), function(j) {
        a <- summ(rl, j); b <- summ(ll, j)
        z <- function(x, y, sx, sy) (x - y) / sqrt(sx^2 + sy^2)
        data.table(kind = kind, country_code = code, parameter = names[j],
                   r_mean = a$mean, lifex_mean = b$mean, r_sd = a$sd, lifex_sd = b$sd,
                   r_ess = a$ess, lifex_ess = b$ess,
                   z_mean = z(a$mean, b$mean, a$se_mean, b$se_mean),
                   z_q025 = z(a$q[1], b$q[1], a$se_q[1], b$se_q[1]),
                   z_q50 = z(a$q[2], b$q[2], a$se_q[2], b$se_q[2]),
                   z_q975 = z(a$q[3], b$q[3], a$se_q[3], b$se_q[3]),
                   sd_ratio = b$sd / a$sd, n_r = a$n, n_lifex = b$n)
    }))
}

res <- rbind(compare(r_world, lx_world, world_names, "world"),
             rbindlist(lapply(codes, function(code)
                 compare(r_country(code), lx_country(code), country_names, "country", code))))
fwrite(res, file.path(out, "parity_zstats.csv"))

zcols <- c("z_mean", "z_q025", "z_q50", "z_q975")
cat("\nWorld parameters (k and lambda.k are reported, not tested):\n")
print(res[kind == "world", c("parameter", "r_mean", "lifex_mean", "r_ess", "lifex_ess", zcols, "sd_ratio"),
          with = FALSE], digits = 4)
cz <- unlist(res[kind == "country", ..zcols])
cat(sprintf("\nCountry parameters: %d z-statistics (%d parameters x 4 summaries)\n", length(cz),
            nrow(res[kind == "country"])))
cat(sprintf("  |z| > 2: %.2f %% (normal: 4.55 %%);  |z| > 3: %.2f %% (normal: 0.27 %%);  max |z| %.2f\n",
            100 * mean(abs(cz) > 2), 100 * mean(abs(cz) > 3), max(abs(cz))))
for (zc in zcols) {
    v <- res[kind == "country"][[zc]]
    kt <- suppressWarnings(ks.test(v, "pnorm"))
    cat(sprintf("  %-7s mean %+.3f  sd %.3f  |z| > 3: %d of %d  KS p = %.3f\n", zc, mean(v), sd(v),
                sum(abs(v) > 3), length(v), kt$p.value))
}
wt <- res[kind == "world" & !(parameter %in% c("k", "lambda.k"))]
cat(sprintf("\nWorld parameters other than k and lambda.k: max |z| = %.2f (pass if <= 4)\n",
            max(abs(unlist(wt[, ..zcols])))))
