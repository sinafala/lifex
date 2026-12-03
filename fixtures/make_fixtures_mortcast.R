# Writes lifex's MortCast test fixtures (files mortcast_*.csv) from the installed R packages.
#
# Run from the repository root:   Rscript --vanilla fixtures/make_fixtures_mortcast.R
#
# Needs MortCast 2.8-0 and wpp2019 1.1-1 (R 4.5.3).  Data: wpp2019's abridged death rates and e0
# projections (United Nations Population Division, World Population Prospects 2019, CC BY 3.0
# IGO), MortCast's own model life tables (MLTlookup, MLT1Ylookup) and synthetic single-year
# schedules made here from fixed formulas with a fixed seed.  Every number is written with 17
# significant digits, so that it reads back into exactly the same double.
#
# Files (CSV, in fixtures/):
#   mortcast_lt.csv           life.table() (C LifeTable): every column, single-year and abridged,
#                             both a0 rules, the three sexes, one table truncated at open.age
#   mortcast_finish_bx.csv    MortCast:::.finish.bx() on hand-made b_x with zeros and negatives
#   mortcast_inputs.csv       the rate matrices of the Lee-Carter cases (case, sex, age, period, mx)
#   mortcast_lc_age.csv       lileecarter.estimate(): a_x and b_x of each sex, the coherent and the
#                             ultimate b_x, per case and ax.index
#   mortcast_lc_period.csv    the same: k_t of each sex
#   mortcast_rotate.csv       rotate.leecarter() at a grid of e0 (every regime and both edges)
#   mortcast_targets.csv      the e0 targets of the projection cases, the k ranges (.kranges) and
#                             the e0 reached in MortCast's life table (colSums of Lx)
#   mortcast_pred.csv         mortcast(keep.lt = TRUE): mx per sex, period and age
#   mortcast_pred_lt.csv      the same: Lx, lx and sr (seven of the cases)
#   mortcast_errors.csv       the errors R gives for a zero, a missing and a negative rate
#   sessionInfo_mortcast.txt  the R session

suppressPackageStartupMessages(library(MortCast))
stopifnot(as.character(packageVersion("MortCast")) == "2.8.0",
          as.character(packageVersion("wpp2019")) == "1.1.1",
          as.character(getRversion()) == "4.5.3")
out <- "fixtures"
if (!dir.exists(out)) stop("run from the repository root")

num <- function(x) ifelse(is.na(x) & !is.nan(x), "NA", sprintf("%.17g", x))
write_fixture <- function(df, path) {
    for (col in names(df)) if (is.numeric(df[[col]]) && !is.integer(df[[col]])) df[[col]] <- num(df[[col]])
    write.csv(df, path, row.names = FALSE, quote = TRUE, na = "NA")
    cat("wrote", path, nrow(df), "rows\n")
}
fx <- function(name) file.path(out, name)

data(mxM, mxF, e0Fproj, e0Mproj, package = "wpp2019")
data(MLTlookup, MLT1Ylookup, package = "MortCast")

# ---------------------------------------------------------------------------------------------
# Synthetic single-year schedules: Makeham + Gompertz + a childhood term, drifting over the
# periods, male above female, with optional rising young-adult and infant mortality (which give
# b_x below zero) and a little multiplicative noise.
set.seed(20261203)
age1 <- 0:100
synth <- function(nt, scale, drift, hump = 0, infant = -0.04, early_rise = FALSE, noise = 0.02) {
    m <- sapply(0:(nt - 1), function(t) {
        m <- 0.0004 * exp(-0.01 * t) + scale * exp(-10.2 + 0.095 * age1) * exp(-drift * t) +
            0.002 * exp(-0.6 * age1) * exp(-0.03 * t) + hump * exp(-((age1 - 25) / 6)^2) * (1 + 0.03 * t)
        m[1] <- 0.02 * sqrt(scale) * exp(infant * t)
        if (early_rise) m[2] <- 0.003 * exp(0.02 * t)
        m
    })
    m <- m * exp(matrix(rnorm(length(m), sd = noise), nrow(m)))
    dimnames(m) <- list(age1, 1990 + 0:(nt - 1))
    m
}

# ---------------------------------------------------------------------------------------------
# Life tables
lt_rows <- list()
add_lt <- function(case, mx, sex, abridged, a0rule, open.age = 130) {
    lt <- life.table(mx, sex = sex, abridged = abridged, a0rule = a0rule, open.age = open.age)
    lt_rows[[length(lt_rows) + 1]] <<- data.frame(
        case = case, sex = sex, abridged = abridged, a0rule = a0rule, open_age = open.age,
        row = seq_len(nrow(lt)) - 1L, age = lt$age, mx_in = mx[seq_len(nrow(lt))], mx = lt$mx,
        qx = lt$qx, lx = lt$lx, dx = lt$dx, Lx = lt$Lx, sx = lt$sx, Tx = lt$Tx, ex = lt$ex, ax = lt$ax,
        e0_sum = sum(lt$Lx))
}
# single years: infant rates on both sides of every a0 break point (0.01724, 0.0230, 0.06891,
# 0.08307, 0.107)
base1 <- synth(1, 1, 0)[, 1]
for (m0 in c(0.003, 0.015, 0.02, 0.05, 0.075, 0.09, 0.12, 0.2)) {
    mx <- base1
    mx[1] <- m0
    for (sex in c("male", "female", "total")) for (rule in c("ak", "cd"))
        add_lt(sprintf("synth1y_m0_%g", m0), mx, sex, FALSE, rule)
}
pick_e0 <- function(tab, type, sex, lo, hi, n) {
    e <- sort(unique(tab$e0[tab$type == type & tab$sex == sex]))
    e <- e[e >= lo & e <= hi]
    e[unique(round(seq(1, length(e), length.out = n)))]
}
mlt_matrix <- function(tab, type, sex, levels) {
    m <- sapply(levels, function(e) tab$mx[tab$type == type & tab$sex == sex & tab$e0 == e])
    rownames(m) <- tab$age[tab$type == type & tab$sex == sex & tab$e0 == levels[1]]
    m
}
for (type in c("CD_West", "UN_South_Asian")) {
    for (s in 1:2) {
        sex <- c("male", "female")[s]
        lev <- pick_e0(MLT1Ylookup, type, s, 30, 95, 3)
        for (e in lev) add_lt(sprintf("mlt1y_%s_%g", type, round(e, 2)),
                              mlt_matrix(MLT1Ylookup, type, s, e)[, 1], sex, FALSE, "ak")
        lev <- pick_e0(MLTlookup, type, s, 30, 95, 3)
        for (e in lev) {
            mx <- mlt_matrix(MLTlookup, type, s, e)[, 1]
            add_lt(sprintf("mlt5y_%s_%g", type, round(e, 2)), mx, sex, TRUE, "ak")
            add_lt(sprintf("mlt5y_%s_%g", type, round(e, 2)), mx, sex, TRUE, "cd")
        }
    }
}
mx_tr <- mlt_matrix(MLTlookup, "CD_West", 2, pick_e0(MLTlookup, "CD_West", 2, 70, 71, 1))[, 1]
add_lt("mlt5y_trunc100", mx_tr, "female", TRUE, "ak")
add_lt("mlt5y_trunc100", mx_tr, "female", TRUE, "ak", open.age = 100)
for (cty in c("Brazil", "Japan", "Mali")) for (per in c("1950-1955", "2015-2020")) {
    add_lt(sprintf("wpp_%s_%s", cty, per), subset(mxF, name == cty)[[per]], "female", TRUE, "ak")
    add_lt(sprintf("wpp_%s_%s", cty, per), subset(mxM, name == cty)[[per]], "male", TRUE, "ak")
}
write_fixture(do.call(rbind, lt_rows), fx("mortcast_lt.csv"))

# ---------------------------------------------------------------------------------------------
# .finish.bx on hand-made vectors
fb <- list(
    a = c(-0.1, -0.2, 0.3, -0.1, -0.05, 0.2, 0, 0.1, -0.3, 0),
    b = c(0.01, 0.02, -0.01, -0.02, -0.03, 0.05, 0.04, 0, 0, 0.02),
    c = c(0, 0.1, 0.2, 0.3, 0, 0.1, -0.1, 0.4, 0.2, 0.1),
    d = c(0.2, 0.1, 0.05, 0.02, 0.01, 0.03, 0.04, 0.05, 0.06, 0.07))
write_fixture(do.call(rbind, lapply(names(fb), function(k)
    data.frame(case = k, i = seq_along(fb[[k]]) - 1L, input = fb[[k]], output = MortCast:::.finish.bx(fb[[k]])))),
    fx("mortcast_finish_bx.csv"))

# ---------------------------------------------------------------------------------------------
# Lee-Carter cases: (male, female) rate matrices
cases <- list()
cases$synth <- list(m = synth(30, 1.35, 0.012), f = synth(30, 1, 0.014), nx = 1)
cases$rising <- list(m = synth(25, 1.4, 0.01, hump = 0.0015, infant = 0.01, early_rise = TRUE),
                     f = synth(25, 1, 0.012, hump = 0.0005, infant = 0.01, early_rise = TRUE), nx = 1)
# The example of MortCast issue #7: b_x close to zero from age 30, so e0 has a ceiling.
mx0 <- 0.004 + exp(-9.5 + 0.09 * age1); mx0[1] <- 0.08; mx0[2:5] <- 0.01
mk7 <- function(scale) sapply(1:30, function(t) scale * mx0 * exp(-ifelse(age1 < 30, 0.03, 1e-5) * t))
cases$issue7 <- list(m = mk7(1.3), f = mk7(1), nx = 1)
dimnames(cases$issue7$m) <- dimnames(cases$issue7$f) <- list(age1, 1991:2020)
mlt_case <- function(tab, type) {
    lev_f <- pick_e0(tab, type, 2, 55, 80, 6)
    lev_m <- pick_e0(tab, type, 1, 52, 76, 6)
    list(m = mlt_matrix(tab, type, 1, lev_m), f = mlt_matrix(tab, type, 2, lev_f))
}
cases$mlt1y <- c(mlt_case(MLT1Ylookup, "CD_West"), nx = 1)
cases$mlt5y <- c(mlt_case(MLTlookup, "CD_West"), nx = 5)
hist <- 4:17                                     # the columns 1950-1955 ... 2015-2020
wpp_case <- function(cty) {
    m <- as.matrix(subset(mxM, name == cty)[, hist]); f <- as.matrix(subset(mxF, name == cty)[, hist])
    rownames(m) <- rownames(f) <- subset(mxM, name == cty)$age
    list(m = m, f = f, nx = 5)
}
for (cty in c("Brazil", "Japan", "South Africa", "Russian Federation")) cases[[paste0("wpp_", gsub(" ", "_", cty))]] <- wpp_case(cty)

inputs <- do.call(rbind, lapply(names(cases), function(k) do.call(rbind, lapply(c("male", "female"), function(s) {
    m <- cases[[k]][[substr(s, 1, 1)]]
    data.frame(case = k, sex = s, age = as.integer(rep(rownames(m), ncol(m))),
               period = rep(seq_len(ncol(m)) - 1L, each = nrow(m)), mx = as.vector(m))
}))))
write_fixture(inputs, fx("mortcast_inputs.csv"))

lc_age <- list(); lc_per <- list(); lcs <- list()
for (k in names(cases)) for (axi in c("last", "all")) {
    cs <- cases[[k]]
    lc <- if (axi == "last") lileecarter.estimate(cs$m, cs$f, nx = cs$nx, ax.index = ncol(cs$m))
          else lileecarter.estimate(cs$m, cs$f, nx = cs$nx)
    lcs[[paste(k, axi)]] <- lc
    lc_age[[length(lc_age) + 1]] <- data.frame(case = k, ax_index = axi, age = lc$ages, nx = lc$nx,
        ax_f = lc$female$ax, ax_m = lc$male$ax, sexbx_f = lc$female$sex.bx, sexbx_m = lc$male$sex.bx,
        bx = lc$bx, ubx = lc$ultimate.bx)
    lc_per[[length(lc_per) + 1]] <- data.frame(case = k, ax_index = axi, period = seq_along(lc$female$kt) - 1L,
        kt_f = lc$female$kt, kt_m = lc$male$kt)
}
write_fixture(do.call(rbind, lc_age), fx("mortcast_lc_age.csv"))
write_fixture(do.call(rbind, lc_per), fx("mortcast_lc_period.csv"))

# ---------------------------------------------------------------------------------------------
# Rotation at a grid of e0
egrid <- c(0, 40, 79.99, 80, 80.25, 85, 91, 97.5, 101.99, 102, 110, 9998)
rot <- do.call(rbind, lapply(c("synth last", "mlt5y all", "wpp_Japan last"), function(k) {
    lc <- lcs[[k]]
    B <- rotate.leecarter(lc$bx, lc$ultimate.bx, egrid)
    data.frame(case = k, e0 = rep(egrid, each = nrow(B)), age = rep(lc$ages, length(egrid)), bxt = as.vector(B))
}))
write_fixture(rot, fx("mortcast_rotate.csv"))

# ---------------------------------------------------------------------------------------------
# Projections: (Lee-Carter case, ax.index, targets, rotate, a0rule, constrain.all.ages)
lin <- function(a, b, n) seq(a, b, length.out = n)
wpp_e0 <- function(cty) list(f = as.numeric(subset(e0Fproj, name == cty)[-(1:2)]),
                             m = as.numeric(subset(e0Mproj, name == cty)[-(1:2)]))
e_syn_f <- lin(74, 108, 35); e_syn_m <- e_syn_f - 4.5; e_syn_m[c(3, 17, 30)] <- e_syn_f[c(3, 17, 30)] + 0.7
proj <- list(
    p_synth_rot = list(lc = "synth last", f = e_syn_f, m = e_syn_m, rotate = TRUE, a0 = "ak", all = FALSE),
    p_synth_mean_norot = list(lc = "synth all", f = e_syn_f, m = e_syn_m, rotate = FALSE, a0 = "ak", all = FALSE),
    p_synth_cd_all = list(lc = "synth last", f = e_syn_f, m = e_syn_m, rotate = TRUE, a0 = "cd", all = TRUE),
    p_low = list(lc = "synth last", f = c(5, 12, 18, 25, 40), m = c(4, 10, 16, 24, 38), rotate = TRUE, a0 = "ak", all = FALSE),
    p_rising = list(lc = "rising last", f = lin(70, 95, 20), m = lin(65, 91, 20), rotate = TRUE, a0 = "ak", all = FALSE),
    p_issue7 = list(lc = "issue7 last", f = lin(55, 75, 21), m = lin(51, 71, 21), rotate = TRUE, a0 = "ak", all = FALSE),
    p_mlt1y = list(lc = "mlt1y last", f = lin(70, 104, 18), m = lin(66, 99, 18), rotate = TRUE, a0 = "ak", all = FALSE),
    p_mlt5y = list(lc = "mlt5y last", f = lin(70, 104, 18), m = lin(66, 99, 18), rotate = TRUE, a0 = "ak", all = FALSE),
    p_mlt5y_all = list(lc = "mlt5y all", f = lin(70, 104, 18), m = lin(66, 99, 18), rotate = TRUE, a0 = "ak", all = TRUE))
for (cty in c("Brazil", "Japan", "South_Africa", "Russian_Federation")) {
    e <- wpp_e0(gsub("_", " ", cty))
    proj[[paste0("p_wpp_", cty)]] <- list(lc = paste0("wpp_", cty, " last"), f = e$f, m = e$m, rotate = TRUE,
                                          a0 = "ak", all = FALSE)
}
proj$p_wpp_Japan_mean <- list(lc = "wpp_Japan all", f = wpp_e0("Japan")$f, m = wpp_e0("Japan")$m,
                              rotate = TRUE, a0 = "ak", all = FALSE)

# the life-table columns (keep.lt = TRUE) of a few cases only, to keep the fixtures small
keep_lt <- c("p_synth_rot", "p_synth_cd_all", "p_low", "p_issue7", "p_mlt1y", "p_mlt5y_all", "p_wpp_South_Africa")
targets <- list(); pred_mx <- list(); pred_lt <- list()
for (p in names(proj)) {
    pp <- proj[[p]]
    lc <- lcs[[pp$lc]]
    pr <- mortcast(pp$m, pp$f, lc, rotate = pp$rotate, keep.lt = TRUE, constrain.all.ages = pp$all, a0rule = pp$a0)
    B <- if (pp$rotate) rotate.leecarter(lc$bx, lc$ultimate.bx, (pp$f + pp$m) / 2) else
        matrix(lc$bx, nrow = length(lc$bx), ncol = length(pp$f))
    axt <- function(s) matrix(lc[[s]]$ax, nrow = nrow(B), ncol = length(pp$f))
    kr <- MortCast:::.kranges(B, axt("male"), axt("female"))
    targets[[p]] <- data.frame(case = p, lc = pp$lc, rotate = pp$rotate, a0rule = pp$a0, constrain_all = pp$all,
        period = seq_along(pp$f) - 1L, e0f = pp$f, e0m = pp$m,
        kl_f = kr$female$kl, ku_f = kr$female$ku, kl_m = kr$male$kl, ku_m = kr$male$ku,
        reached_f = colSums(pr$female$Lx), reached_m = colSums(pr$male$Lx))
    for (s in c("female", "male")) {
        m <- pr[[s]]$mx
        pred_mx[[length(pred_mx) + 1]] <- data.frame(case = p, sex = s, period = rep(seq_len(ncol(m)) - 1L, each = nrow(m)),
            row = rep(seq_len(nrow(m)) - 1L, ncol(m)), mx = as.vector(m))
        L <- pr[[s]]$Lx
        if (p %in% keep_lt) pred_lt[[length(pred_lt) + 1]] <- data.frame(case = p, sex = s, period = rep(seq_len(ncol(L)) - 1L, each = nrow(L)),
            row = rep(seq_len(nrow(L)) - 1L, ncol(L)), Lx = as.vector(L), lx = as.vector(pr[[s]]$lx),
            sr = as.vector(pr[[s]]$sr))
    }
}
write_fixture(do.call(rbind, targets), fx("mortcast_targets.csv"))
write_fixture(do.call(rbind, pred_mx), fx("mortcast_pred.csv"))
write_fixture(do.call(rbind, pred_lt), fx("mortcast_pred_lt.csv"))

# ---------------------------------------------------------------------------------------------
# Errors (MortCast issue #9): a zero, a missing and a negative rate (age 10, the 5th period)
err <- function(case, f) data.frame(case = case, message = tryCatch({ f(); "no error" },
                                                                    error = function(e) conditionMessage(e)))
bad <- function(v) { m <- cases$synth$f; m[11, 5] <- v; m }
write_fixture(rbind(
    err("zero", function() lileecarter.estimate(cases$synth$m, bad(0), nx = 1, ax.index = 30)),
    err("missing", function() lileecarter.estimate(cases$synth$m, bad(NA), nx = 1, ax.index = 30)),
    err("negative", suppressWarnings(function() lileecarter.estimate(cases$synth$m, bad(-1e-4), nx = 1, ax.index = 30))),
    err("zero_mean", function() lileecarter.estimate(cases$synth$m, bad(0), nx = 1))),
    fx("mortcast_errors.csv"))

writeLines(capture.output(sessionInfo()), fx("sessionInfo_mortcast.txt"))
cat("done\n")
