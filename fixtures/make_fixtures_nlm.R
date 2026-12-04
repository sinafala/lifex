# Writes the fixtures for lifex's exact port of R's nlm, lgammafn, lm.fit/lm.wfit (LINPACK dqrls
# with R's reference BLAS) and hett's tlm, as bayesLife's gap model uses them.
#
# Run from the repository root:   Rscript --vanilla fixtures/make_fixtures_nlm.R
#
# Needs R 4.5.3 with its reference BLAS, bayesLife 5.3-1 (bayesTFR 7.4-5, wpp2019) and hett 0.3-3.
# Uses only bayesLife's bundled wpp2019 data (CC BY 3.0 IGO) and functions defined here.  Every
# number is written with 17 significant digits.  hett's dof.profile builds an n x n matrix at
# every evaluation, so the full wpp2019 problem (n = 11,900) needs about 2.5 GB and a few minutes.
#
# Files (in fixtures/):
#   nmath_lgamma.csv          R's lgamma and gamma on a grid (x, lgamma, gamma)
#   nlm_tests.csv             nlm on test functions: the result (name, n, minimum, estimate_j,
#                             gradient_j, code, iterations)
#   nlm_tests_evals.csv       every point at which nlm evaluated each test function, in order
#   tlm_small_data.csv        the gap model's equation-1 rows of the first ten wpp2019 countries
#   tlm_small_lm.csv          lm.fit on those rows, and lm.wfit with weights w = 1 + (i mod 7)/10
#   tlm_{small,full}_trace.csv   hett's tlm iteration by iteration (coefficients, dof, logLik)
#   tlm_{small,full}_nlm_evals.csv  every dof at which nlm evaluated dof.profile, with the value
#   tlm_small_vectors.csv     the vectors of the first iteration before nlm (sqResid, sigmaI,
#                             orthoI, randCoef)

suppressPackageStartupMessages({ library(bayesLife); library(hett) })
stopifnot(as.character(packageVersion("bayesLife")) == "5.3.1",
          as.character(packageVersion("hett")) == "0.3.3",
          grepl("libRblas.0.dylib|libRblas.so", sessionInfo()$BLAS))
out <- "fixtures"
if (!dir.exists(out)) stop("run from the repository root")
num <- function(x) ifelse(is.na(x) & !is.nan(x), "NA", sprintf("%.17g", x))
write_fixture <- function(df, path) {
    for (col in names(df)) if (is.numeric(df[[col]]) && !is.integer(df[[col]])) df[[col]] <- num(df[[col]])
    write.csv(df, path, row.names = FALSE, quote = TRUE, na = "NA")
    cat("wrote", path, nrow(df), "rows\n")
}
fx <- function(name) file.path(out, name)

# ---------------------------------------------------------------------------------------------
# lgammafn and gammafn
set.seed(5)
x <- sort(unique(c(seq(0.05, 12, by = 0.05), 0.5, 1, 1.5, 2, 2.5, 10, 10.5, 11, 15.3, 20, 25.75,
                   runif(200, 0.2, 30))))
write_fixture(data.frame(x = x, lgamma = lgamma(x), gamma = gamma(x)), fx("nmath_lgamma.csv"))

# ---------------------------------------------------------------------------------------------
# nlm on test functions, every evaluation recorded
tests <- list(
    rosenbrock = list(f = function(x) 100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2, p = c(-1.2, 1)),
    quad3 = list(f = function(x) 0.5 * (4 * x[1] * x[1] + 3 * x[2] * x[2] + 2 * x[3] * x[3] +
                                        2 * x[1] * x[2] + x[1] * x[3] + 0.4 * x[2] * x[3]) -
                     (x[1] + 2 * x[2] - x[3]), p = c(1, -1, 0.5)),
    logsq = list(f = function(x) 100 * log(x[1])^2, p = 3),
    at_min = list(f = function(x) (x[1] - 1)^2, p = 1),
    kink = list(f = function(x) abs(x[1] - 0.3) + 0.1 * x[1]^2, p = 1),
    expo = list(f = function(x) exp(x[1]) - 2 * x[1] + 0.5 * x[2]^4 + x[1] * x[2], p = c(2, 1)),
    # the line search fails with forward differences and succeeds with central ones
    central = list(f = function(x) abs(x[1] - 1), p = 1),
    # the line search fails with central differences too: code 3
    code3 = list(f = function(x) abs(x[1] - 1) + 0.5 * abs(x[1] - 1.0000001), p = 1.00000005),
    # a step to a non-finite point: R stops with "non-finite value supplied by 'nlm'"
    nonfinite = list(f = function(x) abs(x[1] - 1) + abs(x[2] + x[1] - 2), p = c(1.2, 0.9))
)
res_rows <- list(); ev_rows <- list()
for (nm in names(tests)) {
    t <- tests[[nm]]
    evals <- list()
    g <- function(x) { v <- t$f(x); evals[[length(evals) + 1]] <<- c(x, v); v }
    r <- tryCatch(suppressWarnings(nlm(g, t$p)), error = function(e) list(error = conditionMessage(e)))
    n <- length(t$p)
    if (!is.null(r$error)) r <- list(minimum = NA_real_, code = NA_integer_, iterations = NA_integer_,
                                     estimate = rep(NA_real_, n), gradient = rep(NA_real_, n), error = r$error)
    row <- data.frame(name = nm, n = n, minimum = r$minimum, code = r$code, iterations = r$iterations,
                      error = if (is.null(r$error)) "" else r$error)
    for (j in 1:3) {
        row[[paste0("estimate", j)]] <- if (j <= n) r$estimate[j] else NA_real_
        row[[paste0("gradient", j)]] <- if (j <= n) r$gradient[j] else NA_real_
        row[[paste0("start", j)]] <- if (j <= n) t$p[j] else NA_real_
    }
    res_rows[[nm]] <- row
    m <- do.call(rbind, evals)
    ev <- data.frame(name = nm, k = seq_len(nrow(m)))
    for (j in 1:3) ev[[paste0("x", j)]] <- if (j <= n) m[, j] else NA_real_
    ev$f <- m[, n + 1]
    ev_rows[[nm]] <- ev
}
write_fixture(do.call(rbind, res_rows), fx("nlm_tests.csv"))
write_fixture(do.call(rbind, ev_rows), fx("nlm_tests_evals.csv"))

# ---------------------------------------------------------------------------------------------
# The gap model's equation 1 on wpp2019, built as e0.jmale.estimate builds it
gsim <- tempfile()
gm <- run.e0.mcmc(sex = "F", nr.chains = 1, iter = 3, thin = 1, output.dir = gsim, annual = TRUE,
                  wpp.year = 2019, start.year = 1950, present.year = 2020, seed = 21,
                  parallel = FALSE, verbose = FALSE)
eq1_data <- function(countries.index) {
    e0f.data <- bayesTFR::get.data.matrix(gm$meta)[, countries.index]
    e0m.data <- bayesLife:::get.wpp.e0.data.for.countries(gm$meta, sex = "M")$e0.matrix[, countries.index]
    Tm <- dim(e0f.data)[1] - 1
    G <- e0f.data - e0m.data
    first.year <- max(1953, as.integer(rownames(e0f.data)[1]))
    e0F <- as.numeric(e0f.data[2:(Tm + 1), ])
    data <- data.frame(G = as.numeric(G[2:nrow(G), ]),
                       e0.1953 = rep(e0f.data[as.character(first.year), ], each = Tm),
                       Gprev = as.numeric(G[1:Tm, ]), e0 = e0F, e0d75 = pmax(0, e0F - 75))
    non.missing <- apply(data, 1, function(x) all(!is.na(x)))
    data[non.missing & e0F <= 83, ]
}
n_est <- bayesTFR::get.nrest.countries(gm$meta)

# hett 0.3-3's tlm(G ~ ., estDof = TRUE, start = list(dof = 2)) for sform = ~1, line for line,
# recording every iteration and every evaluation of dof.profile.  It must give hett's result.
tlm_traced <- function(d) {
    X <- model.matrix(G ~ ., d); y <- d$G; Z <- matrix(1, nrow(d), 1)
    initFit <- lm.fit(X, y, method = "qr")
    fixedCoef <- coef(initFit)
    sqResid <- resid(initFit)^2
    dispFamily <- Gamma(link = "log")
    dispFit <- lm.fit(Z, dispFamily$linkfun((sqResid + (sqResid == 0)/6)))
    zLambda <- dispFit$fitted.values
    dispCoef <- coef(dispFit)
    sigmaI <- dispFamily$linkinv(zLambda)
    dof <- 2
    randCoef <- (dof + 1)/(dof + sqResid/sigmaI)
    n <- length(y); epsilon <- 1e-07; maxit <- 50; iter <- 0
    const <- -n * lgamma(1/2) - n * lgamma(dof/2) - (n/2) * log(dof) + n * lgamma((dof + 1)/2)
    logLik <- const - (sum(log(sigmaI)))/2 - sum(((dof + 1)/2) * (log(1 + (sqResid/sigmaI)/dof)))
    logLikTemp <- logLik + 1
    orthoComp <- apply(crossprod(solve(crossprod(Z)), t(Z)), 1, sum)
    trace <- list(data.frame(iter = 0, dof = dof, logLik = logLik, b1 = fixedCoef[1], b2 = fixedCoef[2],
                             b3 = fixedCoef[3], b4 = fixedCoef[4], b5 = fixedCoef[5], lambda = dispCoef[1],
                             nlm_minimum = NA_real_, nlm_gradient = NA_real_, nlm_code = NA_integer_,
                             nlm_iterations = NA_integer_, sum_sq = sum(sqResid), sum_sigma = sum(sigmaI)))
    evals <- list(); vectors <- NULL
    while (abs(logLik - logLikTemp) > epsilon && iter < maxit) {
        mscale <- (dof + 1)/(dof + 3)
        meanY <- (y - X %*% fixedCoef) * (randCoef/mscale) + crossprod(t(X), fixedCoef)
        meanFit <- lm.wfit(X, meanY, rep(mscale, length(y))/sigmaI, method = "qr")
        fixedCoef <- coef(meanFit)
        sqResid <- (as.vector(y - crossprod(t(X), fixedCoef)))^2
        tscale <- (1 - 3/(dof + 3))
        scale <- (1/tscale)
        dispY <- scale * (((sqResid * randCoef)/sigmaI) - rep(1, length(y))) + crossprod(t(Z), dispCoef)
        dispFit <- lm.wfit(Z, dispY, rep(tscale, length(y)), method = "qr")
        dispCoef <- coef(dispFit)
        sigmaI <- dispFamily$linkinv(dispFit$fitted.values)
        orthoI <- as.vector(sigmaI/exp(Z %*% (orthoComp * (2 * (log(dof) - log(dof + 1))))))
        randCoef <- (dof + 1)/(dof + sqResid/sigmaI)
        logLikTemp <- logLik
        if (iter == 0) vectors <- data.frame(i = seq_along(sqResid), sqResid = sqResid, sigmaI = sigmaI,
                                             orthoI = orthoI, randCoef = randCoef)
        it <- iter + 1
        prof <- function(dof, ...) {
            v <- hett:::dof.profile(dof, ...)
            evals[[length(evals) + 1]] <<- data.frame(iter = it, k = length(evals) + 1, dof = dof, f = v)
            v
        }
        opt <- suppressWarnings(nlm(prof, dof, n = n, sqResid = sqResid, orthoI = orthoI, X = X, Z = Z))
        dof <- opt$estimate
        logLik <- -opt$minimum
        iter <- iter + 1
        trace[[length(trace) + 1]] <- data.frame(iter = iter, dof = dof, logLik = logLik, b1 = fixedCoef[1],
            b2 = fixedCoef[2], b3 = fixedCoef[3], b4 = fixedCoef[4], b5 = fixedCoef[5], lambda = dispCoef[1],
            nlm_minimum = opt$minimum, nlm_gradient = opt$gradient, nlm_code = opt$code,
            nlm_iterations = opt$iterations, sum_sq = sum(sqResid), sum_sigma = sum(sigmaI))
    }
    # the evaluations are numbered within each iteration
    ev <- do.call(rbind, evals)
    ev$k <- ave(ev$k, ev$iter, FUN = seq_along)
    list(trace = do.call(rbind, trace), evals = ev, vectors = vectors,
         coef = fixedCoef, lambda = dispCoef[[1]], dof = dof, logLik = logLik)
}

small <- eq1_data(1:10)
write_fixture(small, fx("tlm_small_data.csv"))
Xs <- model.matrix(G ~ ., small)
lf <- lm.fit(Xs, small$G)
ws <- 1 + (seq_len(nrow(small)) %% 7) / 10
lw <- lm.wfit(Xs, small$G, ws)
write_fixture(data.frame(i = seq_len(nrow(small)), fit_resid = lf$residuals, fit_fitted = lf$fitted.values,
                         wfit_resid = lw$residuals, wfit_fitted = lw$fitted.values,
                         fit_coef = c(lf$coefficients, rep(NA, nrow(small) - 5)),
                         wfit_coef = c(lw$coefficients, rep(NA, nrow(small) - 5))),
              fx("tlm_small_lm.csv"))
ts <- tlm_traced(small)
hs <- suppressWarnings(tlm(G ~ ., data = small, estDof = TRUE, start = list(dof = 2)))
stopifnot(identical(unname(ts$coef), unname(hs$loc.fit$coefficients)),
          identical(ts$lambda, unname(hs$scale.fit$coefficients[1])), identical(ts$dof, hs$dof))
write_fixture(ts$trace, fx("tlm_small_trace.csv"))
write_fixture(ts$evals, fx("tlm_small_nlm_evals.csv"))
write_fixture(ts$vectors, fx("tlm_small_vectors.csv"))

full <- eq1_data(1:n_est)
tf <- tlm_traced(full)
est <- e0.jmale.estimate(gm)
stopifnot(identical(unname(tf$coef), unname(est$eq1$coefficients)), identical(tf$dof, est$eq1$dof),
          identical(sqrt(exp(tf$lambda)), est$eq1$sigma))
write_fixture(tf$trace, fx("tlm_full_trace.csv"))
write_fixture(tf$evals, fx("tlm_full_nlm_evals.csv"))
unlink(gsim, recursive = TRUE)
writeLines(capture.output(sessionInfo()), fx("sessionInfo_nlm.txt"))
