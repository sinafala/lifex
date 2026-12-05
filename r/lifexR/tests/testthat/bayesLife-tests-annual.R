# bayesLife 5.3-1's own tests of its runs (tests/test_functions.R; Hana Sevcikova, Adrian
# Raftery and Jennifer Chunn; GPL-3), in annual versions.  Each function is bayesLife's, with
# these changes only, each marked '# lifexR' where it is made:
#
# * annual = TRUE in every run.e0.mcmc call (bayesLife's tests use the five-year default);
# * the assertions that count five-year periods count years instead (the value bayesLife's own
#   annual run gives: these functions pass under bayesLife::, see test-bayesLife-tests.R);
# * prints and start.test/test.ok calls removed; parallel runs (snowFT) left out.
#
# Sourced by test-bayesLife-tests.R, which runs each with lifexR and, for comparison, bayesLife.

# lifexR: an annual e0 file in bayesLife's my.e0.file layout for `codes`: wpp2019's e0 of `sex`
# (five-year periods) interpolated linearly between the periods' middle years, 1950-2019, as an
# annual user file must give them; with `last.observed`, that column too.
annual.e0.file <- function(codes, names = NULL, last.observed = NULL, new.code = NULL,
                           sex = "F", include.code = NULL) {
    e <- new.env()
    ds <- paste0("e0", sex)
    utils::data(list = ds, package = "wpp2019", envir = e)
    e0 <- e[[ds]]
    per <- grep("^[0-9]{4}-[0-9]{4}$", colnames(e0), value = TRUE)
    mid <- as.integer(substr(per, 1, 4)) + 3
    years <- 1950:2019
    rows <- e0[match(codes, e0$country_code), ]
    vals <- t(apply(as.matrix(rows[, per]), 1, function(v) stats::approx(mid, v, years, rule = 2)$y))
    df <- data.frame(country_code = if (is.null(new.code)) codes else new.code,
                     name = if (is.null(names)) as.character(rows$name) else names)
    if (!is.null(include.code)) df$include_code <- include.code
    if (!is.null(last.observed)) df$last.observed <- last.observed
    df <- data.frame(df, matrix(vals, nrow = length(codes), dimnames = list(NULL, years)),
                     check.names = FALSE)
    f <- tempfile()
    utils::write.table(df, f, sep = "\t", row.names = FALSE)
    f
}

annual.test.run.annual.simulation <- function(wpp.year = 2019) {
    # bayesLife's test.run.annual.simulation, unchanged
    sim.dir <- tempfile()
    m <- run.e0.mcmc(iter = 5, nr.chains = 2, thin = 1, output.dir = sim.dir,
                     annual = TRUE, present.year = 2018, wpp.year = wpp.year)
    stopifnot(get.total.iterations(m$mcmc.list, 0) == 10)
    stopifnot(all(1953:2018 %in% rownames(m$meta$e0.matrix)))
    countries <- c(900, 908)
    m <- run.e0.mcmc.extra(sim.dir = sim.dir, countries = countries, burnin = 0)
    stopifnot(countries %in% m$meta$regions$country_code)
    pred <- e0.predict(m, burnin=1, verbose = FALSE)
    spred <- summary(pred)
    tbl <- e0.trajectories.table(pred, "Japan")
    stopifnot(spred$nr.traj == 8)
    stopifnot(all(2019:2100 %in% spred$projection.years))
    stopifnot(all(c(908, 900) %in% get.countries.table(pred)$code))
    mpred <- get.e0.jmale.prediction(pred)
    smpred <- summary(mpred)
    mtbl <- e0.trajectories.table(mpred, "Japan")
    stopifnot(all(2019:2100 %in% smpred$projection.years))
    stopifnot(all(c(908, 900) %in% get.countries.table(mpred)$code))
    unlink(sim.dir, recursive=TRUE)
    TRUE
}

annual.test.estimate.mcmc <- function(compression='None', wpp.year = 2019) {
	sim.dir <- tempfile()
    m <- run.e0.mcmc(nr.chains = 1, iter = 10, thin = 1, output.dir = sim.dir,
                     compression.type = compression, wpp.year = wpp.year,
                     mcmc.options = list(buffer.size = 5), annual = TRUE)       # lifexR: annual
    stopifnot(m$mcmc.list[[1]]$finished.iter == 10)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 10)
	stopifnot(m$meta$mcmc.options$buffer.size == 5)
	ncountries <- nrow(get.countries.table(m))
	if(wpp.year == 2019)
	    stopifnot(ncountries == 180) # in include_2019 there are 180 default countries for e0
	m <- continue.e0.mcmc(iter=10, output.dir=sim.dir)
	stopifnot(m$mcmc.list[[1]]$finished.iter == 20)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 20)
	stopifnot(!is.element(900, m$meta$regions$country_code)) # 'World' should not be included
	# lifexR: the World from WPP's data in place of bayesLife's five-year template, which
	# bayesLife cannot merge with WPP's data in an annual run (see annual.test.user.files)
	m <- run.e0.mcmc.extra(sim.dir=sim.dir, countries=900, burnin=0)
	stopifnot(is.element(900, m$meta$regions$country_code)) # 'World' should be included
	pred <- e0.predict(m, burnin=0, verbose=FALSE)
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 20)
	stopifnot(!is.element(903, pred$mcmc.set$regions$country_code))
	stopifnot(all(dim(pred$joint.male$quantiles) == dim(pred$quantiles)))
	stopifnot(dim(pred$joint.male$quantiles)[3] == 81)                     # lifexR: 81 years, not 17 periods
	npred <- dim(pred$e0.matrix.reconstructed)[2]
	t <- e0.trajectories.table(pred, "Australia", pi=80, both.sexes=TRUE)
	stopifnot(all(dim(t) == c(151, 3)))                                    # lifexR: 151 years, not 30 periods
	smpred <- summary(get.e0.jmale.prediction(pred))
	stopifnot(smpred$nr.traj == 20)
	m <- run.e0.mcmc.extra(sim.dir=sim.dir, countries=903, burnin=0)
	pred <- e0.predict.extra(sim.dir=sim.dir, verbose=FALSE)
	stopifnot(dim(pred$e0.matrix.reconstructed)[2] == npred+1)
	stopifnot(is.element(903, pred$mcmc.set$meta$regions$country_code))
	stopifnot(!is.null(bayesTFR:::get.trajectories(pred, 903)$trajectories))
	stopifnot(all(dim(pred$joint.male$quantiles) == dim(pred$quantiles)))
	stopifnot(dim(pred$joint.male$quantiles)[1] == (ncountries + 2))
    country <- 'Netherlands'
    country.idx <- get.country.object(country, m$meta)$index
    projs <- summary(pred, country=country)$projections
    e0.median.shift(sim.dir, country=country, shift=5.3, from=2051, to=2080)
	shifted.pred <- get.e0.prediction(sim.dir)
	shifted.projs <- summary(shifted.pred, country=country)$projections
	s <- as.character(2051:2080); o <- setdiff(rownames(projs), s)          # lifexR: years, not rows 8:13
	stopifnot(all(projs[s,c(1,3:dim(projs)[2])]+5.3 == shifted.projs[s,c(1,3:dim(projs)[2])]))
	stopifnot(all(projs[o,c(1,3:dim(projs)[2])] == shifted.projs[o, c(1,3:dim(projs)[2])]))
	shifted.pred <- e0.median.shift(sim.dir, country=country, reset = TRUE)
	shifted.projs <- summary(shifted.pred, country=country)$projections
	stopifnot(all(projs[,c(1,3:dim(projs)[2])] == shifted.projs[,c(1,3:dim(projs)[2])]))
	expert.values <- c(90.5, 91, 93.8)
    shift <- expert.values - pred$quantiles[country.idx, '0.5', 2:4]
	mod.pred <- e0.median.set(sim.dir, country=country, values=expert.values, years=2021) # lifexR: 2021, the first projected year
	mod.projs <- summary(mod.pred, country=country)$projections
	stopifnot(all(mod.projs[2:4, c(1,3:dim(projs)[2])]==projs[2:4, c(1,3:dim(projs)[2])]+shift))
	stopifnot(all(mod.projs[-(2:4), c(1,3:dim(projs)[2])]==projs[-(2:4), c(1,3:dim(projs)[2])])) # lifexR: every other year
	convert.e0.trajectories(sim.dir, n=10)
	e0.median.reset(sim.dir)
	e0.median.reset(sim.dir, joint.male = TRUE)
	new.predM2 <- get.e0.prediction(sim.dir, joint.male = TRUE)
	stopifnot(is.null(new.predM2$median.shift))
	unlink(sim.dir, recursive=TRUE)
    TRUE
}

annual.test.run.mcmc.simulation.auto <- function(compression='None') {
	sim.dir <- tempfile()
	m <- run.e0.mcmc(iter = 'auto', output.dir = sim.dir, thin = 1, compression.type = compression,
					mcmc.options = list(auto.conf = list(iter=10, iter.incr=5, max.loops=3, nr.chains=2, thin=1, burnin=5)),
					annual = TRUE)                                                         # lifexR: annual
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 40)
	m <- continue.e0.mcmc(iter='auto', output.dir=sim.dir,
	                      auto.conf=list(max.loops=2))
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 60)
	unlink(sim.dir, recursive=TRUE)
    TRUE
}

annual.test.estimate.mcmc.with.overwrites <- function() {
	sim.dir <- tempfile()
	overwrites <- data.frame(country_code=c(562, 686), #Niger, Senegal (index 17, 18)
							k.c.prior.up=c(5, 7),
							Triangle_3.c.prior.low=c(NA, 0),
							Triangle_3.c.prior.up=c(0, NA)
						)
	# lifexR: annual; bayesLife's five-year bounds of k.c (10) are 2 in the annual model, and the
	# overwrites 5 and 7 are divided by 5 as well
	overwrites$k.c.prior.up <- overwrites$k.c.prior.up / 5
    m <- run.e0.mcmc(nr.chains = 1, iter = 50, thin = 1, output.dir = sim.dir,
                     mcmc.options = list(Triangle.c = list(prior.low =c(0, 0, -20, 0)),
                                         country.overwrites = overwrites),
    				seed = 10, annual = TRUE)
    iNiger <- get.country.object(562, m$meta)
    iSene <- get.country.object(686, m$meta)
    stopifnot((m$meta$country.bounds$k.c.prior.up[iNiger$index] == 1) && (m$meta$country.bounds$k.c.prior.up[iSene$index] == 1.4) &&
    			all(m$meta$country.bounds$k.c.prior.up[-c(iNiger$index,iSene$index)]==2))
    stopifnot((m$meta$country.bounds$Triangle_3.c.prior.low[iSene$index] == 0) &&
    			all(m$meta$country.bounds$Triangle_3.c.prior.low[-iSene$index] == -20))
    traces.Niger <- get.e0.parameter.traces.cs(m$mcmc.list, get.country.object('Niger', m$meta),
    					par.names=c('Triangle.c', 'k.c'))
	stopifnot(all(traces.Niger[,'k.c_c562'] <= 1) && all(traces.Niger[,'Triangle.c_3_c562'] <= 0))
	traces.Sen <- get.e0.parameter.traces.cs(m$mcmc.list, get.country.object('Senegal', m$meta),
    					par.names=c('Triangle.c', 'k.c'))
	stopifnot(all(traces.Sen[,'k.c_c686'] < 1.4) && all(traces.Sen[,'Triangle.c_3_c686'] >= 0))
	overwrites <- data.frame(country_code = c(800, 900), #Uganda, World
							k.c.prior.up = c(3, 8) / 5,                 # lifexR: annual scale
							k.c.prior.low = c(2, NA) / 5)
	m <- run.e0.mcmc.extra(sim.dir = sim.dir, countries = c(800, 900), burnin = 0,
	                       country.overwrites = overwrites)
	Ug <- get.country.object('Uganda', m$meta)
	Wrld <- get.country.object(900, m$meta)
	stopifnot((m$meta$country.bounds$k.c.prior.up[Ug$index] == 0.6) && (m$meta$country.bounds$k.c.prior.up[iSene$index] == 1.4) &&
    			(m$meta$country.bounds$k.c.prior.up[Wrld$index] == 1.6) && all(m$meta$country.bounds$k.c.prior.up[-c(iNiger$index, iSene$index, Ug$index,Wrld$index)]==2))
    stopifnot((m$meta$country.bounds$k.c.prior.low[Ug$index] == 0.4) && all(m$meta$country.bounds$k.c.prior.low[-Ug$index]==0))
    traces.Ug <- get.e0.parameter.traces.cs(m$mcmc.list, Ug, par.names=c('k.c'))
	stopifnot(all(traces.Ug[,'k.c_c800'] <= 0.6) && all(traces.Ug[,'k.c_c800'] > 0.4))
	traces.world <- get.e0.parameter.traces.cs(m$mcmc.list, Wrld, par.names=c('k.c'))
	stopifnot(all(traces.world[,'k.c_c900'] <= 1.6))
	unlink(sim.dir, recursive=TRUE)
    TRUE
}

annual.test.imputation <- function() {
	# lifexR: in an annual run bayesLife cannot merge a user file with WPP's data (see
	# annual.test.user.files), so the run reads its data from annual files alone
	# (use.wpp.data = FALSE, MDMx's way), with country 4 observed to 1990 and the World added
	sim.dir <- tempfile()
	codes <- c(4, 32, 36, 76, 124, 156, 250, 276, 356, 392, 484, 566, 643, 710, 826, 840)
	my.e0.file <- annual.e0.file(codes, last.observed = ifelse(codes == 4, 1990, 2019),
	                             include.code = 2)
	my.e0M.file <- annual.e0.file(codes, sex = "M", include.code = 2)
	m <- run.e0.mcmc(iter=5, nr.chains=1, output.dir=sim.dir, my.e0.file=my.e0.file, thin=1,
	                 annual = TRUE, use.wpp.data = FALSE, start.year = 1950, present.year = 2019)
	cindex <- get.country.object(4, m$meta)$index
	stopifnot(m$mcmc.list[[1]]$finished.iter == 5)
	stopifnot(get.total.iterations(m$mcmc.list, 0) == 5)
	stopifnot(length(m$meta$Tc.index[[cindex]]) == 41)                      # lifexR: 1950-1990
	pred <- e0.predict(m, burnin=0, verbose=FALSE, my.e0.file = my.e0M.file)
	stopifnot(length(pred$joint.male$meta.changes$Tc.index[[cindex]])==70)  # lifexR: 1950-2019
	stopifnot(all(is.finite(pred$e0.matrix.reconstructed[as.character(1991:2019), cindex])))
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 5)
	filename <- tempfile()
	png(filename=filename)
	e0.trajectories.plot(pred, 4, pi=c(90, 54))
	e0.trajectories.plot(pred, 4, pi=c(90, 54), both.sexes=TRUE)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	my.e0M.file <- annual.e0.file(codes, sex = "M", include.code = 2,
	                              last.observed = ifelse(codes == 4, 1979, 2019))
	pred <- e0.predict(m, burnin=0, my.e0.file=my.e0M.file, verbose=FALSE, replace.output=TRUE)
	stopifnot(length(pred$joint.male$meta.changes$Tc.index[[cindex]])==30)  # lifexR: 1950-1979
	spred <- summary(pred)
	stopifnot(spred$nr.traj == 5)
	my.e0.file <- annual.e0.file(900, last.observed = 1996, include.code = 0)
	m <- run.e0.mcmc.extra(sim.dir=sim.dir, countries=900, my.e0.file=my.e0.file, burnin=0)
	# lifexR: without a male file for the World, which bayesLife cannot read here (as above)
	pred <- e0.predict.extra(sim.dir, verbose=FALSE)
	stopifnot(is.element(900, get.countries.table(get.e0.jmale.prediction(pred))$code))
	stopifnot(length(m$meta$Tc.index[[get.country.object(900, m$meta)$index]]) == 47) # lifexR: 1950-1996
	filename <- tempfile()
	png(filename=filename)
	e0.trajectories.plot(pred, 4, pi=c(90, 54), both.sexes=TRUE)
	e0.trajectories.plot(pred, 900, pi=c(90, 54), both.sexes=TRUE)
	dev.off()
	size <- file.info(filename)['size']
	unlink(filename)
	stopifnot(size > 0)
	unlink(sim.dir, recursive=TRUE)
    TRUE
}

# lifexR: bayesLife 5.3-1 cannot merge a user's e0 file with WPP's data in an annual run (the
# five-year template, a file of last.observed only, or an annual file: bayesTFR's
# get.observed.time.matrix.and.regions stops with "missing value where TRUE/FALSE needed").
# bayesLife's tests that do so (its test.my.locations.extra, the user files of
# test.estimate.mcmc and test.imputation) have no annual version; lifexR must stop as bayesLife does.
annual.test.user.files <- list(
    function(d) run.e0.mcmc(iter = 3, nr.chains = 1, thin = 1, output.dir = file.path(d, "a"),
                            annual = TRUE,
                            my.e0.file = annual.e0.file(4, last.observed = 1990)),
    function(d) run.e0.mcmc.extra(sim.dir = d, burnin = 0,
                                  my.e0.file = file.path(find.package("bayesLife"), "extdata",
                                                         "my_e0_template.txt")),
    function(d) run.e0.mcmc.extra(sim.dir = d, burnin = 0,
                                  my.e0.file = annual.e0.file(900, names = "my location",
                                                              new.code = 9999)))

annual.test.reproduce.simulation <- function() {
    sim.dir <- tempfile()
    seed <- 1234
    m1 <- run.e0.mcmc(iter=5, nr.chains=2, thin = 1, output.dir=sim.dir, start.year=1950, seed = seed, verbose = FALSE, annual = TRUE) # lifexR: annual
    res1 <- summary(m1)$results$statistics
    m2 <- run.e0.mcmc(iter=5, nr.chains=2, thin = 1, output.dir=sim.dir, start.year=1950, seed = seed, replace.output = TRUE, verbose = FALSE, annual = TRUE)
    res2 <- summary(m2)$results$statistics
    stopifnot(all(res1 == res2))
    m3 <- run.e0.mcmc(iter=5, nr.chains=2, thin = 1, output.dir=sim.dir, start.year=1950, replace.output = TRUE, annual = TRUE) # no seed
    res3 <- summary(m3)$results$statistics
    stopifnot(!all(res3 == res2))
    # lifexR: bayesLife's parallel runs use snowFT; lifexR's 'parallel' runs threads in this
    # process, so this part runs only with lifexR (bayesLife's own is in its own tests)
    if (!identical(lifexR.options()$engine, "bayesLife")) {
        m1p <- run.e0.mcmc(iter=5, nr.chains=2, thin = 1, output.dir=sim.dir, start.year=1950, seed = seed, replace.output = TRUE, parallel = TRUE, annual = TRUE)
        res1p <- summary(m1p)$results$statistics
        m2p <- run.e0.mcmc(iter=5, nr.chains=2, thin = 1, output.dir=sim.dir, start.year=1950, seed = seed, replace.output = TRUE, parallel = TRUE, annual = TRUE)
        res2p <- summary(m2p)$results$statistics
        stopifnot(all(res1p == res2p))
        # lifexR: the threads do not change the draws
        stopifnot(all(res1p == res1))
    }
    unlink(sim.dir, recursive=TRUE)
    TRUE
}
