# bayesLife 5.3-1, man/run.e0.mcmc.extra.Rd: its examples, unchanged (GPL-3; Hana Sevcikova, Adrian Raftery, Jennifer Chunn).

m <- run.e0.mcmc(nr.chains = 1, iter = 20, thin = 1, verbose = TRUE)
m <- run.e0.mcmc.extra(countries = c(908,924), burnin = 10, verbose = TRUE)
summary(m, country = 924)
pred <- e0.predict(burnin = 10, verbose = TRUE)
summary(pred, country = 908)




