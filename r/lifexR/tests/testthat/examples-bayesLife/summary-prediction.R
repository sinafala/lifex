# bayesLife 5.3-1, man/summary-prediction.Rd: its examples, unchanged (GPL-3; Hana Sevcikova, Adrian Raftery, Jennifer Chunn).

###   print.summary.bayesLife.prediction


sim.dir <- file.path(find.package("bayesLife"), "ex-data", "bayesLife.output")
pred <- get.e0.prediction(sim.dir=sim.dir)                                                    
summary(pred, country="Iceland")

# names and codes of countries included
tail(get.countries.table(pred, iso = TRUE), 20)

# using an ISO code
summary(pred, country="CHE")



