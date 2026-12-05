# Writes fixtures/r_random_seed.csv: R's `.Random.seed` (default kinds) after set.seed(42), after
# 1,000 uniform and 7 normal draws (which run the Mersenne-Twister into a new block of 624
# words), and the 5 uniform draws that follow, so that lifex's RRng::from_r_seed and to_r_seed can
# be checked against R.  No data.
#
# Run from the repository root:  Rscript --vanilla fixtures/make_fixtures_rseed.R
stopifnot(as.character(getRversion()) == "4.5.3",
          identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
set.seed(42)
s1 <- .Random.seed
invisible(runif(1000)); invisible(rnorm(7))
s2 <- .Random.seed
u <- runif(5)
rows <- rbind(data.frame(case = "after_set_seed", i = seq_along(s1), value = sprintf("%d", s1)),
              data.frame(case = "after_draws", i = seq_along(s2), value = sprintf("%d", s2)),
              data.frame(case = "next_uniform", i = 1:5, value = sprintf("%.17g", u)))
write.csv(rows, "fixtures/r_random_seed.csv", row.names = FALSE, quote = TRUE)
cat("wrote fixtures/r_random_seed.csv", nrow(rows), "rows\n")
