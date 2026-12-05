# Writes this folder's e0F.txt and e0M.txt: female and male life expectancy at birth from the R data
# package wpp2019, interpolated to single years 1950-2020 as bayesLife does for its annual model
# (run.e0.mcmc(annual = TRUE, wpp.year = 2019)), in bayesLife's my.e0.file layout (tab-separated,
# 15 significant digits, every country with include code 2).
#
# Run from the repository root, with R and bayesLife 5.3-1 (and wpp2019) installed:
#   Rscript --vanilla examples/wpp2019/make_example.R
#
# Source: United Nations, Department of Economic and Social Affairs, Population Division (2019),
# World Population Prospects 2019, through the wpp2019 R package (CC BY 3.0 IGO).

suppressPackageStartupMessages(library(bayesLife))
out <- "examples/wpp2019"
if (!dir.exists(out)) stop("run from the repository root")
meta <- bayesLife:::e0.mcmc.meta.ini(sex = "F", nr.chains = 1, start.year = 1950, present.year = 2020,
                                     wpp.year = 2019, annual.simulation = TRUE,
                                     mcmc.options = e0mcmc.options(annual = TRUE), use.wpp.data = TRUE,
                                     constant.variance = FALSE, output.dir = tempfile())
codes <- meta$regions$country_code
names <- as.character(meta$regions$country_name)
incl <- ifelse(seq_along(codes) <= meta$nr.countries.estimation, 2L, 1L)
layout <- function(e0) {
    d <- data.frame(country_code = codes, name = names, include_code = incl, check.names = FALSE)
    for (j in seq_len(nrow(e0))) d[[rownames(e0)[j]]] <- e0[j, ]
    d
}
female <- layout(meta$e0.matrix)
male <- layout(bayesLife:::get.wpp.e0.data.for.countries(meta, sex = "M")$e0.matrix)
write.table(female, file.path(out, "e0F.txt"), sep = "\t", row.names = FALSE, na = "NA")
write.table(male, file.path(out, "e0M.txt"), sep = "\t", row.names = FALSE, na = "NA")
cat("wrote", nrow(female), "countries,", ncol(female) - 3, "years\n")
