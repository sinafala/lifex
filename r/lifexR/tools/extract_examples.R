# Writes tests/testthat/examples-bayesLife/: the examples of every help page of the installed
# bayesLife (5.3-1), as R code, \dontrun and \donttest parts included, each file headed with its
# source.  The examples are bayesLife's (Hana Sevcikova, Adrian Raftery and Jennifer Chunn;
# GPL-3), unchanged; tests/testthat/test-examples.R runs them through lifexR, and the one change
# it makes to the examples that run the MCMC (annual = TRUE) is made there, not here.
#
# Run from r/lifexR:  R_LIBS=<library with bayesLife 5.3-1> Rscript --vanilla tools/extract_examples.R
stopifnot(as.character(packageVersion("bayesLife")) == "5.3.1")
out <- file.path("tests", "testthat", "examples-bayesLife")
unlink(out, recursive = TRUE)
dir.create(out)
db <- tools::Rd_db("bayesLife")
for (n in sort(names(db))) {
    tmp <- tempfile()
    tools::Rd2ex(db[[n]], tmp, commentDontrun = FALSE, commentDonttest = FALSE)
    if (!file.exists(tmp)) next
    code <- readLines(tmp)
    code <- code[!grepl("^### (Name|Title|Aliases|Keywords|\\*\\* Examples)", code)]
    while (length(code) > 0 && code[1] == "") code <- code[-1]
    if (!any(nzchar(code[!grepl("^#", code)]))) next
    writeLines(c(paste0("# bayesLife 5.3-1, man/", n, ": its examples, unchanged (GPL-3; ",
                        "Hana Sevcikova, Adrian Raftery, Jennifer Chunn)."), "", code),
               file.path(out, sub("[.]Rd$", ".R", n)))
}
cat("wrote", length(list.files(out)), "files to", out, "\n")
