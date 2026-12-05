# lifexR's tests.  The long ones (bayesLife's annual tests at full length, the examples, the
# same-seed comparison with bayesLife) run when LIFEXR_LONG_TESTS is "true".
library(testthat)
library(lifexR)
test_check("lifexR")
