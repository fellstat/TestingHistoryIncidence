# Generator for the shipped example dataset data/tstdat.rda.
#
# STATUS (2026-08-18): active. Run from the package root to regenerate
# data/tstdat.rda. First executed in FIX_PLAN.md Phase 3 (ruling D1c),
# replacing the 2018 dataset, which had no generator and did not follow the
# coding convention the estimator assumes (HIV-negative rows flagged
# low_viral/biomarker_art and report_pos; CODE_REVIEW.md C-3). Regenerating
# with ANY change to the seed, parameters, or simulator moves every
# characterization pin and the golden test — update
# tests/testthat/test_characterization.R and test_incidence.R in the same
# change.
#
# The generative model is documented in tests/testthat/helper-simulate.R:
# a stationary world satisfying the estimator's assumptions exactly, with
# truth (incidence, E[TID], pundiag, ...) recorded in attr(, "truth").
# Parameters below are chosen to roughly match the scale of the 2018 data
# (n = 10000, ~10% prevalence, ~71% testers).

source("tests/testthat/helper-simulate.R")

set.seed(20260818)
tstdat <- sim_testing_data(n = 10000,
                           incidence = 0.006,   # per person-year among HIV-
                           phiv = 0.10,
                           tau = 0.71,
                           ptruth = 0.85,
                           ptreated = 0.40)

truth <- attr(tstdat, "truth")
truth$aids_dist <- NULL   # closures do not belong in a shipped .rda

# Match the shipped column set (no weights column; equal-weight sample).
# Column subsetting strips non-standard attributes, so the truth attribute
# is attached afterwards.
tstdat <- tstdat[, c("hiv", "ever_test", "last_test", "undiag",
                     "report_pos", "biomarker_art", "low_viral")]
attr(tstdat, "truth") <- truth

save(tstdat, file = "data/tstdat.rda", compress = "bzip2")
