# Generator for the shipped example dataset data/tstdat.rda.
#
# STATUS (2026-08-18): checked in ahead of use. The tstdat.rda currently in
# data/ predates this script (2018) and does NOT follow the coding convention
# the estimator assumes: it contains HIV-negative rows flagged
# low_viral/biomarker_art and report_pos (see CODE_REVIEW.md C-3).
# Regeneration is scheduled for Phase 3 of FIX_PLAN.md, alongside the C-3
# convention change, because it moves every characterization pin and the
# golden test. Do not run the `save()` below outside that phase without
# updating the pins in tests/testthat/test_characterization.R.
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
attr(tstdat, "truth") <- truth

# Match the shipped column set (no weights column; equal-weight sample).
tstdat <- tstdat[, c("hiv", "ever_test", "last_test", "undiag",
                     "report_pos", "biomarker_art", "low_viral")]

# Phase 3 only -- see header:
# save(tstdat, file = "data/tstdat.rda", compress = "bzip2")
