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

# ---- Shiny app example dataset: inst/shiny_ui/tstdat.csv --------------------
# Richer than the package dataset so every input of the Shiny app can be
# exercised: real age structure with age-varying incidence, informative
# sampling weights (testers oversampled 3x), an `area` stratification
# variable, binned testing times with an open-ended top bin, and 100
# bootstrap replicate-weight columns (resample counts times the sampling
# weight). Regenerating this file changes the app's example downloads and
# the headless app tests' fixtures, but no package pins.
set.seed(20260819)
app <- sim_testing_data_age(n = 10000,
                            incidence = c(0.010, 0.008, 0.005, 0.003, 0.002),
                            age_breaks = c(25, 35, 45, 55),
                            debut_age = 15,
                            max_age = 65,
                            tau = 0.71,
                            ptruth = 0.85,
                            ptreated = 0.40,
                            oversample_testers = 3)
n_app <- nrow(app)
csv <- data.frame(hiv = app$hiv,
                  ever_test = app$ever_test,
                  last_test = app$last_test,
                  undiag = app$undiag,
                  report_pos = app$report_pos,
                  biomarker_art = app$biomarker_art,
                  low_viral = app$low_viral,
                  age = app$age,
                  weights = app$weights,
                  area = sample(c("north", "south", "east"), n_app,
                                replace = TRUE))

# Binned testing times: 0-6, 6-12, 12-24 months, and an open-ended 24+ bin
# whose upper bound is left missing (the app right-censors it at Inf).
lo <- rep(24, n_app); up <- rep(NA_real_, n_app)
lo[!is.na(csv$last_test) & csv$last_test < 6] <- 0
up[!is.na(csv$last_test) & csv$last_test < 6] <- 6
lo[!is.na(csv$last_test) & csv$last_test >= 6 & csv$last_test < 12] <- 6
up[!is.na(csv$last_test) & csv$last_test >= 6 & csv$last_test < 12] <- 12
lo[!is.na(csv$last_test) & csv$last_test >= 12 & csv$last_test < 24] <- 12
up[!is.na(csv$last_test) & csv$last_test >= 12 & csv$last_test < 24] <- 24
lo[is.na(csv$last_test)] <- NA
csv$last_test_lower <- lo
csv$last_test_upper <- up

for(j in 1:100){
  cnt <- tabulate(sample.int(n_app, n_app, replace = TRUE), nbins = n_app)
  csv[[paste0("repwt", j)]] <- csv$weights * cnt
}

# Primary sampling units for the Design tab demo, nested within area so a
# clusters + strata design is well-formed. (Drawn after all other columns
# so adding it left the earlier columns' RNG stream unchanged.)
csv$psu <- paste0(csv$area, "_", sample(1:150, n_app, replace = TRUE))

write.csv(csv, "inst/shiny_ui/tstdat.csv", row.names = FALSE)
