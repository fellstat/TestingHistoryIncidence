library(testthat)
context("Simulation validation against known truth")

# Validates that testing_incidence() recovers the generating parameters of a
# world constructed to satisfy its assumptions exactly (see
# helper-simulate.R). These tests are the "off the rails" detector: they are
# expected to keep passing through every remediation phase, because the
# planned fixes move estimates by at most a few percent on well-formed data.
#
# Tolerances were set from a measurement on 2026-08-18 (current code,
# n = 20000): single-run relative SD of the incidence estimate is ~8-10%, so
# the mean over 10 fixed seeds has SE ~2.6-3.2%; observed 10-seed mean
# deviations were -0.8% (unweighted weibull), +1.9% (weighted weibull),
# -0.8% (empirical), and E[TID] is overstated by ~+1.7% (the documented
# discrete-month sum convention plus fit bias). The 10% incidence tolerance
# is therefore >3 SEs of headroom, while a C-1-scale defect (~20% shift)
# fails by a wide margin.

.validate_scenario <- function(oversample, distribution){
  runs <- t(sapply(1:10, function(seed){
    set.seed(seed)
    dat <- sim_testing_data(n = 20000, oversample_testers = oversample)
    tr <- attr(dat, "truth")
    est <- with(dat, testing_incidence(report_pos = report_pos, hiv = hiv,
                                       ever_test = ever_test,
                                       last_test = last_test,
                                       biomarker_art = biomarker_art,
                                       low_viral = low_viral,
                                       weights = weights,
                                       distribution = distribution,
                                       aids_dist = tr$aids_dist))
    unlist(est[1, c("incidence", "pundiag", "phiv", "ptester",
                    "tid", "ptruth", "ptreated")])
  }))
  m <- colMeans(runs)
  set.seed(1)
  truth <- attr(sim_testing_data(n = 10), "truth")

  expect_lt(abs(m["incidence"] / truth$incidence - 1), 0.10)
  expect_lt(abs(m["tid"] * 12 / truth$e_tid_months - 1), 0.05)
  expect_lt(abs(m["pundiag"] - truth$pundiag), 0.02)
  expect_lt(abs(m["phiv"] - truth$phiv), 0.01)
  expect_lt(abs(m["ptester"] - truth$tau), 0.02)
  expect_lt(abs(m["ptruth"] - truth$ptruth), 0.04)
  expect_lt(abs(m["ptreated"] - truth$ptreated), 0.04)
}

test_that("weibull path recovers truth (equal weights)", {
  .validate_scenario(oversample = 1, distribution = "weibull")
})

test_that("weibull path recovers truth under informative sampling (3x tester oversample)", {
  .validate_scenario(oversample = 3, distribution = "weibull")
})

test_that("empirical path recovers truth (equal weights)", {
  .validate_scenario(oversample = 1, distribution = "empirical")
})

test_that("a saturated-testing world (tau = 1) recovers truth at the boundary", {
  # D14: with every member of the fitting population tested, tau is fixed
  # at its boundary and TID has no AIDS tail. Measured 2026-08-20: 10-seed
  # mean incidence deviation -3.2%, matching the discrete-month convention
  # bias (+0.5 months on E[TID] ~ 14 months); ptester exactly 1.
  runs <- t(sapply(1:10, function(seed){
    set.seed(seed)
    dat <- sim_testing_data(n = 20000, tau = 1)
    tr <- attr(dat, "truth")
    est <- withCallingHandlers(
      with(dat, testing_incidence(report_pos, hiv, ever_test, last_test,
            biomarker_art = biomarker_art, low_viral = low_viral,
            aids_dist = tr$aids_dist)),
      thi_boundary = function(w) invokeRestart("muffleWarning"))
    c(inc = est$incidence, ptester = est$ptester, tid = est$tid * 12)
  }))
  set.seed(1)
  truth <- attr(sim_testing_data(n = 10, tau = 1), "truth")
  expect_lt(abs(mean(runs[, "inc"]) / truth$incidence - 1), 0.12)
  expect_equal(unname(runs[, "ptester"]), rep(1, 10))
  expect_lt(abs(mean(runs[, "tid"]) / truth$e_tid_months - 1), 0.08)
})

# Age-stratified (Q-matrix) path, WITH the D9 frame cap (applied
# 2026-08-18). Measured with the cap (n = 50000, 100 seeds, ages
# Uniform(15, 65), true group incidence 0.010/0.008/0.005/0.003/0.002 per
# person-year): group mean deviations +0.2%/-3.7%/-3.3%/-3.5%/-15.0%
# (top-group z = -1.3), pooled -2.8%; per-run relative SDs
# 8%/20%/39%/68%/114%/8%. Before the cap the top group was -58.8%
# (z = -8.7) — the open-ended top bin integrated undiagnosed time to age
# 200 while the frame stops at 65 (FIX_PLAN.md D9).
#
# Tolerances are ~3-4.5 SEs of the corresponding 10-seed means, wide for
# the older groups because the Q-matrix solve is an ill-conditioned
# deconvolution (adjacent per-seed group estimates correlate -0.5 to -0.7).
# The top bin is inherently weakly identified under a capped frame (late
# infections mostly leave the frame before diagnosis), so it gets only an
# off-the-rails band: its per-run SD is 114%, and these ten seeds land at
# 1.65x truth (a ~1.8 SE excursion of the 10-seed mean; the 100-seed mean
# is 0.85x truth).
test_that("age-stratified path recovers truth under informative sampling (3x tester oversample)", {
  # Exercises the weighted Q-matrix averaging (H-5). Measured 2026-08-18
  # (n = 50000, 40 seeds): group mean deviations -3.3/-5.4/-1.9/+0.3/-21%
  # (all |z| < 2; top group per-run SD 156%), pooled -4.4%. Tolerances are
  # ~3 SEs of the 10-seed means used here.
  true_inc <- c(0.010, 0.008, 0.005, 0.003, 0.002)
  runs <- t(sapply(1:10, function(seed){
    set.seed(seed)
    dat <- sim_testing_data_age(n = 50000, incidence = true_inc,
                                oversample_testers = 3)
    tr <- attr(dat, "truth")
    # The zero-boundary warning (D10) is expected on a minority of seeds.
    est <- withCallingHandlers(
      with(dat, testing_incidence(report_pos = report_pos, hiv = hiv,
                  ever_test = ever_test, last_test = last_test,
                  biomarker_art = biomarker_art, low_viral = low_viral,
                  age = age, weights = weights,
                  testing_debut_age = tr$debut_age,
                  age_breaks = tr$age_breaks, aids_dist = tr$aids_dist)),
      thi_boundary = function(w) invokeRestart("muffleWarning"))
    est$incidence
  }))
  m <- colMeans(runs)
  pooled_truth <- 0.00584

  expect_lt(abs(m[1] / true_inc[1] - 1), 0.15)
  expect_lt(abs(m[2] / true_inc[2] - 1), 0.35)
  expect_lt(abs(m[3] / true_inc[3] - 1), 0.50)
  expect_lt(abs(m[4] / true_inc[4] - 1), 0.80)
  expect_lt(abs(m[6] / pooled_truth - 1), 0.20)
  # Top bin: off-the-rails band only (weakly identified under the frame
  # cap; see the unweighted test's header note).
  expect_gt(m[5], 0.05 * true_inc[5])
  expect_lt(m[5], 2.60 * true_inc[5])
})

test_that("age-stratified path recovers truth for groups below the top bin", {
  true_inc <- c(0.010, 0.008, 0.005, 0.003, 0.002)
  runs <- t(sapply(1:10, function(seed){
    set.seed(seed)
    dat <- sim_testing_data_age(n = 50000, incidence = true_inc)
    tr <- attr(dat, "truth")
    # The zero-boundary warning (D10) is expected on a minority of seeds.
    est <- withCallingHandlers(
      with(dat, testing_incidence(report_pos = report_pos, hiv = hiv,
                  ever_test = ever_test, last_test = last_test,
                  biomarker_art = biomarker_art, low_viral = low_viral,
                  age = age, testing_debut_age = tr$debut_age,
                  age_breaks = tr$age_breaks, aids_dist = tr$aids_dist)),
      thi_boundary = function(w) invokeRestart("muffleWarning"))
    est$incidence
  }))
  m <- colMeans(runs)

  # Susceptible-share-weighted mean of the true group rates
  # (sum(inc * mu * (1 - phiv)) / sum(mu * (1 - phiv))), computed from the
  # realized group shares and prevalences; stable at 0.00584 (SD 2e-5)
  # across the measurement seeds.
  pooled_truth <- 0.00584

  expect_lt(abs(m[1] / true_inc[1] - 1), 0.12)
  expect_lt(abs(m[2] / true_inc[2] - 1), 0.25)
  expect_lt(abs(m[3] / true_inc[3] - 1), 0.40)
  expect_lt(abs(m[4] / true_inc[4] - 1), 0.70)
  expect_lt(abs(m[6] / pooled_truth - 1), 0.10)
  # Top bin: off-the-rails band only (weakly identified; see header note).
  expect_gt(m[5], 0.10 * true_inc[5])
  expect_lt(m[5], 2.60 * true_inc[5])
})
