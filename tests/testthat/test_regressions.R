library(testthat)
context("Regression tests for FIX_PLAN Phase 2")

# Each test here pins the INVARIANT a Phase 2 fix restored, on the exact
# scenario that used to violate it (CODE_REVIEW.md C-1, C-2, H-1, H-3).
# Unlike the characterization pins, these assert relationships, not values,
# so they must hold through every later phase.

test_that("C-1: bootstrap value equals the point estimate it was built from", {
  data(tstdat)
  adist <- function(x) pweibull(x / 12, scale = 10, shape = 2)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                ptruth = 0.9, ptreated = 0.3, aids_dist = adist))
  bi <- bootstrap_incidence(inc, nrep = 2, show_progress = FALSE)
  expect_equal(unname(bi$value), unname(as.matrix(inc)))
  # Supplied parameters are held fixed across replicates.
  expect_true(all(bi$replicates[1, 10, ] == 0.9))
  expect_true(all(bi$replicates[1, 11, ] == 0.3))
})

test_that("C-2: supplied ptruth/ptreated survive when no treated cases exist", {
  data(tstdat)
  # Main branch (no biomarkers at all).
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                ptruth = 0.75, ptreated = 0.6))
  expect_equal(inc$ptruth, 0.75)
  expect_equal(inc$ptreated, 0.6)
  # subset + uniform_missreport branch.
  sub <- rep(c(TRUE, TRUE, FALSE, TRUE), 2500)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                ptruth = 0.75, ptreated = 0.6,
                subset = sub, uniform_missreport = TRUE))
  expect_equal(inc$ptruth, 0.75)
  expect_equal(inc$ptreated, 0.6)
  # age-stratified branch: the supplied values reach every sub-estimate.
  age <- rep(15:64, 200)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                ptruth = 0.75, ptreated = 0.6,
                age = age, testing_debut_age = 13, age_breaks = c(35)))
  expect_equal(inc$ptruth[1:2], c(0.75, 0.75))
  expect_equal(inc$ptreated[1:2], c(0.6, 0.6))
  # Estimation from data is unchanged when nothing is supplied: with no
  # treated cases the defaults 1/0 still apply.
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test))
  expect_equal(inc$ptruth, 1)
  expect_equal(inc$ptreated, 0)
})

test_that("H-3: empirical survival curves start at exactly 1", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                distribution = "empirical"))
  sd <- attr(inc, "survival_distribution")
  expect_equal(sd$test_surv_cond[1], 1)
  expect_equal(sd$survival[1], 1)
})

test_that("H-1: the estimator runs once per bootstrap replicate, not twice", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral))
  # Trace the binding in the package namespace: that is the one the
  # bootstrap's internal fun() resolves.
  ns <- asNamespace("TestingHistoryIncidence")
  calls <- new.env(); calls$n <- 0L
  suppressMessages(trace("testing_incidence", where = ns,
                         tracer = function() calls$n <- calls$n + 1L,
                         print = FALSE))
  on.exit(suppressMessages(untrace("testing_incidence", where = ns)),
          add = TRUE)
  set.seed(11)
  bootstrap_incidence(inc, nrep = 3, show_progress = FALSE)
  # nrep replicates plus the one point-estimate evaluation.
  expect_equal(calls$n, 4L)
})
