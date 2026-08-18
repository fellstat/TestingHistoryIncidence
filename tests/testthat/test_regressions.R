library(testthat)
context("Regression tests for FIX_PLAN Phases 2-3")

# Each test here pins the INVARIANT a fix restored, on the exact scenario
# that used to violate it (CODE_REVIEW.md C-1, C-2, C-3, H-1, H-2, H-3,
# H-7, H-9). Unlike the characterization pins, these assert relationships,
# not values, so they must hold through every later phase. H-6 (Weibull
# non-convergence warning) has no test: no deterministic trigger was found
# without exposing optim controls in the API.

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

test_that("C-3: biomarker flags on HIV-negative records are ignored, with a warning", {
  data(tstdat)
  base <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                 biomarker_art = biomarker_art, low_viral = low_viral))
  # Flag 500 HIV-negative records as low_viral: estimates must not move,
  # and the warning must state the count.
  lv <- tstdat$low_viral
  lv[which(!tstdat$hiv)[1:500]] <- TRUE
  expect_warning(
    flagged <- with(tstdat, testing_incidence(report_pos, hiv, ever_test,
                      last_test, biomarker_art = biomarker_art, low_viral = lv)),
    "500 HIV-negative records")
  expect_equal(as.matrix(flagged), as.matrix(base))
})

test_that("C-3/H-6 warnings are muffled inside the bootstrap", {
  data(tstdat)
  lv <- tstdat$low_viral
  lv[which(!tstdat$hiv)[1:500]] <- TRUE
  suppressWarnings(
    inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test,
                  last_test, biomarker_art = biomarker_art, low_viral = lv)))
  set.seed(3)
  expect_warning(bootstrap_incidence(inc, nrep = 2, show_progress = FALSE),
                 regexp = NA)
})

test_that("H-9: missing ages leave prevalence quantities untouched", {
  data(tstdat)
  age <- rep(15:64, 200)
  age[1:1000] <- NA
  expect_warning(
    withage <- with(tstdat, testing_incidence(report_pos, hiv, ever_test,
                      last_test, biomarker_art = biomarker_art,
                      low_viral = low_viral, age = age, testing_debut_age = 13)),
    "1000 records with missing age")
  noage <- with(tstdat, testing_incidence(report_pos, hiv, ever_test,
                  last_test, biomarker_art = biomarker_art,
                  low_viral = low_viral))
  # Dropping records from the testing-history fit must not change the
  # prevalence-side quantities, which use all records.
  expect_equal(withage$phiv, noage$phiv)
  expect_equal(withage$pundiag, noage$pundiag)
  expect_equal(withage$ptruth, noage$ptruth)
})

test_that("H-7: failed replicates are counted, warned about, and reported", {
  data(tstdat)
  w <- rep(c(1, 2), 5000)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                weights = w))
  set.seed(99)
  rw <- as.data.frame(matrix(rexp(nrow(tstdat) * 4), ncol = 4) * w)
  rw[[3]] <- 0   # an all-zero replicate weight column makes that fit error
  expect_warning(
    bi <- bootstrap_incidence(inc, rep_weights = rw, type = "bootstrap",
                              show_progress = FALSE),
    "1 of 4 replicate-weight fits failed")
  expect_equal(bi$n_success, 3)
  expect_equal(length(bi$errors), 1)
  expect_warning(summary(bi), "3 of 4")
  expect_output(suppressWarnings(print(bi)), "3 of 4 bootstrap replicates succeeded")
})

test_that("invalid testing_debut_age errors clearly instead of crashing the solve", {
  # An NA debut age used to pass .check_params (na.omit made the age
  # comparison vacuous) and detonate later as if(NA) in the stratified
  # loop. Found by the author click-testing the app 2026-08-18.
  data(tstdat)
  age <- rep(15:64, 200)
  expect_error(
    with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
           age = age, testing_debut_age = NA, age_breaks = c(25, 45))),
    "single non-negative number")
  expect_error(
    with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
           age = age, testing_debut_age = c(1, 2))),
    "single non-negative number")
  expect_error(
    with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
           age = age, testing_debut_age = 20)),
    "greater than or equal to testing_debut_age")
})

test_that("D10: stratified incidence is non-negative; interior solutions equal the exact solve", {
  # A world where the unconstrained solve goes negative in two groups
  # (verified while measuring D10: seed 20260820 at n = 10000 with 3x
  # tester oversampling).
  set.seed(20260820)
  dat <- sim_testing_data_age(n = 10000, oversample_testers = 3, tau = 0.71)
  tr <- attr(dat, "truth")
  expect_warning(
    fit <- with(dat, testing_incidence(report_pos, hiv, ever_test, last_test,
                  biomarker_art = biomarker_art, low_viral = low_viral,
                  age = age, weights = weights,
                  testing_debut_age = tr$debut_age,
                  age_breaks = tr$age_breaks, aids_dist = tr$aids_dist)),
    "zero boundary")
  inc5 <- fit$incidence[1:5]
  expect_true(all(inc5 >= 0))
  expect_true(any(inc5 == 0))
  # The unconstrained solve on the same fitted system is negative somewhere,
  # and where it is interior the NNLS solution must match it exactly.
  Qh <- attr(fit, "Q"); ch <- attr(fit, "c")
  unc <- as.vector(solve(Qh / 12) %*% ch)
  expect_true(any(unc < 0))

  # Fully interior case: NNLS is the exact triangular solve.
  data(tstdat)
  age <- rep(15:64, 200)
  s <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
              biomarker_art = biomarker_art, low_viral = low_viral,
              age = age, testing_debut_age = 13, age_breaks = c(25, 35, 45, 55)))
  Q2 <- attr(s, "Q"); c2 <- attr(s, "c")
  grp <- findInterval(age, c(13, 25, 35, 45, 55))
  mu <- as.vector(table(grp)) / length(age)
  ph <- s$phiv[1:5]
  expect_equal(s$incidence[1:5],
               as.vector(solve(Q2 / 12) %*% c2) / ((1 - ph) * mu))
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
