library(testthat)
context("Incidence")

test_that(".fit_dist_weibull", {
  set.seed(1)
  ss <- 50000
  last_test <- rweibull(ss, 1, 5) * 12
  mlt <- mean(last_test)
  ever_test <- runif(ss) > .2
  last_test[!ever_test] <- NA
  weights <- rep(1,ss)
  time_at_risk <- runif(ss,0,300)
  censored <- last_test > time_at_risk
  last_test[censored] <- NA
  ever_test[censored] <- FALSE
  aids_dist <- function(x) pweibull(x / 12, scale=1/0.086, shape=2.516)
  fit <- .fit_dist_weibull(last_test,last_test, ever_test, weights, time_at_risk, aids_dist)
  fit_mean <- sum(fit$test_surv_cond)
  fit_mean
  mlt
  fit$tau
  expect_true(abs(fit_mean - mlt) < 2)
  expect_true(abs(fit$tau - .8) < .02)
})



test_that(".fit_dist_empirical", {
  set.seed(2)
  ss <- 50000
  last_test <- rweibull(ss, 1, 5) * 12
  mlt <- mean(last_test)
  ever_test <- runif(ss) > .2
  last_test[!ever_test] <- NA
  weights <- rep(1,ss)
  time_at_risk <- rep(MAX_YEARS*12,ss)
  #censored <- last_test > time_at_risk
  #last_test[censored] <- NA
  #ever_test[censored] <- FALSE
  aids_dist <- function(x) pweibull(x / 12, scale=1/0.086, shape=2.516)
  fit <- .fit_dist_empirical(last_test, ever_test, weights, time_at_risk, aids_dist)
  fit_mean <- sum(fit$test_surv_cond)
  fit_mean
  mlt
  fit$tau
  expect_true(abs(fit_mean - mlt) < 1)
  expect_true(abs(fit$tau - .8) < .02)
})


test_that("testing_incidence", {
  data(tstdat)

  inc <- with(tstdat, testing_incidence(report_pos=report_pos, hiv=hiv,
                                        ever_test=ever_test, last_test=last_test, biomarker_art=biomarker_art,
                                        low_viral=low_viral))
  # Exact pin, re-derived 2026-08-18 on the regenerated tstdat
  # (data-raw/tstdat.R) after FIX_PLAN.md Phases 2-3.
  expect_equivalent(as.matrix(inc),
                    structure(c(0.0062855561936557, 0.0574624782247528, 0.217430480916088,
                                0.35598377281947, 0.107065961017168, 0.0986000000000098, 0.718880787458724,
                                1.21866274241282, 3.78386884160569, 0.822950819672131, 0.39527559055118,
                                10000), .Dim = c(1L, 12L), .Dimnames = list("estimate", c("incidence",
                                                                                          "transmission", "pundiag", "psay_undiag", "pmiss_class", "phiv",
                                                                                          "ptester", "mean_time_since_last_test", "tid", "ptruth", "ptreated",
                                                                                          "n")))
  )

  # Truth anchors: tstdat carries its generating parameters (attr "truth")
  # and per-record ground truth (undiag). Tolerances reflect one draw at
  # n = 10000 (measured deviations 2026-08-18: pundiag -0.0007 vs realized,
  # incidence +4.8%, ptruth -0.027, ptreated -0.005, ptester +0.009).
  tr <- attr(tstdat, "truth")
  expect_lt(abs(inc$pundiag - mean(tstdat$undiag[tstdat$hiv])), 0.02)
  expect_lt(abs(inc$incidence / tr$incidence - 1), 0.20)
  expect_lt(abs(inc$phiv - mean(tstdat$hiv)), 1e-8)
  expect_lt(abs(inc$ptruth - tr$ptruth), 0.06)
  expect_lt(abs(inc$ptreated - tr$ptreated), 0.05)
  expect_lt(abs(inc$ptester - tr$tau), 0.03)

  bi <- bootstrap_incidence(inc,nrep=3, show_progress = FALSE)
  expect_equal(summary(bi)[1,1],inc[1,1])


  inc <- with(tstdat, testing_incidence(report_pos=report_pos, hiv=hiv,
                                        ever_test=ever_test, last_test=last_test))
})


