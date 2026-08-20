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

test_that("D12: single-valued report_pos among positives is a boundary, not an error", {
  data(tstdat)
  # Unstratified: every positive reports undiagnosed (report_pos is then
  # single-valued over the whole sample); supplied misreporting parameters.
  rp <- tstdat$report_pos
  rp[tstdat$hiv] <- FALSE
  inc <- with(tstdat, testing_incidence(rp, hiv, ever_test, last_test,
                ptruth = 0.85, ptreated = 0.4))
  expect_equal(inc$psay_undiag, 1)
  expect_equal(inc$pundiag, 1)
  expect_true(is.finite(inc$incidence) && inc$incidence > 0)

  # Stratified, the reported field shape: in the youngest stratum every
  # positive reports undiagnosed or is missing, and none is treated; pooled
  # misreporting comes from the other strata via uniform_missreport.
  age <- rep(15:64, 200)
  young_pos <- age < 25 & tstdat$hiv
  rp2 <- tstdat$report_pos
  rp2[young_pos] <- FALSE
  rp2[which(young_pos)[seq(1, sum(young_pos), by = 2)]] <- NA
  ba <- tstdat$biomarker_art; lv <- tstdat$low_viral
  ba[young_pos] <- FALSE; lv[young_pos] <- FALSE
  # The boundary stratum's inflated stock can push a neighboring group to
  # the D10 zero boundary on this construction; that warning is legitimate.
  inc <- withCallingHandlers(
    with(tstdat, testing_incidence(rp2, hiv, ever_test, last_test,
                biomarker_art = ba, low_viral = lv,
                age = age, testing_debut_age = 13,
                age_breaks = c(25, 35, 45, 55),
                uniform_missreport = TRUE)),
    thi_boundary = function(w) invokeRestart("muffleWarning"))
  expect_equal(inc$pundiag[1], 1)
  expect_true(all(inc$incidence >= 0))
  expect_true(all(is.finite(inc$incidence)))
})

test_that("D14: an all-tested fitting population fixes tau at 1 instead of erroring", {
  data(tstdat)
  # Everyone has tested: fill the never-testers with a testing time.
  lt <- tstdat$last_test
  lt[is.na(lt)] <- 6
  et <- rep(TRUE, nrow(tstdat))
  # The boundary is a legitimate model state: no warning (author ruling).
  expect_warning(
    inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test = et,
                  last_test = lt, biomarker_art = biomarker_art,
                  low_viral = low_viral)),
    regexp = NA)
  expect_equal(inc$ptester, 1)
  expect_true(is.finite(inc$incidence) && inc$incidence > 0)
  # With tau = 1 the AIDS-only mixture component vanishes, so E[TID] is
  # bounded by the testing-time scale rather than the AIDS tail.
  expect_lt(inc$tid, 2)

  # Same boundary on the empirical path gives tau = 1 exactly.
  expect_warning(
    ince <- with(tstdat, testing_incidence(report_pos, hiv, ever_test = et,
                   last_test = lt, biomarker_art = biomarker_art,
                   low_viral = low_viral, distribution = "empirical")),
    regexp = NA)
  expect_equal(ince$ptester, 1)

  # A stratum that is all-tested works within a stratified fit.
  age <- rep(15:64, 200)
  lt2 <- tstdat$last_test
  et2 <- tstdat$ever_test
  young_neg <- age < 25 & !tstdat$hiv
  lt2[young_neg & is.na(lt2)] <- 6
  et2[young_neg] <- TRUE
  inc2 <- withCallingHandlers(
    with(tstdat, testing_incidence(report_pos, hiv, ever_test = et2,
                  last_test = lt2, biomarker_art = biomarker_art,
                  low_viral = low_viral, age = age, testing_debut_age = 13,
                  age_breaks = c(25, 35, 45, 55),
                  uniform_missreport = TRUE)),
    thi_boundary = function(w) invokeRestart("muffleWarning"))
  expect_equal(inc2$ptester[1], 1)
  expect_true(all(is.finite(inc2$incidence)))

  # The mirror case, an all-never-tested fitting population, is genuinely
  # inestimable and errors with a specific message.
  expect_error(
    with(tstdat, testing_incidence(report_pos, hiv,
           ever_test = rep(FALSE, nrow(tstdat)),
           last_test = rep(NA_real_, nrow(tstdat)))),
    "cannot be estimated")
})

test_that("D13: a sample or stratum with no HIV positives yields zero incidence", {
  data(tstdat)
  # Unstratified: no positives anywhere.
  inc <- with(tstdat, testing_incidence(report_pos, hiv = rep(FALSE, nrow(tstdat)),
                ever_test, last_test))
  expect_equal(inc$incidence, 0)
  expect_equal(inc$phiv, 0)
  expect_true(is.na(inc$pundiag))
  expect_true(is.na(inc$transmission))
  expect_true(is.finite(inc$tid) && inc$tid > 0)   # fit on negatives still runs

  # Stratified: the youngest stratum has no positives; its stock is zero
  # and the exact triangular solve returns zero incidence for it.
  age <- rep(15:64, 200)
  hiv2 <- tstdat$hiv
  hiv2[age < 25] <- FALSE
  ba <- tstdat$biomarker_art; lv <- tstdat$low_viral
  ba[age < 25] <- FALSE; lv[age < 25] <- FALSE
  inc <- withCallingHandlers(
    with(tstdat, testing_incidence(report_pos, hiv2, ever_test, last_test,
                  biomarker_art = ba, low_viral = lv,
                  age = age, testing_debut_age = 13,
                  age_breaks = c(25, 35, 45, 55),
                  uniform_missreport = TRUE)),
    thi_boundary = function(w) invokeRestart("muffleWarning"))
  expect_equal(inc$phiv[1], 0)
  expect_equal(inc$incidence[1], 0)
  expect_true(all(is.finite(inc$incidence) & inc$incidence >= 0))

  # No HIV negatives is genuinely inestimable and errors clearly.
  expect_error(
    with(tstdat, testing_incidence(report_pos, hiv = rep(TRUE, nrow(tstdat)),
           ever_test, last_test)),
    "At least one HIV negative")
})

test_that("D12: inestimable misreporting parameters error clearly", {
  data(tstdat)
  # All treated cases have missing report_pos: ptruth cannot be estimated.
  trt <- (tstdat$low_viral | tstdat$biomarker_art) & tstdat$hiv
  rp <- tstdat$report_pos
  rp[trt] <- NA
  expect_error(
    with(tstdat, testing_incidence(rp, hiv, ever_test, last_test,
           biomarker_art = biomarker_art, low_viral = low_viral)),
    "Unable to estimate ptruth")
  # No positive with observed report_pos at all: caught by .check_params.
  rp2 <- tstdat$report_pos
  rp2[tstdat$hiv] <- NA
  expect_error(
    with(tstdat, testing_incidence(rp2, hiv, ever_test, last_test)),
    "non-missing for at least one HIV positive")
})

test_that("D11: the misreporting-adjusted undiagnosed proportion floors at 0", {
  data(tstdat)
  # With no treated cases, ppos_undiag = psay_undiag (~0.356 on tstdat), so
  # ptruth = 0.6 and ptreated = 0 make the adjustment overshoot:
  # 1 - (1 - 0.356)/0.6 < 0.
  expect_warning(
    inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                  ptruth = 0.6, ptreated = 0)),
    "floored at 0")
  expect_equal(inc$pundiag, 0)
  expect_equal(inc$incidence, 0)
  expect_true(inc$psay_undiag > 0)   # observed proportions are untouched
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
