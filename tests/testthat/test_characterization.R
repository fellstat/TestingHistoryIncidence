library(testthat)
context("Characterization pins")

# Characterization tests: exact pins of package behavior on the shipped
# tstdat, covering every estimation path. Baseline re-established 2026-08-18
# after FIX_PLAN.md Phase 3, when tstdat was regenerated from
# data-raw/tstdat.R (ruling D1c) — the new dataset follows the estimator's
# coding conventions and carries its generating truth as attr(, "truth").
#
# Movement history (all old/new values in the FIX_PLAN phase reports):
#   Phase 1 (D9 frame cap), Phase 2 (C-1, C-2, H-1, H-2, H-3), and Phase 3
#   (C-3, H-9, H-5, tstdat regeneration) each moved exactly the pins
#   predicted for them.
# No remaining planned phase (4: Shiny, 5: cleanup/packaging) touches the
# estimator, so ANY movement of these pins from here on is an unintended
# behavior change.
#
# Pin encoding note: dput deparses doubles to 15 significant digits, so a
# recomputed value differs from its re-parsed pin by up to ~1e-15 relative.
# expect_equivalent's default tolerance absorbs this; bitwise comparisons
# against pins are meaningless.

est_cols <- c("incidence", "transmission", "pundiag", "psay_undiag",
              "pmiss_class", "phiv", "ptester", "mean_time_since_last_test",
              "tid", "ptruth", "ptreated", "n")

# P1 (the default-path pin) lives in test_incidence.R alongside the truth
# anchors.

test_that("P2: empirical distribution path", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                distribution = "empirical"))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00628650349388879, 0.0574711384319547, 0.217430480916088,
    0.35598377281947, 0.107065961017168, 0.0986000000000098, 0.718879812617125,
    1.21796553497938, 3.7832986582217, 0.822950819672131, 0.39527559055118,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P3: age-stratified (Q-matrix) path", {
  data(tstdat)
  age <- rep(15:64, 200)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                age = age, testing_debut_age = 13,
                age_breaks = c(25, 35, 45, 55)))
  expect_equal(row.names(inc),
               c("[13, 25)", "[25, 35)", "[35, 45)", "[45, 55)",
                 "[55, Inf)", "pooled"))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00875435644804113, 0.00582537669805978, 0.0032853095900854,
    0.0123863874114124, 0.00329635873449124, 0.00669229876105356,
    0.0869216703065053, 0.0493914640418426, 0.0302382576556835, 0.100731305843494,
    0.0339506326156917, 0.0611809138256912, 0.195355191256831, 0.222095113580651,
    0.157142857142858, 0.263318112633182, 0.233898305084746, NA,
    0.3224043715847, 0.336492890995261, 0.357142857142858, 0.397260273972603,
    0.361581920903955, NA, 0.0967741935483872, 0.0861344537815125,
    0.152542372881356, 0.119834710743802, 0.0855457227138643, NA,
    0.0915000000000014, 0.105500000000001, 0.0980000000000014, 0.109500000000001,
    0.0885000000000014, NA, 0.711176845295899, 0.708774298529948,
    0.720065521779679, 0.727680312211855, 0.725725945936263, NA,
    1.21843378542452, 1.24329455743233, 1.21616931357426, 1.1880966769042,
    1.22767716679104, NA, 3.85435614435065, 3.89332072074289, 3.77118957271591,
    3.68115796709428, 3.72803071677797, NA, 0.842105263157895, 0.852941176470588,
    0.76271186440678, 0.818181818181818, 0.833333333333333, NA, 0.387096774193548,
    0.414285714285714, 0.357142857142857, 0.340909090909091, 0.486725663716814,
    NA, 2000, 2000, 2000, 2000, 2000, NA), dim = c(6L, 12L), dimnames = list(
    c("[13, 25)", "[25, 35)", "[35, 45)", "[45, 55)", "[55, Inf)",
    "pooled"), est_cols)))
  expect_equivalent(attr(inc, "Q"),
    structure(c(26.9698256696584, 17.5092409450632, 1.75728855833447,
    0.0159139684450011, 4.59063747726435e-06, 0, 27.2348982320434,
    17.6969928310165, 1.77190660974783, 0.0160384071596103, 0, 0,
    26.5268154204291, 17.0088235624822, 1.69028203064457, 0, 0, 0,
    25.9506140051602, 15.9119164588522, 0, 0, 0, 0, 22.5644398174508
    ), dim = c(5L, 5L)))
  expect_equivalent(attr(inc, "c"),
    c(0.00357500000000029, 0.00468620689655211, 0.00308000000000026,
    0.00576666666666713, 0.00414000000000035))
})

test_that("P4: subset", {
  data(tstdat)
  sub <- rep(c(TRUE, TRUE, FALSE, TRUE), 2500)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                subset = sub))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00634259218904818, 0.0596344416776052, 0.224873894885282,
    0.360610263522883, 0.107120365464778, 0.0961333333333421, 0.719866318026715,
    1.21305529729762, 3.77087281375068, 0.824884792626728, 0.388286334056399,
    7500), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P5: subset with uniform_missreport", {
  data(tstdat)
  sub <- rep(c(TRUE, TRUE, FALSE, TRUE), 2500)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                subset = sub, uniform_missreport = TRUE))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00634392422251418, 0.0596469657481544, 0.224921121562433,
    0.360610263522883, 0.107065961017168, 0.0961333333333421, 0.719866318026715,
    1.21305529729762, 3.77087281375068, 0.822950819672131, 0.39527559055118,
    7500), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P6: test_pop = undiagnosed", {
  data(tstdat)
  # Code-path pin only. In the generating world the undiagnosed pool is
  # genuinely selection-biased toward never-testers (testers are diagnosed
  # quickly), so this fit's ptester/tid describe that selected population
  # and are not comparable to the P1 numbers; the simulator's validation
  # scope covers test_pop = "negative" only (helper-simulate.R).
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                test_pop = "undiagnosed"))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00289981670813639, 0.026510089053893, 0.217430480916088,
    0.35598377281947, 0.107065961017168, 0.0986000000000098, 0.400673565642842,
    6.21809216853157, 8.20180122647146, 0.822950819672131, 0.39527559055118,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P7: binned (interval-censored) testing times", {
  data(tstdat)
  lo <- rep(24, nrow(tstdat)); up <- rep(Inf, nrow(tstdat))
  lo[tstdat$last_test < 6] <- 0;  up[tstdat$last_test < 6] <- 6
  lo[tstdat$last_test >= 6 & tstdat$last_test < 12] <- 6
  up[tstdat$last_test >= 6 & tstdat$last_test < 12] <- 12
  lo[tstdat$last_test >= 12 & tstdat$last_test < 24] <- 12
  up[tstdat$last_test >= 12 & tstdat$last_test < 24] <- 24
  lo[is.na(tstdat$last_test)] <- NA; up[is.na(tstdat$last_test)] <- NA
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, lo, up,
                biomarker_art = biomarker_art, low_viral = low_viral))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00628358700746246, 0.0574444759485399, 0.217430480916088,
    0.35598377281947, 0.107065961017168, 0.0986000000000098, 0.718880731463133,
    1.22069560016778, 3.7850546519193, 0.822950819672131, 0.39527559055118,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P8: non-uniform weights", {
  data(tstdat)
  w <- rep(c(1, 2), 5000)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                weights = w))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00604280857949745, 0.0557025106932967, 0.210560088518223,
    0.354904632152589, 0.112950245637286, 0.0978666666666667, 0.71925422262516,
    1.21814325653674, 3.78008254740234, 0.817155756207675, 0.382259767687434,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P9: supplied ptruth/ptreated and custom aids_dist", {
  data(tstdat)
  adist <- function(x) pweibull(x / 12, scale = 10, shape = 2)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                ptruth = 0.9, ptreated = 0.3, aids_dist = adist))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00808206537114835, 0.0738861432611797, 0.248620471547903,
    0.35598377281947, 0.07, 0.0986000000000098, 0.718880787458724,
    1.21866274241282, 3.36491337312134, 0.9, 0.3, 10000), dim = c(1L,
    12L), dimnames = list("estimate", est_cols)))
})

test_that("P10: supplied ptruth/ptreated with no treated cases", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                ptruth = 0.75, ptreated = 0.6))
  # Supplied values survive the no-treated-cases branch (C-2):
  # pmiss_class = 1 - (0.75 + 0.6 * 0.25) = 0.1.
  expect_equivalent(as.matrix(inc),
    structure(c(0.00822229800604497, 0.0751681483027193, 0.284426414243855,
    0.35598377281947, 0.1, 0.0986000000000098, 0.718880787458724,
    1.21866274241282, 3.78386884160569, 0.75, 0.6, 10000), dim = c(1L,
    12L), dimnames = list("estimate", est_cols)))
})

test_that("P11: seeded SRS bootstrap with supplied parameters", {
  data(tstdat)
  adist <- function(x) pweibull(x / 12, scale = 10, shape = 2)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                ptruth = 0.9, ptreated = 0.3, aids_dist = adist))
  set.seed(42)
  bi <- bootstrap_incidence(inc, nrep = 3, show_progress = FALSE)
  # C-1 invariant: the bootstrap value equals the point estimate, and the
  # supplied-parameter columns have zero replicate variance.
  expect_equivalent(bi$value, as.matrix(inc))
  expect_equivalent(bi$var,
    structure(c(8.45246529099464e-08, 2.95667399361775e-06, 9.39405357434983e-05,
    0.000152718773090474, 0, 5.66333333333443e-06, 3.6694453130581e-05,
    0.000426082429820085, 0.00280984948526394, 0, 0, 0), dim = c(1L, 12L)))
})

test_that("P12: replicate-weight bootstrap, complete rep_weights", {
  data(tstdat)
  w <- rep(c(1, 2), 5000)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                weights = w))
  set.seed(99)
  rw <- as.data.frame(matrix(rexp(nrow(tstdat) * 4), ncol = 4) * w)
  bi <- bootstrap_incidence(inc, rep_weights = rw, type = "bootstrap",
                            show_progress = FALSE)
  expect_equivalent(bi$value,
    structure(c(0.00604280857949745, 0.0557025106932967, 0.210560088518223,
    0.354904632152589, 0.112950245637286, 0.0978666666666667, 0.71925422262516,
    1.21814325653674, 3.78008254740234, 0.817155756207675, 0.382259767687434,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
  expect_equivalent(bi$var,
    structure(c(3.76056695819798e-07, 1.6869531575615e-05, 0.000349403459125635,
    0.000165302038428531, 8.44569174162075e-05, 1.02912271279346e-05,
    4.90185016440537e-05, 0.000384386748702934, 0.00426055320153443,
    0.000193401747472389, 4.10121612741026e-05, 0), dim = c(1L, 12L)))
})

test_that("P13: replicate-weight bootstrap with missing rep_weight rows", {
  data(tstdat)
  w <- rep(c(1, 2), 5000)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                weights = w))
  set.seed(99)
  rw <- as.data.frame(matrix(rexp(nrow(tstdat) * 4), ncol = 4) * w)
  rw[1:50, 2] <- NA
  bi <- bootstrap_incidence(inc, rep_weights = rw, type = "bootstrap",
                            show_progress = FALSE)
  # H-2 invariant: the point estimate is computed on the filtered data
  # (n = 9950), the same observations the replicates use.
  expect_equivalent(bi$value,
    structure(c(0.00605141447532046, 0.0557251662662376, 0.210268633640405,
    0.35499316005472, 0.113102978364035, 0.0979564489112228, 0.720027076742286,
    1.21856948865491, 3.77331550050127, 0.816742081447964, 0.382820784729586,
    9950), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
  expect_equivalent(bi$var,
    structure(c(4.00257750035536e-07, 1.82215216655825e-05, 0.000364295397594104,
    0.00018365655645716, 8.50578482665302e-05, 1.01831180678363e-05,
    4.2903724851304e-05, 0.000372878349332398, 0.00377111425038896,
    0.000197375194341766, 3.50419555836658e-05, 0), dim = c(1L, 12L)))
})

test_that("P14: missing ages are dropped from the fit, with a warning", {
  data(tstdat)
  age <- rep(15:64, 200)
  age[seq(1, 10000, by = 5)] <- NA
  expect_warning(
    inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                  biomarker_art = biomarker_art, low_viral = low_viral,
                  age = age, testing_debut_age = 13)),
    "2000 records with missing age")
  expect_equivalent(as.matrix(inc),
    structure(c(0.00629875352265637, 0.0575831280458603, 0.217430480916088,
    0.35598377281947, 0.107065961017168, 0.0986000000000098, 0.720536895896562,
    1.22892464473481, 3.77594077110437, 0.822950819672131, 0.39527559055118,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})
