library(testthat)
context("Characterization pins")

# Characterization tests: exact pins of CURRENT behavior (master @ 82700b2),
# generated 2026-08-18, covering every estimation path ahead of the
# remediation work planned in FIX_PLAN.md. Several pins deliberately pin
# KNOWN-WRONG behavior (marked below); they exist so that each fix moves
# exactly the pins it is predicted to move and nothing else. When a fix
# lands, update only the pins tagged with that item, and record old/new
# values in the phase report.
#
# Pin encoding note: dput deparses doubles to 15 significant digits, so a
# recomputed value differs from its re-parsed pin by up to ~1e-15 relative.
# expect_equivalent's default tolerance absorbs this; bitwise comparisons
# against pins are meaningless. Verified 2026-08-18 when a 4.4e-15
# "movement" of P12 during Phase 2 turned out to be exactly this rounding.
#
# Pin movement predictions:
#   P2  moves in Phase 2 (H-3) and Phase 3 (C-3). H-3 applied and re-pinned
#       2026-08-18: survival now starts at S(0) = 1 (shift was ~1.6e-6 in
#       incidence on tstdat, whose first KM jump is small); C-3 pending.
#   P3  moves in Phase 3 (C-3, H-5). Already re-pinned once on 2026-08-18
#       when the D9 frame cap (Phase 3 item 3.7) was applied early on the
#       author's instruction: top-bin incidence 0.00320 -> 0.00695, pooled
#       0.00578 -> 0.00653, Q row 5 shrank (Q[5,5] 68.76 -> 34.86);
#       rows 1-4 and the c vector were bit-identical, as predicted.
#   P4  moves in Phase 3 (C-3)
#   P5  moves in Phase 3 (C-3)
#   P6  moves in Phase 3 (C-3)
#   P7  moves in Phase 3 (C-3)
#   P8  moves in Phase 3 (C-3)
#   P9  stable through all phases (ptruth/ptreated supplied, so C-3's
#       restriction of the misreporting table does not touch it)
#   P10 moved in Phase 2 (C-2), re-pinned 2026-08-18: supplied
#       ptruth/ptreated now survive when no treated cases exist
#       (incidence 0.00783 -> 0.00651 under supplied 0.75/0.6)
#   P11 moved in Phase 2 (C-1), re-pinned 2026-08-18: the bootstrap value
#       now equals the P9 point estimate exactly; ptruth/ptreated/
#       pmiss_class variance columns are 0 because supplied parameters are
#       held fixed across replicates
#   P12 moves in Phase 3 (C-3); verified NOT moved by Phase 2 (H-1 consumes
#       no extra RNG, H-2's filter is the identity with complete
#       rep_weights; recomputed values deparse to the identical pin)
#   P13 moved in Phase 2 (H-2), re-pinned 2026-08-18: the point estimate is
#       now computed on the filtered data (n = 9950), so it no longer
#       equals P12's
#   P14 moves in Phase 3 (H-9, C-3): currently pins missing ages imputed
#       as 200 years at risk

est_cols <- c("incidence", "transmission", "pundiag", "psay_undiag",
              "pmiss_class", "phiv", "ptester", "mean_time_since_last_test",
              "tid", "ptruth", "ptreated", "n")

test_that("P2: empirical distribution path", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                distribution = "empirical"))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00575089164477507, 0.0507967154818178, 0.291371713560818,
    0.396263520157323, 0.0897422142331005, 0.10170000000001, 0.707339106662996,
    4.43640488930837, 5.73603452107275, 0.850271528316515, 0.400633605458759,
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
    structure(c(0.00993703498164205, 0.00294363624682234, 0.00479353959457147,
    0.0081222992822427, 0.00695400344981069, 0.0065311471357917,
    0.080812142932896, 0.0270934683125889, 0.0512712509852109, 0.0643982300234947,
    0.0602344356787941, 0.0576885887126958, 0.269984263343912, 0.281236292193865,
    0.259590205514198, 0.311441145238495, 0.329646274868597, NA,
    0.356164383561645, 0.38265306122449, 0.374269005847954, 0.424107142857143,
    0.439613526570049, NA, 0.0742677824267776, 0.0914104073463612,
    0.0995977205708747, 0.0987905972095187, 0.0847718942293562, NA,
    0.109500000000001, 0.0980000000000014, 0.0855000000000014, 0.112000000000001,
    0.103500000000001, NA, 0.700842449879436, 0.707356092813385,
    0.700498006054213, 0.709067161334133, 0.712203069706613, NA,
    4.01751047267528, 4.5471982036147, 4.43048064778822, 4.59349998472362,
    4.52266204628562, NA, 5.59101676949155, 5.76249942647898, 5.76776367161863,
    5.79616693543332, 5.73005804265881, NA, 0.875000000000001, 0.847741935483873,
    0.834605597964379, 0.835723598435465, 0.858453473132374, NA,
    0.405857740585773, 0.399635036496349, 0.397816858702243, 0.398631840796019,
    0.401102265768523, NA, 2000, 2000, 2000, 2000, 2000, NA), dim = c(6L,
    12L), dimnames = list(c("[13, 25)", "[25, 35)", "[35, 45)", "[45, 55)",
    "[55, Inf)", "pooled"), est_cols)))
  expect_equivalent(attr(inc, "Q"),
    structure(c(40.0906477980318, 25.0693400848665, 1.91564448480317,
    0.0165641095117522, 4.75661240955105e-06, 0, 41.0133691113233,
    26.1734327458767, 1.94683557848496, 0.0163430238504503, 0, 0,
    41.0369844222708, 26.1915731215617, 1.95387125108843, 0, 0, 0,
    41.3783245131908, 25.4405825548531, 0, 0, 0, 0, 34.8588501306272
    ), dim = c(5L, 5L)))
  expect_equivalent(attr(inc, "c"),
    c(0.00591265536723213, 0.00551223132700019, 0.00443899251429315,
    0.00697628165334283, 0.0068236778897805))
})

test_that("P4: subset", {
  data(tstdat)
  sub <- rep(c(TRUE, TRUE, FALSE, TRUE), 2500)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                subset = sub))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00583314110641865, 0.052035322250904, 0.299956493175369,
    0.391534391534389, 0.0873583103615009, 0.100800000000009, 0.702107593882318,
    4.41681655185633, 5.76447843887732, 0.854614850798051, 0.399124939231896,
    7500), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P5: subset with uniform_missreport", {
  data(tstdat)
  sub <- rep(c(TRUE, TRUE, FALSE, TRUE), 2500)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                subset = sub, uniform_missreport = TRUE))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00579748831132767, 0.0517172766819972, 0.298123126350825,
    0.391534391534389, 0.0897422142331005, 0.100800000000009, 0.702107593882318,
    4.41681655185633, 5.76447843887732, 0.850271528316515, 0.400633605458759,
    7500), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P6: test_pop = undiagnosed", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                test_pop = "undiagnosed"))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00592582437940015, 0.0523418686333783, 0.291371713560818,
    0.396263520157323, 0.0897422142331005, 0.10170000000001, 0.720219321672104,
    4.26693506242913, 5.56670445989792, 0.850271528316515, 0.400633605458759,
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
    structure(c(0.00570869854487461, 0.0504240305099341, 0.291371713560818,
    0.396263520157323, 0.0897422142331005, 0.10170000000001, 0.707335962506408,
    4.60176494114466, 5.77842966169502, 0.850271528316515, 0.400633605458759,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P8: non-uniform weights", {
  data(tstdat)
  w <- rep(c(1, 2), 5000)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                weights = w))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00588764617593202, 0.0524829371941805, 0.300382384955852,
    0.403833443489755, 0.090240449469266, 0.100866666666667, 0.706968342770295,
    4.41339671697386, 5.72342938514422, 0.849757952973721, 0.399366214349557,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})

test_that("P9: supplied ptruth/ptreated and custom aids_dist", {
  data(tstdat)
  adist <- function(x) pweibull(x / 12, scale = 10, shape = 2)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                ptruth = 0.9, ptreated = 0.3, aids_dist = adist))
  expect_equivalent(as.matrix(inc),
    structure(c(0.00678057295236667, 0.0598917274642115, 0.30641460758503,
    0.396263520157323, 0.07, 0.10170000000001, 0.707334433262408,
    4.43648457249333, 5.11614242164127, 0.9, 0.3, 10000), dim = c(1L,
    12L), dimnames = list("estimate", est_cols)))
})

test_that("P10: supplied ptruth/ptreated with no treated cases (pins C-2 clobber)", {
  data(tstdat)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                ptruth = 0.75, ptreated = 0.6))
  # Fixed by Phase 2 (C-2): supplied ptruth/ptreated survive the
  # no-treated-cases branch (pmiss_class = 1 - (0.75 + 0.6 * 0.25) = 0.1).
  expect_equivalent(as.matrix(inc),
    structure(c(0.00650527545508776, 0.0574600682527501, 0.329181689063693,
    0.396263520157323, 0.1, 0.10170000000001, 0.707334433262408,
    4.43648457249333, 5.72887744608513, 0.75, 0.6, 10000), dim = c(1L,
    12L), dimnames = list("estimate", est_cols)))
})

test_that("P11: seeded SRS bootstrap with supplied parameters (pins C-1 mismatch)", {
  data(tstdat)
  adist <- function(x) pweibull(x / 12, scale = 10, shape = 2)
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                ptruth = 0.9, ptreated = 0.3, aids_dist = adist))
  set.seed(42)
  bi <- bootstrap_incidence(inc, nrep = 3, show_progress = FALSE)
  # Fixed by Phase 2 (C-1): ptruth/ptreated/aids_dist are passed through to
  # every replicate, so the bootstrap value equals the point estimate and
  # the supplied-parameter columns have zero variance.
  expect_equivalent(bi$value, as.matrix(inc))
  expect_equivalent(bi$value,
    structure(c(0.00678057295236667, 0.0598917274642115, 0.30641460758503,
    0.396263520157323, 0.07, 0.10170000000001, 0.707334433262408,
    4.43648457249333, 5.11614242164127, 0.9, 0.3, 10000), dim = c(1L,
    12L), dimnames = list("estimate", est_cols)))
  expect_equivalent(bi$var,
    structure(c(4.38440786878551e-08, 1.70992737527391e-06, 4.72038993413458e-05,
    3.01690693858194e-05, 0, 6.7000000000012e-07, 4.05821789331601e-05,
    0.00424688175430956, 5.69561333296746e-05, 0, 0, 0), dim = c(1L, 12L)))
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
    structure(c(0.00588764617593202, 0.0524829371941805, 0.300382384955852,
    0.403833443489755, 0.090240449469266, 0.100866666666667, 0.706968342770295,
    4.41339671697386, 5.72342938514422, 0.849757952973721, 0.399366214349557,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
  expect_equivalent(bi$var,
    structure(c(9.12626390174739e-08, 7.08742071890753e-06, 0.000250145413854501,
    0.00022219665307445, 1.45839771077933e-05, 4.44529562629444e-07,
    7.62841468951249e-06, 0.00127137921179238, 0.000461588563979077,
    3.07260110617877e-05, 1.62290245172462e-05, 0), dim = c(1L, 12L)))
})

test_that("P13: replicate-weight bootstrap with missing rep_weight rows (pins H-2 mis-centring)", {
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
  # Fixed by Phase 2 (H-2): the point estimate is computed on the filtered
  # data (n = 9950), the same observations the replicates use.
  expect_equivalent(bi$value,
    structure(c(0.00587574682414266, 0.0523550110446018, 0.299600235743962,
    0.403054448871182, 0.0898766222740173, 0.100904522613065, 0.706898931351604,
    4.4115650577, 5.72247488380299, 0.850295241403265, 0.399640845645253,
    9950), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
  expect_equivalent(bi$var,
    structure(c(9.88667429420353e-08, 7.95992851577362e-06, 0.000281697926927861,
    0.000232044481074525, 1.3626049939893e-05, 6.15547027507212e-07,
    7.90134941273786e-06, 0.00131814749798829, 0.000484367601342339,
    2.94512071990392e-05, 1.5125859140479e-05, 0), dim = c(1L, 12L)))
})

test_that("P14: missing ages, unstratified (pins the 200-year imputation)", {
  data(tstdat)
  age <- rep(15:64, 200)
  age[seq(1, 10000, by = 5)] <- NA
  inc <- with(tstdat, testing_incidence(report_pos, hiv, ever_test, last_test,
                biomarker_art = biomarker_art, low_viral = low_viral,
                age = age, testing_debut_age = 13))
  # KNOWN WRONG: the 2000 missing ages are imputed as 200 years at risk.
  # Phase 3 (H-9) changes this to drop-with-warning.
  expect_equivalent(as.matrix(inc),
    structure(c(0.00575072436191845, 0.0507952378988277, 0.291371713560818,
    0.396263520157323, 0.0897422142331005, 0.10170000000001, 0.709067077997284,
    4.49014135931164, 5.7362013766165, 0.850271528316515, 0.400633605458759,
    10000), dim = c(1L, 12L), dimnames = list("estimate", est_cols)))
})
