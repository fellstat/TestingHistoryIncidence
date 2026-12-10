library(testthat)
context("Osmond estimator")

# These tests check that osmond_incidence implements the Osmond formula,
#   sum(w * y) / sum(w * t / (1 + y)),  t = age - debut_age,
# and its input handling. They do not validate the estimator's statistical
# properties.

hiv   <- c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
age   <- c(19, 24, 22, 18, 21, 23)
debut <- c(17, 16, 18, 17, 15, 19)
w     <- c(1, 2, 0.5, 3, 1.5, 1)

test_that("unweighted estimate matches the formula worked by hand", {
  # t = 2, 8, 4, 1, 6, 4. Negatives contribute 2 + 4 + 1 + 4 = 11 years,
  # positives contribute 8/2 + 6/2 = 7 years; 2 infections.
  res <- osmond_incidence(hiv, age, debut)
  expect_s3_class(res, "osmond_inc")
  expect_equal(res$incidence, 2 / 18)
  expect_equal(res$infections, 2)
  expect_equal(res$person_years, 18)
  expect_equal(res$mean_time_at_risk, 25 / 6)
  expect_equal(res$n, 6)
})

test_that("weighted estimate matches the formula", {
  # infections = 2 + 1.5 = 3.5
  # person-years = 1*2 + 2*4 + 0.5*4 + 3*1 + 1.5*3 + 1*4 = 23.5
  res <- osmond_incidence(hiv, age, debut, weights = w)
  expect_equal(res$infections, 3.5)
  expect_equal(res$person_years, 23.5)
  expect_equal(res$incidence, 3.5 / 23.5)
  expect_equal(res$mean_time_at_risk, sum(w * (age - debut)) / sum(w))
})

test_that("estimate is invariant to the scale of the weights", {
  expect_equal(osmond_incidence(hiv, age, debut, weights = 7 * w)$incidence,
               osmond_incidence(hiv, age, debut, weights = w)$incidence)
})

test_that("a scalar debut_age is applied to every record", {
  expect_equal(osmond_incidence(hiv, age, 15),
               osmond_incidence(hiv, age, rep(15, 6)))
})

test_that("subset equals the estimate on the subsetted data", {
  sub <- age < 23
  expect_equal(osmond_incidence(hiv, age, debut, weights = w, subset = sub),
               osmond_incidence(hiv[sub], age[sub], debut[sub], weights = w[sub]))
  # NA in subset is treated as excluded
  sub_na <- sub
  sub_na[1] <- NA
  sub[1] <- FALSE
  expect_equal(osmond_incidence(hiv, age, debut, subset = sub_na),
               osmond_incidence(hiv, age, debut, subset = sub))
})

test_that("zero time at risk is permitted", {
  res <- osmond_incidence(hiv, c(17, age[-1]), debut)
  expect_equal(res$person_years, 16)
  expect_equal(res$incidence, 2 / 16)
})

test_that("records with missing values are dropped with a warning", {
  keep <- c(1, 3, 5, 6)
  expected <- osmond_incidence(hiv[keep], age[keep], debut[keep], weights = w[keep])
  hiv_na <- hiv
  hiv_na[2] <- NA
  debut_na <- debut
  debut_na[4] <- NA
  expect_warning(
    res <- osmond_incidence(hiv_na, age, debut_na, weights = w),
    "2 records with missing", class = "thi_missing_osmond")
  expect_equal(res, expected)
  expect_equal(res$n, 4)
  # records outside the subset do not count as dropped
  expect_silent(osmond_incidence(hiv_na, age, debut_na, weights = w,
                                 subset = !is.na(hiv_na) & !is.na(debut_na)))
})

test_that("age below debut_age is an error", {
  expect_error(osmond_incidence(hiv, age, c(20, debut[-1])),
               "1 records have age less than debut_age")
  # ...unless the offending record is outside the subset
  expect_silent(osmond_incidence(hiv, age, c(20, debut[-1]),
                                 subset = c(FALSE, rep(TRUE, 5))))
})

test_that("invalid inputs are errors", {
  expect_error(osmond_incidence(as.numeric(hiv), age, debut), "hiv must be a logical")
  expect_error(osmond_incidence(hiv, age[-1], debut), "age must be")
  expect_error(osmond_incidence(hiv, age, debut[1:2]), "debut_age must be")
  expect_error(osmond_incidence(hiv, age, debut, weights = w[-1]), "weights is of length")
  expect_error(osmond_incidence(hiv, age, debut, weights = -w), "weights must be")
  expect_error(osmond_incidence(hiv, age, debut, weights = c(NA, w[-1])), "weights must be")
  # no person-time
  expect_error(osmond_incidence(hiv, debut, debut), "person-years at risk are not positive")
  expect_error(osmond_incidence(hiv, age, debut, subset = rep(FALSE, 6)),
               "person-years at risk are not positive")
})

test_that("no infections gives zero incidence", {
  expect_equal(osmond_incidence(rep(FALSE, 6), age, debut)$incidence, 0)
})
