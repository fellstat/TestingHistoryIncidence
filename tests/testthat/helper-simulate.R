# Simulation infrastructure for validating testing_incidence() against known
# truth. Loaded automatically by testthat; also sourced by data-raw/tstdat.R.
#
# Generative model
# ----------------
# A stationary world constructed to satisfy the estimator's assumptions
# exactly, so that the estimator is correct for this world and any failure to
# recover truth (beyond sampling noise) indicates a code defect:
#
#   * Each person is a "tester" with probability tau.
#   * Time since last HIV test (TSLT) for an HIV-negative tester is drawn
#     from Weibull(tslt_shape, tslt_scale) months. The time from infection to
#     the next test for an infected tester is an independent draw from the
#     SAME distribution. This is the estimator's assumption (S_TSLT appears
#     in both roles); we posit it directly rather than deriving both from one
#     renewal process, whose recurrence-time marginals would not be Weibull.
#   * Time from infection to AIDS-driven diagnosis is
#     12 * Weibull(aids_shape, scale = 1/aids_rate) months, the estimator's
#     default aids_dist parameterization. It competes with testing:
#     TID = min(test delay, AIDS delay) for testers, AIDS delay otherwise.
#   * Infections occur at constant rate `incidence` (per person-YEAR, among
#     HIV-negatives). Steady state is imposed by Little's law: infection
#     times of the currently-infected are Uniform(0, W) months in the past,
#     with the window W = phiv / ((incidence/12) * (1 - phiv)) chosen so that
#     the target prevalence phiv, the incidence rate, and the undiagnosed
#     stock are mutually consistent. A person is diagnosed iff TID <= time
#     since infection.
#   * Diagnosed persons report positive with probability ptruth and carry
#     treatment biomarkers with probability ptreated, independently (the
#     independence the estimator's misreporting tables assume). Undiagnosed
#     and HIV-negative persons never report positive and never carry
#     biomarkers (the convention of the method; see CODE_REVIEW.md C-3).
#   * last_test among HIV-positives: undiagnosed testers report their last
#     test as (time since infection) + an independent TSLT draw (their last
#     test predates infection; the sum is an approximation to the renewal
#     joint and is NOT used by the default test_pop="negative" analysis).
#     Diagnosed testers report the diagnosing test, (time since infection) -
#     TID months ago, and are assumed not to test after diagnosis.
#     Validation against truth is only supported for test_pop="negative".
#   * Optional informative sampling: with oversample_testers != 1, a
#     population of 2n is generated and Poisson-sampled with inclusion
#     probability proportional to oversample_testers for testers (1 for
#     non-testers), scaled to an expected sample size of n; weights are the
#     inverse inclusion probabilities. Estimates must then use the weights.
#
# Truth attributes
# ----------------
# attr(dat, "truth") records the generating parameters plus:
#   * e_tid_months: E[TID] = integral of S_TID on a fine grid (dt = 0.01
#     months to 3600 months), where
#     S_TID(t) = tau * S_TSLT(t) * S_AIDS(t) + (1 - tau) * S_AIDS(t).
#   * pundiag: P(undiagnosed | HIV+) = (1/W) * integral_0^W S_TID(t) dt,
#     the exact value under the Uniform(0, W) construction. The estimator's
#     estimand uses the untruncated E[TID]; the truncation discrepancy
#     (integral of S_TID beyond W, relative to E[TID]) is ~0.03% at the
#     default parameters and is recorded as `truncation_bias_rel`.
#   * aids_dist: the distribution function to pass to testing_incidence().
#
# The caller controls the RNG (set.seed before calling).

sim_testing_data <- function(n = 20000,
                             incidence = 0.005,   # per person-year among HIV-
                             phiv = 0.10,
                             tau = 0.75,
                             ptruth = 0.85,
                             ptreated = 0.40,
                             tslt_shape = 1.2,
                             tslt_scale = 15,     # months
                             aids_shape = 2.516,
                             aids_rate = 0.086,   # per year
                             oversample_testers = 1){

  W <- phiv / ((incidence / 12) * (1 - phiv))    # months

  if(oversample_testers == 1){
    npop <- n
  }else{
    npop <- 2L * n
  }

  tester <- runif(npop) < tau
  hiv <- runif(npop) < phiv
  U <- runif(npop, 0, W)                          # months since infection
  D <- rweibull(npop, shape = tslt_shape, scale = tslt_scale)
  A <- 12 * rweibull(npop, shape = aids_shape, scale = 1 / aids_rate)
  TID <- ifelse(tester, pmin(D, A), A)
  diagnosed <- hiv & (TID <= U)
  undiag <- hiv & !diagnosed

  report_pos <- diagnosed & (runif(npop) < ptruth)
  treated <- diagnosed & (runif(npop) < ptreated)
  low_viral <- treated
  biomarker_art <- treated & (runif(npop) < 0.9)

  ever_test <- tester
  last_test <- rep(NA_real_, npop)
  neg_tester <- !hiv & tester
  last_test[neg_tester] <- rweibull(sum(neg_tester), shape = tslt_shape,
                                    scale = tslt_scale)
  und_tester <- undiag & tester
  last_test[und_tester] <- U[und_tester] +
    rweibull(sum(und_tester), shape = tslt_shape, scale = tslt_scale)
  diag_tester <- diagnosed & tester
  last_test[diag_tester] <- U[diag_tester] - TID[diag_tester]

  if(oversample_testers == 1){
    keep <- rep(TRUE, npop)
    weights <- rep(1, npop)
  }else{
    raw <- ifelse(tester, oversample_testers, 1)
    pi <- raw * n / sum(raw)
    if(any(pi >= 1))
      stop("oversample_testers too extreme for requested n: inclusion probability >= 1")
    keep <- runif(npop) < pi
    weights <- 1 / pi
  }

  dat <- data.frame(report_pos = report_pos,
                    biomarker_art = biomarker_art,
                    low_viral = low_viral,
                    hiv = hiv,
                    ever_test = ever_test,
                    last_test = last_test,
                    weights = weights,
                    undiag = undiag)[keep, , drop = FALSE]
  row.names(dat) <- NULL

  aids_dist <- function(x) pweibull(x / 12, scale = 1 / aids_rate,
                                    shape = aids_shape)

  # Truth quantities by fine-grid quadrature (dt small so the choice of
  # quadrature convention in the estimator is not baked into the truth).
  dt <- 0.01
  tgrid <- seq(dt / 2, 3600, by = dt)             # midpoint rule
  s_tslt <- 1 - pweibull(tgrid, shape = tslt_shape, scale = tslt_scale)
  s_aids <- 1 - aids_dist(tgrid)
  s_tid <- tau * s_tslt * s_aids + (1 - tau) * s_aids
  e_tid <- sum(s_tid) * dt
  pundiag <- sum(s_tid[tgrid < W]) * dt / W
  truncation_bias_rel <- sum(s_tid[tgrid >= W]) * dt / e_tid

  attr(dat, "truth") <- list(incidence = incidence,
                             phiv = phiv,
                             tau = tau,
                             ptruth = ptruth,
                             ptreated = ptreated,
                             tslt_shape = tslt_shape,
                             tslt_scale = tslt_scale,
                             aids_shape = aids_shape,
                             aids_rate = aids_rate,
                             aids_dist = aids_dist,
                             window_months = W,
                             e_tid_months = e_tid,
                             pundiag = pundiag,
                             truncation_bias_rel = truncation_bias_rel,
                             oversample_testers = oversample_testers)
  dat
}

# Age-structured variant, for validating the age-stratified (Q-matrix)
# estimator. The world:
#
#   * Ages at the survey are Uniform(debut_age, max_age) years (a stable,
#     uniform age structure, which the estimator's within-group age
#     averaging assumes it can estimate from the sample).
#   * From debut_age onward, an HIV-negative person is infected with
#     piecewise-constant hazard incidence[g]/12 per month, where g is the
#     age group defined by age_breaks (the same breaks handed to the
#     estimator). Group incidence among HIV-negatives is therefore exactly
#     incidence[g] per person-year, which is the estimand of the stratified
#     estimator's per-group rows.
#   * Testing: each person is a tester with probability tau. A tester's
#     time since last test is a single draw from Weibull(tslt_shape,
#     tslt_scale) months; if the draw exceeds their time at risk
#     ((age - debut_age) * 12 months) they report never having tested
#     (ever_test = FALSE, last_test = NA), matching the estimator's censored
#     likelihood. Time from infection to the next test is an independent
#     draw from the same distribution (the estimator's assumption), and
#     competes with AIDS progression exactly as in sim_testing_data().
#   * Diagnosis reporting and biomarkers follow sim_testing_data().
#   * HIV-positive persons carry ever_test = tester and last_test = NA;
#     only test_pop = "negative" analyses are supported for validation.
#   * Optional informative sampling via oversample_testers, exactly as in
#     sim_testing_data(): Poisson sampling from a 2n population with
#     inclusion probability proportional to oversample_testers for testers,
#     weights = inverse inclusion probabilities.
#
# attr(dat, "truth") records the generating parameters; `incidence` is the
# per-group vector, ordered as the estimator orders its rows (youngest
# first), and `pooled_incidence_definition` documents the comparable pooled
# quantity: sum(incidence * mu * (1 - phiv)) / sum(mu * (1 - phiv)) with mu
# and phiv the realized group shares and prevalences.
sim_testing_data_age <- function(n = 50000,
                                 incidence = c(0.010, 0.008, 0.005,
                                               0.003, 0.002),
                                 age_breaks = c(25, 35, 45, 55),
                                 debut_age = 15,
                                 max_age = 65,
                                 tau = 0.75,
                                 ptruth = 0.85,
                                 ptreated = 0.40,
                                 tslt_shape = 1.2,
                                 tslt_scale = 15,
                                 aids_shape = 2.516,
                                 aids_rate = 0.086,
                                 oversample_testers = 1){

  k <- length(age_breaks) + 1
  if(length(incidence) != k)
    stop("incidence must have one rate per age group (length(age_breaks) + 1)")
  lower <- c(debut_age, age_breaks)
  upper <- c(age_breaks, max_age)

  # As in sim_testing_data(): with oversampling, generate a 2n population
  # and Poisson-sample with inclusion probability proportional to
  # oversample_testers for testers; weights are inverse inclusion
  # probabilities.
  n_target <- n
  n <- if(oversample_testers == 1) n else 2L * n

  age <- runif(n, debut_age, max_age)

  # Inverse-sample the age at first infection from the piecewise-constant
  # hazard (per year among susceptibles).
  cumhaz_at <- function(a){
    h <- 0
    for(g in seq_len(k))
      h <- h + incidence[g] * pmax(0, pmin(a, upper[g]) - lower[g])
    h
  }
  E <- rexp(n)
  inf_age <- rep(Inf, n)
  h_lower <- cumhaz_at(lower)
  for(g in seq_len(k)){
    inside <- E >= h_lower[g] & E < cumhaz_at(upper[g])
    inf_age[inside] <- lower[g] + (E[inside] - h_lower[g]) / incidence[g]
  }
  hiv <- inf_age < age
  t_since_inf <- ifelse(hiv, (age - inf_age) * 12, NA_real_)   # months

  tester <- runif(n) < tau
  D <- rweibull(n, shape = tslt_shape, scale = tslt_scale)
  A <- 12 * rweibull(n, shape = aids_shape, scale = 1 / aids_rate)
  TID <- ifelse(tester, pmin(D, A), A)
  diagnosed <- hiv & (TID <= t_since_inf)
  undiag <- hiv & !diagnosed

  report_pos <- diagnosed & (runif(n) < ptruth)
  treated <- diagnosed & (runif(n) < ptreated)
  low_viral <- treated
  biomarker_art <- treated & (runif(n) < 0.9)

  time_at_risk <- (age - debut_age) * 12
  tslt <- rweibull(n, shape = tslt_shape, scale = tslt_scale)
  ever_test <- !hiv & tester & (tslt <= time_at_risk)
  last_test <- ifelse(ever_test, tslt, NA_real_)
  ever_test[hiv] <- tester[hiv]
  last_test[hiv] <- NA_real_

  if(oversample_testers == 1){
    keep <- rep(TRUE, n)
    weights <- rep(1, n)
  }else{
    raw <- ifelse(tester, oversample_testers, 1)
    pi <- raw * n_target / sum(raw)
    if(any(pi >= 1))
      stop("oversample_testers too extreme for requested n: inclusion probability >= 1")
    keep <- runif(n) < pi
    weights <- 1 / pi
  }

  dat <- data.frame(report_pos = report_pos,
                    biomarker_art = biomarker_art,
                    low_viral = low_viral,
                    hiv = hiv,
                    ever_test = ever_test,
                    last_test = last_test,
                    age = age,
                    weights = weights,
                    undiag = undiag)[keep, , drop = FALSE]
  row.names(dat) <- NULL

  aids_dist <- function(x) pweibull(x / 12, scale = 1 / aids_rate,
                                    shape = aids_shape)

  attr(dat, "truth") <- list(incidence = incidence,
                             age_breaks = age_breaks,
                             debut_age = debut_age,
                             max_age = max_age,
                             tau = tau,
                             ptruth = ptruth,
                             ptreated = ptreated,
                             tslt_shape = tslt_shape,
                             tslt_scale = tslt_scale,
                             aids_shape = aids_shape,
                             aids_rate = aids_rate,
                             aids_dist = aids_dist,
                             oversample_testers = oversample_testers,
                             pooled_incidence_definition =
                               "sum(incidence * mu * (1 - phiv)) / sum(mu * (1 - phiv)), mu and phiv realized per group")
  dat
}
