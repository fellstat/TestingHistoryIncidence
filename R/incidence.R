MAX_YEARS <- 200

# Finds the empirical distribution survival distributions
.fit_dist_empirical <- function(last_test, ever_test, weights, time_at_risk, aids_dist){

  # Construct empirical distribution for TID | TESTER
  tm <- last_test
  event <- !is.na(tm) & tm < time_at_risk
  event[(ever_test | is.na(ever_test)) & is.na(tm)] <- NA
  tm[!event & !is.na(event)] <- time_at_risk[!event & !is.na(event)]
  tdist <- survival::survfit(survival::Surv(tm, event) ~ 1, weights=weights)
  times <- seq(from=0,to=MAX_YEARS*12, by=1)
  # S(t) evaluated as a right-continuous step function with S(0) = 1:
  # times before the first observed event take survival 1, times at or
  # beyond the last take the final Kaplan-Meier value.
  inds <- findInterval(times, tdist$time)
  test_surv <- c(1, tdist$surv)[inds + 1]
  if(min(test_surv) == 1)
    stop("No testing events observed in the fitting population; the empirical testing time distribution cannot be estimated.")
  test_surv_cond <- (test_surv - min(test_surv)) / (1-min(test_surv))

  # Calculate tau=P(TESTER) Taking into account censoring
  et <- ever_test
  et[tm >= time_at_risk & !is.na(tm >= time_at_risk)] <- FALSE
  if(any(et, na.rm=TRUE) && !any(!et, na.rm=TRUE)){
    # Everyone in the fitting population has tested within their time at
    # risk: the tester proportion sits at its boundary (FIX_PLAN.md D14).
    warning(warningCondition(
      "Everyone in the testing-history fitting population has tested within their time at risk; the tester proportion is fixed at its boundary, tau = 1.",
      class = c("thi_boundary", "thi_condition")))
    tau <- 1
  }else{
    po <- 1 - test_surv_cond[pmin(MAX_YEARS*12-1, ceiling(time_at_risk) + 1) ]
    tau_lik <- function(tau) {
      val <- (et * log(tau * po) + (!et) * log(1-tau * po)) * weights
      val[!is.finite(val)] <- NA
      sum(val, na.rm=TRUE)
    }
    tau <- optimise(tau_lik, interval = c(0,1), maximum = TRUE)$maximum
  }

  # Calculate competing risk survival function
  aids_surv <- 1 - aids_dist(times)
  surv <- test_surv_cond * aids_surv * tau + aids_surv * (1 - tau)

  list(survival=surv,
       times=times,
       tau=tau,
       test_surv_cond=test_surv_cond,
       aids_surv=aids_surv)
}

# Fits a weibull distribution to possibly windowed data
.fit_dist_weibull <- function(last_test, last_upper, ever_test, weights, time_at_risk, aids_dist, initial_rate=1/14){

  exact_time <- all(na.omit(last_test == last_upper))

  time_at_risk[time_at_risk == 0] <- 1
  event <- ever_test
  censored <- last_test > time_at_risk & !is.na(last_test)
  event[censored] <- FALSE
  last_upper[censored] <- last_test[censored] <- NA

  if(!exact_time){
    last_upper <- ifelse(!is.na(time_at_risk) & !is.na(last_upper) & time_at_risk < last_upper, time_at_risk, last_upper)
    last_upper[!is.na(last_upper) & last_upper <= last_test] <- last_test[!is.na(last_upper) & last_upper <= last_test] + 1
  }

  if(!any(event & !is.na(last_test), na.rm=TRUE))
    stop("No observed testing times in the fitting population; the testing time distribution cannot be estimated.")

  # Fit a weibull distribtion to get P(TID | TESTER)
  weibull_lik <- function(scale, k, tau){
    p <- function(x) suppressWarnings(pweibull(x, scale=scale,shape=k))
    log_d <- function(x) suppressWarnings(dweibull(x, scale=scale,shape=k, log = TRUE))
    if(exact_time){
      lik <- sum((log_d(last_test[event])) * weights[event], na.rm=TRUE)
    }else{
      lik <- sum((log(p(last_upper[event]) - p(last_test[event]))) * weights[event], na.rm=TRUE)
    }
    nna <- is.na(last_test) & !is.na(event)
    lik <- lik + sum(log(p(time_at_risk[nna & event])) * weights[nna & event], na.rm=TRUE)
    lik <- lik + sum(log(tau) * weights[event], na.rm=TRUE)
    lik <- lik + sum( log((1 - p(time_at_risk[!event])) * tau + 1 - tau) * weights[!event], na.rm=TRUE )
    lik <- max(-.Machine$double.xmax/10, min(.Machine$double.xmax/10, lik))
    -lik
  }

  if(any(event, na.rm=TRUE) && !any(!event, na.rm=TRUE)){
    # Everyone in the fitting population has tested within their time at
    # risk: the mixture term vanishes and the likelihood is increasing in
    # tau, so the tester proportion sits at its boundary. Fix tau = 1 and
    # fit the two remaining Weibull parameters (FIX_PLAN.md D14).
    warning(warningCondition(
      "Everyone in the testing-history fitting population has tested within their time at risk; the tester proportion is fixed at its boundary, tau = 1.",
      class = c("thi_boundary", "thi_condition")))
    opt <- optim(function(x)weibull_lik(x[1],x[2], 1),
                 par = c(1/initial_rate,1),
                 lower=c(0,0) + .0000000001,
                 upper=c(Inf, Inf),
                 method="L-BFGS-B")
    tau <- 1
  }else{
    opt <- optim(function(x)weibull_lik(x[1],x[2], x[3]),
                 par = c(1/initial_rate,1, .5),
                 lower=c(0,0,0) + .0000000001,
                 upper=c(Inf, Inf, 1 - .0000000001),
                 method="L-BFGS-B")
    tau <- opt$par[3]
  }
  if(opt$convergence != 0)
    warning(warningCondition(
      paste0("Weibull fit did not converge (optim code ", opt$convergence,
             if(!is.null(opt$message) && nzchar(opt$message))
               paste0(": ", opt$message) else "", ")."),
      class = c("thi_nonconvergence", "thi_condition")))
  times <- seq(from=0,to=MAX_YEARS*12, by=1)
  test_surv_cond <- 1 - pweibull(times, scale=opt$par[1],shape=opt$par[2])

  # Calculate competing risk survival function
  aids_surv <- 1 - aids_dist(times)
  surv <- test_surv_cond * aids_surv * tau + aids_surv * (1 - tau)

  list(survival=surv,
       times=times,
       tau=tau,
       test_surv_cond=test_surv_cond,
       aids_surv=aids_surv)
}

# Estimates the misreporting parameters among HIV positives with observed
# report_pos (FIX_PLAN.md D1, D12): ptruth = P(report | treated),
# ptreated = P(treated | report). Computed as weighted proportions rather
# than by positional indexing of a contingency table, so single-valued
# report_pos cannot silently select the wrong table column.
.estimate_misreport <- function(treated, report_pos, hiv, weights){
  ok <- hiv & !is.na(hiv) & !is.na(report_pos)
  w_treated <- sum(weights[ok & treated])
  w_report <- sum(weights[ok & report_pos])
  w_both <- sum(weights[ok & treated & report_pos])
  if(w_treated <= 0)
    stop("Unable to estimate ptruth: no treated cases with non-missing report_pos. Supply ptruth and ptreated explicitly.")
  if(w_report <= 0)
    stop("Unable to estimate ptreated: no HIV positive respondents with non-missing report_pos report being diagnosed. Supply ptruth and ptreated explicitly.")
  list(ptruth = w_both / w_treated, ptreated = w_both / w_report)
}

.assert <- function(..., msg=NULL){
  conds <- list(...)
  exprs <- as.list(substitute(list(...)))[-1]
  for(i in seq_along(conds)){
    ok <- conds[[i]]
    if(!(is.logical(ok) && !anyNA(ok) && all(ok))){
      if(is.null(msg))
        msg <- paste(deparse(exprs[[i]]), "is not true.")
      stop(msg)
    }
  }
  invisible(TRUE)
}

#checks testing_incidence parameters and throws errors if they are invalid
.check_params <- function(report_pos, biomarker_art, low_viral, hiv,
                          ever_test, last_test, last_upper,
                          age, testing_debut_age,
                          weights,distribution, test_pop,
                          ptruth, ptreated,
                          aids_dist,
                          age_breaks, subset, uniform_missreport){
  n <- length(report_pos)
  if(n < 3)
    stop("Too few observations to perform estimation")
  if(!is.numeric(testing_debut_age) || length(testing_debut_age) != 1 ||
     !is.finite(testing_debut_age) || testing_debut_age < 0)
    stop("testing_debut_age must be a single non-negative number")
  n1 <- length(biomarker_art)
  .assert(n == n1, msg = paste0("biomarker_art is of length ", n1, " expecting ", n))
  n1 <- length(low_viral)
  .assert(n == n1, msg = paste0("low_viral is of length ", n1, " expecting ", n))
  n1 <- length(hiv)
  .assert(n == n1, msg = paste0("hiv is of length ", n1, " expecting ", n))
  n1 <- length(ever_test)
  .assert(n == n1, msg = paste0("ever_test is of length ", n1, " expecting ", n))
  n1 <- length(last_test)
  .assert(n == n1, msg = paste0("last_test is of length ", n1, " expecting ", n))
  n1 <- length(last_upper)
  .assert(n == n1, msg = paste0("last_upper is of length ", n1, " expecting ", n))
  if(!is.null(age)){
    n1 <- length(age)
    .assert(n == n1, msg = paste0("age is of length ", n1, " expecting ", n))
  }
  n1 <- length(weights)
  .assert(n == n1, msg = paste0("weights is of length ", n1, " expecting ", n))
  # Zeros are permitted: replicate weights legitimately assign zero weight
  # to units outside a resample.
  if(!is.numeric(weights) || anyNA(weights) || any(weights < 0) ||
     sum(weights) <= 0)
    stop("weights must be non-negative numbers with no missing values and a positive sum")
  if(!is.null(subset)){
    .assert(is.logical(subset), length(subset) == n)
    subset[is.na(subset)] <- FALSE
    report_pos <- report_pos[subset]
    biomarker_art <- biomarker_art[subset]
    low_viral <- low_viral[subset]
    hiv <- hiv[subset]
    ever_test <- ever_test[subset]
    last_test <- last_test[subset]
    last_upper <- last_upper[subset]
    age <- age[subset]
    weights <- weights[subset]
  }
  # A sample (or stratum) with no HIV positives is estimable: the observed
  # undiagnosed stock is zero, so incidence is zero (FIX_PLAN.md D13). HIV
  # negatives are always required: they are the testing-history fitting
  # population and the denominator of the incidence rate.
  .assert(sum(weights[!hiv & !is.na(hiv)]) > 0,
          msg="At least one HIV negative respondent is required.")
  if(test_pop == "undiagnosed")
    .assert(sum(weights[hiv & !is.na(hiv)]) > 0,
            msg="test_pop='undiagnosed' requires HIV positive respondents.")

  # report_pos is only used among HIV positives (misreporting tables and
  # the undiagnosed proportions), so the estimable requirement is at least
  # one HIV positive respondent with an observed value (FIX_PLAN.md D12);
  # single-valued report_pos (e.g. a stratum where no positive reports
  # being diagnosed) is a boundary, not an error.
  if(sum(weights[hiv & !is.na(hiv)]) > 0)
    .assert(sum(weights[hiv & !is.na(hiv) & !is.na(report_pos)]) > 0,
            msg="report_pos must be non-missing for at least one HIV positive respondent.")

  # ever_test carries no blanket two-value requirement (FIX_PLAN.md D14):
  # an all-tested fitting population is the tau = 1 boundary, handled in
  # the survival fits, and an all-never-tested one errors there with a
  # specific message. tau is identified within the fitting population, not
  # the full sample, so the requirement lives at the fit.
  .assert(all(na.omit(last_upper >= last_test)),
          msg="last_upper must be greater than or equal to last_test.")
  .assert(all(na.omit(age >= testing_debut_age)),
          msg="All non-missing age values must be greater than or equal to testing_debut_age.")
  .assert(all(na.omit(age < 100)),
          msg="All non-missing age values must be less than 100.")
  .assert(distribution != "empirical" || testing_debut_age == 0, msg = "The empirical distribution may only be used when testing_debut_age=0")

  if(!is.null(age_breaks)){
    .assert(age_breaks > min(age, na.rm=TRUE), msg= "age_breaks: break points must all be greater than the smallest age value")
    .assert(age_breaks < max(age, na.rm=TRUE), msg= "age_breaks: break points must all be smaller than the largest age value")
  }
  TRUE
}

#' Incidence from testing history
#'
#' @param report_pos A logical vector indicating whether each subject reported a positive hiv status
#' @param biomarker_art A logical vector indicating whether ART biomarkers are present.
#' This should only be TRUE for HIV positive subjects; values set on HIV negative
#' records are ignored when estimating misreporting, with a warning. NA if test not done.
#' @param low_viral A logical vector indicating whether an HIV positive subject has
#' viral load <=1000. This should only be TRUE for HIV positive subjects (an
#' uninfected person trivially has a low viral load); values set on HIV negative
#' records are ignored when estimating misreporting, with a warning. NA if test not done.
#' @param hiv A logical vector indicating hiv status
#' @param ever_test A logical vector indicating whether the subject had ever had an hiv test.
#' @param last_test A numeric vector indicating the time since last hiv test in months. If testing times are binned into buckets, this is the lower bound of the months since last hiv test.
#' @param age A numeric vector indicating the age of each subject in years.
#' @param testing_debut_age The age at which individuals begin engaging in regular testing.
#' @param last_upper A numeric vector indicating the upper bound of the months since last hiv test for each individual.
#' @param weights Survey weights
#' @param distribution Either "empirical", or "weibull." This controls the family of distribution used to
#' model time since last test. "empirical" may not be used with binned testing times.
#' @param test_pop If "negative", the time since last test is calculated among the HIV- population, otherwise it is calculated among those who report being undiagnosed.
#' @param ptruth The proportion of the diagnosed hiv positive population that would report being hiv positive.
#' If NULL, this is estimated using biomarker_art and low_viral.
#' @param ptreated The proportion of hiv positive individuals with positive biomarker_art or low_viral.
#' If NULL, this is estimated from the data.
#' @param age_breaks age stratification break points.
#' @param aids_dist The distribution function of time from infection to aids in months.
#' @param uniform_missreport If true, the rate of misreporting of undiagnosed status is considered uniform over the age strata.
#' @param subset An optional vector specifying a subset of observations on which to perform the analysis. If uniform_missreport is TRUE, ptruth and ptreated are calculated over the full data.
#' @details
#' When time since last test is grouped into bins, last_upper should always be greater than last_test,
#'  and may be infinite (e.g. test was  > 24 months ago). Those with missing data or who never had an hiv test
#' should be assigned NA for both their lower and upper bound.
#' @return A data.frame of class test_inc with elements:
#' 'incidence': the estimated incidence.
#' 'transmission rate': the estimated transmission rate.
#' 'pundiag': The estimated proportion of positive cases that are undiagnosed after removing treated cases and adjusting for misreporting.
#' 'psay_undiag': The proportion of positive cases that report being undiagnosed.
#' 'pmiss_class': the proportion whose diagnosis status is incorrectly reported by the individual and are observed as treated due to viral load or art biomarkers.
#' 'phiv': The proportion with a positive diagnosis.
#' 'ptester': The model-based estimate of the proportion of the population that engages in testing.
#' 'mean_time_since_last_test': the mean time since last test in years.
#' 'tid': mean time between infection and diagnosis in years.
#' 'ptruth' the proportion of positive individuals that correctly report their status.
#' 'ptreated': the proportion of positive individuals who are identified as treated by viral load or biomarker.
#'
#' @examples
#'   data(tstdat)
#'   tstdat$age <- rep(15:64, 200)
#'
#'
#'   inc <- with(tstdat, testing_incidence(report_pos, hiv,
#'                                         ever_test, last_test,
#'                                         biomarker_art=biomarker_art, low_viral=low_viral))
#'   inc
#'
#'   # Using last test times divided into bins
#'   tstdat$last_test_lower <- 24
#'   tstdat$last_test_upper <- Inf
#'   tstdat$last_test_lower[tstdat$last_test < 6] <- 0
#'   tstdat$last_test_upper[tstdat$last_test < 6] <- 6
#'   tstdat$last_test_lower[tstdat$last_test >= 6 & tstdat$last_test < 12] <- 6
#'   tstdat$last_test_upper[tstdat$last_test >= 6 & tstdat$last_test < 12] <- 12
#'   tstdat$last_test_lower[tstdat$last_test >= 12 & tstdat$last_test < 24] <- 12
#'   tstdat$last_test_upper[tstdat$last_test >= 12 & tstdat$last_test < 24] <- 24
#'   inc <- with(tstdat, testing_incidence(report_pos, hiv,
#'                                         ever_test, last_test_lower, last_test_upper,
#'                                         biomarker_art=biomarker_art, low_viral=low_viral))
#'   inc
#'
#'   # HIV testing starts at age 13
#'   inc <- with(tstdat, testing_incidence(report_pos, hiv,
#'                                         ever_test, last_test,
#'                                         biomarker_art=biomarker_art, low_viral=low_viral,
#'                                         age=age,testing_debut_age=13))
#'   inc
#'
#'   # Stratify by age
#'   inc <- with(tstdat, testing_incidence(report_pos, hiv,
#'                                         ever_test, last_test,
#'                                         biomarker_art=biomarker_art, low_viral=low_viral,
#'                                         age=age,testing_debut_age=13,age_breaks=c(25,35,45,55)))
#'   inc
#'
#'   # Pooled estimate probability of miss-reporting diagnosis status across groups
#'   inc <- with(tstdat, testing_incidence(report_pos, hiv,
#'                                         ever_test, last_test,
#'                                         biomarker_art=biomarker_art, low_viral=low_viral,
#'                                         age=age,testing_debut_age=13,
#'                                         age_breaks=c(25,35,45,55),
#'                                         uniform_missreport=TRUE))
#'   inc
#' @export
testing_incidence <- function(report_pos, hiv,
                              ever_test, last_test, last_upper = last_test,
                              biomarker_art=rep(FALSE, length(report_pos)),
                              low_viral=rep(FALSE, length(report_pos)),
                              age=NULL, testing_debut_age=0,
                              weights=rep(1, length(report_pos)) / length(report_pos),
                              distribution=c("weibull","empirical"), test_pop=c("negative","undiagnosed"),
                              ptruth=NULL, ptreated=NULL,
                              aids_dist = function(x) pweibull(x / 12, scale=1/0.086, shape=2.516),
                              age_breaks=NULL,
                              subset=NULL,
                              uniform_missreport=FALSE){

  test_pop <- match.arg(test_pop)
  distribution <- match.arg(distribution)
  if(!is.null(age_breaks))
    age_breaks <- sort(age_breaks)

  .check_params(report_pos, biomarker_art, low_viral, hiv,
                ever_test, last_test, last_upper,
                age, testing_debut_age,
                weights,distribution, test_pop,
                ptruth, ptreated,
                aids_dist,
                age_breaks, subset, uniform_missreport)

  # Function Parameters
  params <- list(report_pos=report_pos, biomarker_art=biomarker_art, low_viral=low_viral, hiv=hiv,
                 ever_test=ever_test, last_test=last_test, last_upper=last_upper,
                 age=age, testing_debut_age=testing_debut_age,
                 weights=weights,
                 distribution=distribution, test_pop=test_pop,
                 ptruth=ptruth, ptreated=ptreated,
                 aids_dist=aids_dist,
                 age_breaks=age_breaks,
                 subset=subset,
                 uniform_missreport=uniform_missreport)

  # The misreporting model defines treatment biomarkers among HIV-positives
  # (FIX_PLAN.md D1): an uninfected person trivially has low viral load, so
  # biomarker flags on HIV-negative records carry no information about
  # misreporting and are ignored, with a warning.
  neg_treated <- sum((low_viral | biomarker_art) & !hiv, na.rm = TRUE)
  if(neg_treated > 0)
    warning(warningCondition(
      paste0(neg_treated, " HIV-negative records have low_viral or ",
             "biomarker_art set; they are ignored when estimating ptruth ",
             "and ptreated."),
      class = c("thi_neg_treated", "thi_condition")))
  treated <- (low_viral | biomarker_art) & hiv
  treated[is.na(treated)] <- FALSE

  if(!is.null(age_breaks)){
    if(any(treated)){
      if(uniform_missreport && (is.null(ptruth) || is.null(ptreated))){
        mr <- .estimate_misreport(treated, report_pos, hiv, weights)
        if(is.null(ptruth))
          ptruth <- mr$ptruth
        if(is.null(ptreated))
          ptreated <- mr$ptreated
      }
    }else{
      if(is.null(ptruth))
        ptruth <- 1
      if(is.null(ptreated))
        ptreated <- 0
    }
    if(!is.null(subset)){
      subset[is.na(subset)] <- FALSE
      report_pos <- report_pos[subset]
      biomarker_art <- biomarker_art[subset]
      low_viral <- low_viral[subset]
      hiv <- hiv[subset]
      ever_test <- ever_test[subset]
      last_test <- last_test[subset]
      last_upper <- last_upper[subset]
      age <- age[subset]
      weights <- weights[subset]
    }
    age_breaks <- sort(age_breaks)
    na_age <- sum(is.na(age))
    if(na_age > 0)
      warning(warningCondition(
        paste0(na_age, " records with missing age are excluded from the ",
               "age-stratified estimation."),
        class = c("thi_missing_age", "thi_condition")))
    sub_estimates <- list()
    lower <- c()
    upper <- c()
    mu <- c()
    k <- length(age_breaks) + 1
    for(i in seq_len(k)){
      ua <- if(i > length(age_breaks)) Inf else age_breaks[i]
      la <- if(i == 1) testing_debut_age else age_breaks[i-1]
      sub <- !is.na(age) & age < ua & age >= la
      lower[i] <- la
      upper[i] <- ua
      mu[i] <- sum(sub * weights, na.rm=TRUE) / sum((!is.na(age)) * weights, na.rm=TRUE)
      if(sum(sub) == 0){
        stop("No observations in age group")
      }
      # The HIV-negative-biomarker warning was already emitted once above
      # for the full data; the per-stratum fits would repeat it k times.
      # uniform_missreport is intentionally not forwarded: when it is TRUE
      # the pooled ptruth/ptreated were computed above and are passed
      # explicitly, so each sub-fit takes the supplied-values path.
      ti <- withCallingHandlers(
        testing_incidence(report_pos = report_pos[sub], hiv = hiv[sub],
                          ever_test = ever_test[sub],
                          last_test = last_test[sub],
                          last_upper = last_upper[sub],
                          biomarker_art = biomarker_art[sub],
                          low_viral = low_viral[sub],
                          age = age[sub],
                          testing_debut_age = testing_debut_age,
                          weights = weights[sub],
                          distribution = distribution, test_pop = test_pop,
                          ptruth = ptruth, ptreated = ptreated,
                          aids_dist = aids_dist,
                          age_breaks = NULL),
        thi_neg_treated = function(w) invokeRestart("muffleWarning"))
      sub_estimates[[i]] <- ti
    }
    ph <- sapply(sub_estimates, function(x) x$phiv)
    pu <- sapply(sub_estimates, function(x) x$pundiag)
    lower <- lower * 12
    upper <- pmin(MAX_YEARS, upper) * 12
    # Undiagnosed person-time is observable only while a person remains
    # inside the survey frame, so the expected-person-time integrals are
    # capped at the frame's maximum age (D9, FIX_PLAN.md). The cap applies
    # to the integration limit only: `upper` also defines group membership
    # for asub below, and a member whose floored age-month equals the cap
    # must contribute exactly 0 (the pmax guard), not index cumtid[0].
    frame_max <- ceiling(max(age, na.rm = TRUE) * 12)
    Q <- matrix(0,nrow=k,ncol=k)

    for(i in seq_len(k)){
      for(j in i:k){
        tid <- attr(sub_estimates[[i]], "survival_distribution")$survival
        cumtid <- c(0, cumsum(tid))
        gsel <- !is.na(age) & (age < upper[i] / 12) & (age >= lower[i] / 12)
        asub <- floor(age[gsel] * 12)
        int <- cumtid[pmax(pmin(upper[j], frame_max) - asub, 1)] - cumtid[pmax(1, lower[j] - asub)]
        Q[j,i] <- weighted.mean(int, weights[gsel])
      }
    }
    # A stratum with no positives has zero undiagnosed stock; its pu is NA
    # (undefined conditional), so the product is formed via the stock
    # directly (FIX_PLAN.md D13).
    cvec <- ifelse(ph > 0, pu * ph * mu, 0)
    # Incidence rates are constrained to be non-negative: the system
    # c = (Q/12) y is solved by non-negative least squares (D10,
    # FIX_PLAN.md). When the unconstrained solution is already positive,
    # this equals the exact triangular solve; when a group would go
    # negative it is clamped to the zero boundary and the remaining stock
    # is redistributed by least squares.
    yfit <- nnls(Q / 12, cvec)
    incidence <- yfit$x / ((1-ph)*mu)
    if(any(yfit$x == 0)){
      ulab <- upper / 12
      ulab[ulab == MAX_YEARS] <- Inf
      zero_groups <- paste0("[", lower[yfit$x == 0] / 12, ", ",
                            ulab[yfit$x == 0], ")", collapse = ", ")
      warning(warningCondition(
        paste0("Incidence in age group(s) ", zero_groups, " was estimated ",
               "at the zero boundary. The age stratification is likely ",
               "finer than the data support; consider fewer or wider age ",
               "groups, uniform_missreport = TRUE, or supplying ptruth ",
               "and ptreated."),
        class = c("thi_boundary", "thi_condition")))
    }
    transmission <- incidence * (1 - ph) / ph
    result <- do.call(rbind, sub_estimates)
    result$incidence <- incidence
    result$transmission <- transmission
    pooled_inc <- sum(result$incidence * mu * (1 - result$phiv)) / sum(mu * (1 - result$phiv))
    pooled_phiv <- sum(result$phiv * mu)
    pooled_trans <- pooled_inc * (1 - pooled_phiv) / pooled_phiv
    result <- rbind(result, c(pooled_inc, pooled_trans, rep(NA, ncol(result) - 2)))
    attr(result, "Q") <- Q
    attr(result, "c") <- cvec
    attr(result, "lower") <- lower
    attr(result, "upper") <- upper
    attr(result, "survival_distribution") <- lapply(sub_estimates,
                                                    function(x) attr(x, "survival_distribution"))
    upper[upper == MAX_YEARS * 12] <- Inf
    row.names(result) <- c(paste0("[", lower / 12, ", ", upper / 12, ")"), "pooled")
    attr(result, "params") <- params
    class(result) <- c("test_inc","data.frame")
    return(result)
  }

  if(!is.null(subset)){
    subset[is.na(subset)] <- FALSE
    if(uniform_missreport){
      # Adjust for misreporting of HIV status over the total population
      if(any(treated)){
        if(is.null(ptruth) || is.null(ptreated)){
          mr <- .estimate_misreport(treated, report_pos, hiv, weights)
          if(is.null(ptruth))
            ptruth <- mr$ptruth
          if(is.null(ptreated))
            ptreated <- mr$ptreated
        }
      }else{
        if(is.null(ptruth))
          ptruth <- 1
        if(is.null(ptreated))
          ptreated <- 0
      }
    }
    report_pos <- report_pos[subset]
    biomarker_art <- biomarker_art[subset]
    low_viral <- low_viral[subset]
    hiv <- hiv[subset]
    ever_test <- ever_test[subset]
    last_test <- last_test[subset]
    last_upper <- last_upper[subset]
    age <- age[subset]
    weights <- weights[subset]
    treated <- treated[subset]
  }

  # Adjust for misreporting of HIV status. The misreporting parameters are
  # defined among HIV-positives (FIX_PLAN.md D1).
  if(any(treated)){
    if(is.null(ptruth) || is.null(ptreated)){
      mr <- .estimate_misreport(treated, report_pos, hiv, weights)
      if(is.null(ptruth))
        ptruth <- mr$ptruth
      if(is.null(ptreated))
        ptreated <- mr$ptreated
    }
  }else{
    if(is.null(ptruth))
      ptruth <- 1
    if(is.null(ptreated))
      ptreated <- 0
  }
  pmiss_class <- 1 - (ptruth + ptreated * ( 1 - ptruth))

  if(!is.null(age)){
    time_at_risk <- (age - testing_debut_age) * 12
    na_age <- sum(is.na(age))
    if(na_age > 0)
      warning(warningCondition(
        paste0(na_age, " records with missing age are dropped from the ",
               "testing-history fit."),
        class = c("thi_missing_age", "thi_condition")))
  }else{
    time_at_risk <- rep(MAX_YEARS*12, length(last_test))
  }

  # Weighted proportions among HIV positives with observed report_pos,
  # robust to report_pos taking a single value there (FIX_PLAN.md D12).
  # With no positives at all, the conditional proportions are undefined
  # (FIX_PLAN.md D13).
  has_pos <- sum(weights[hiv & !is.na(hiv)]) > 0
  if(has_pos){
    hrp <- hiv & !is.na(hiv) & !is.na(report_pos)
    psay_undiag <- sum(weights[hrp & !report_pos]) / sum(weights[hrp])
    # proportion that say undiagnosed and are not observed to be treated
    ppos_undiag <- sum(weights[hrp & !report_pos & !treated]) / sum(weights[hrp])
  }else{
    psay_undiag <- NA_real_
    ppos_undiag <- NA_real_
  }

  phiv <- sum(weights[hiv & !is.na(hiv)]) / sum(weights[!is.na(hiv)])

  # Calculate mean time since last test
  if(test_pop == "negative")
    ln_sub <- !hiv & !is.na(hiv)
  else
    ln_sub <- !report_pos & !is.na(report_pos) & hiv & !is.na(hiv) & !treated
  # Records with missing age (missing time at risk) are dropped from the
  # fit rather than imputed (FIX_PLAN.md D4).
  ln_sub <- ln_sub & !is.na(time_at_risk)
  if(distribution == "empirical"){
    if(!all(na.omit(last_test == last_upper))){
      stop("The empirical distribution can only be used for non-binned testing times.")
    }
    surv_dist <- .fit_dist_empirical(last_test[ln_sub], ever_test[ln_sub],
                                     weights[ln_sub], time_at_risk[ln_sub], aids_dist)
  }else{
    surv_dist <- .fit_dist_weibull(last_test[ln_sub], last_upper[ln_sub], ever_test[ln_sub],
                                     weights[ln_sub], time_at_risk[ln_sub], aids_dist)
  }
  # E[TSLT] and E[TID] as plain sums of S(t) over the integer-month grid:
  # exact under the discrete-month convention E[T] = sum_{t>=0} P(T > t).
  # Ruled 2026-08-18 (FIX_PLAN.md D2): keep this convention; do not replace
  # with the trapezoid rule.
  m2 <- sum(surv_dist$test_surv_cond)
  tid <- sum(surv_dist$survival)
  ptester <- surv_dist$tau

  # The misreporting adjustment can overshoot on noisy data or misspecified
  # ptruth/ptreated; the undiagnosed proportion is floored at 0 (D11,
  # FIX_PLAN.md).
  pundiag <- 1 - (1 - ppos_undiag) / (ptruth + ptreated * ( 1 - ptruth))
  if(has_pos && pundiag < 0){
    warning(warningCondition(
      paste0("The misreporting-adjusted undiagnosed proportion was negative (",
             signif(pundiag, 3), ") and has been floored at 0. The supplied ",
             "or estimated ptruth/ptreated may be inconsistent with the ",
             "observed reporting rates."),
      class = c("thi_boundary", "thi_condition")))
    pundiag <- 0
  }
  # Calculate incidence
  tid <- tid / 12
  if(has_pos){
    inc <- pundiag * phiv / (tid * (1-phiv))
    # Calculate transmission rate
    trans <- pundiag / tid
  }else{
    # No positives: the observed undiagnosed stock P(U) is zero, so the
    # incidence rate is zero (FIX_PLAN.md D13). Per-infected quantities
    # are undefined.
    inc <- 0
    trans <- NA_real_
  }

  # Format return object
  result <- data.frame(list(incidence=inc,
                 transmission=trans,
                 pundiag=pundiag,
                 psay_undiag=psay_undiag,
                 pmiss_class=pmiss_class,
                 phiv=phiv,
                 ptester=ptester,
                 mean_time_since_last_test=m2 / 12,
                 tid=tid,
                 ptruth=ptruth,
                 ptreated=ptreated,
                 n=length(report_pos)))
  row.names(result) <- "estimate"
  attr(result, "survival_distribution") <- surv_dist
  attr(result, "params") <- params
  class(result) <- c("test_inc","data.frame")
  result
}


#' Calculates bootstrap variability estimates
#' @param incidence a test_inc object returned by testing_incidence.
#' @param nrep The number of bootstrap replications (ignored if rep_weights is not null.
#' @param rep_weights A dataframe of replicate weights.
#' @param type The type of resampling weights. See svrepdesign.
#' @param combined_weights TRUE if the rep_weights already include the sampling weights. This is usually the case.
#' @param show_progress If TRUE, prints bootstrap progress. This may also be a callback function taking one parameter equal to the index of the current replicate.
#' @param ... additional parameters to svrepdesign.
#' @examples
#'   data(tstdat)
#'   tstdat$age <- rep(15:64, 200)
#'
#'
#'   inc <- with(tstdat, testing_incidence(report_pos, hiv,
#'                                         ever_test, last_test,
#'                                         biomarker_art=biomarker_art, low_viral=low_viral))
#'
#'   # Simple random sample bootstrap with 5 replicates.
#'   bootstrap_incidence(inc,nrep=5, show_progress=FALSE)
#'
#' @export
bootstrap_incidence <- function(incidence,
                                nrep=1000,
                                rep_weights=NULL,
                                type=c("BRR", "Fay", "JK1","JKn","bootstrap","other"),
                                combined_weights=TRUE,
                                show_progress=TRUE, ...){
  type <- match.arg(type)
  if(is.null(rep_weights) &&
     (!is.numeric(nrep) || length(nrep) != 1 || !is.finite(nrep) ||
      nrep < 2 || nrep != round(nrep)))
    stop("nrep must be a whole number of at least 2")

  params <- attr(incidence, "params")
  testing_debut_age <- params$testing_debut_age
  distribution <- params$distribution
  test_pop <- params$test_pop
  ptruth <- params$ptruth
  ptreated <- params$ptreated
  aids_dist <- params$aids_dist
  age_breaks <- params$age_breaks
  subset <- params$subset
  uniform_missreport <- params$uniform_missreport


  dat <- params[c('report_pos', 'biomarker_art', 'low_viral', 'hiv',
                                'ever_test', 'last_test', 'last_upper',
                                'age','weights','subset')]
  fun <- function(data, weights=NULL){
    if(!is.null(weights))
      data$weights <- weights
    # The package's data-convention and convergence warnings were already
    # emitted by the fit being bootstrapped; repeating them for every
    # replicate is noise (author ruling 2026-08-18, FIX_PLAN.md item 3.5).
    withCallingHandlers(
    with(data, testing_incidence(report_pos=report_pos, biomarker_art=biomarker_art,
                                 low_viral=low_viral, hiv=hiv, ever_test=ever_test,
                                 last_test=last_test, last_upper=last_upper, weights=weights,
                                 age=age, testing_debut_age=testing_debut_age, distribution = distribution,
                                 ptruth=ptruth, ptreated=ptreated,
                                 aids_dist=aids_dist,
                                 age_breaks=age_breaks,
                                 subset=subset,
                                 test_pop=test_pop, uniform_missreport = uniform_missreport)),
    thi_condition = function(w) invokeRestart("muffleWarning"))
  }
  if(is.null(rep_weights)){
    result <- .srs_bootstrap(dat, fun, nrep=nrep, show_progress=show_progress)
  }else{
    result <- .replicate_bootstrap(dat, dat$weights, rep_weights, fun, type=type,
                                  combined_weights = combined_weights, show_progress=show_progress, ...)
  }
  result
}


# Performs a bootstrap assuming a simple random sample
# @param dat a data.frame
# @param fun a function taking a dataframe as a parameter
# @param nrep the number of replicates
# @param show_progress print progress
.srs_bootstrap <- function(dat, fun, nrep=1000, show_progress=TRUE){
  value <- as.matrix(fun(dat))
  n <- max(sapply(dat, length))
  nr <- nrow(value)
  nc <- ncol(value)

  errors <- list()
  estimates <- array(NA, dim=c(nr, nc, nrep))
  for(i in seq_len(nrep)){
    if(is.function(show_progress))
      show_progress(i)
    else if(show_progress)
      cat(".")
    samp <- sample.int(n, n, replace=TRUE)
    boot <- lapply(dat, function(x) x[samp])
    val <- try(as.matrix(fun(boot)), silent=TRUE)
    if(!inherits(val, "try-error"))
      estimates[,,i] <- val
    else
      errors[[length(errors) + 1]] <- val
  }
  if(!is.function(show_progress) && show_progress)
    cat("\n")
  if(length(errors) > 0)
    warning(warningCondition(
      paste0(length(errors), " of ", nrep, " bootstrap replicates failed; ",
             "variance estimates use the ", nrep - length(errors),
             " successful replicates. Inspect $errors on the result."),
      class = c("thi_boot_failures", "thi_condition")))
  vars <- matrix(NA,nrow=nr,ncol=nc)
  for(i in seq_len(nr)){
    for(j in seq_len(nc)){
      if(!all(is.na(estimates[i,j,])))
        vars[i,j] <- var(estimates[i,j,], na.rm=TRUE)
    }
  }
  bb <- list(value=value,
             var = vars,
             replicates=estimates,
             nrep=nrep,
             n_success=nrep - length(errors),
             errors=errors)
  class(bb) <- c("inc_boot_est","list")
  bb
}

# Performs bootstrap variance estimation using replicate weights
# @param dat a dataframe
# @param weights the survey wieghts
# @param rep_weights a dataframe of replicate wieghts
# @param fun The function to be applied. takes a data.frame and a vector of wieghts as parameters, and returns a matrix
# @param type The type of resampling weights. See svrepdesign.
# @param combined_weights TRUE if the rep_weights already include the sampling weights. This is usually the case.
# @param show_progress print bootstrap progress
# @param ... additional parameters to svrepdesign.
.replicate_bootstrap <- function(dat, weights, rep_weights, fun,
                                type=c("BRR", "Fay", "JK1","JKn","bootstrap","other"),
                                combined_weights=TRUE,
                                show_progress=TRUE, ...){
  type <- match.arg(type)
  not_miss <- (rowSums(is.na(rep_weights)) + is.na(weights)) < 0.5
  if(sum(not_miss) < 2)
    stop("Too few observations with non-missing rep_weights and weights")
  dat <- lapply(dat,function(x) x[not_miss])#dat[not_miss,]
  weights <- weights[not_miss]
  rep_weights <- rep_weights[not_miss, , drop=FALSE]

  # The centring coefficient must come from the same observations as the
  # replicates, so the point estimate is computed after the filtering above.
  values <- as.matrix(fun(dat, weights))

  nr <- nrow(values)
  nc <- ncol(values)

  rep_design <- survey::svrepdesign(repweights=rep_weights,weights=weights,
                                    data=dat,
                                    combined.weights=combined_weights,
                                    type=type, ...)
  scale <- rep_design$scale
  rscales <- rep_design$rscales
  mse <- rep_design$mse

  rep_weights <- weights(rep_design)
  nrep <- ncol(rep_weights)

  errors <- list()
  estimates <- array(NA, dim=c(nr, nc, nrep))
  for(i in seq_len(nrep)){
    if(is.function(show_progress))
      show_progress(i)
    else if(show_progress)
      cat(".")
    val <- try(as.matrix(fun(dat, rep_weights[,i])), silent=TRUE)
    if(!inherits(val, "try-error"))
      estimates[,,i] <- val
    else
      errors[[length(errors) + 1]] <- val
  }
  if(!is.function(show_progress) && show_progress)
    cat("\n")
  if(length(errors) > 0)
    warning(warningCondition(
      paste0(length(errors), " of ", nrep, " replicate-weight fits failed; ",
             "variance estimates use the ", nrep - length(errors),
             " successful replicates. Inspect $errors on the result."),
      class = c("thi_boot_failures", "thi_condition")))
  vars <- matrix(NA,nrow=nr,ncol=nc)
  for(i in seq_len(nr)){
    for(j in seq_len(nc)){
      if(!all(is.na(estimates[i,j,])))
        vars[i,j] <- svrVar(estimates[i,j,], scale, rscales, mse=mse,coef=values[i,j])
    }
  }
  bb <- list(value=values,
             var = vars,
             replicates=estimates,
             nrep=nrep,
             n_success=nrep - length(errors),
             errors=errors)
  class(bb) <- c("inc_boot_est","list")
  bb
}

#' print bootstrap
#' @param x a inc_boot_est object
#' @param ... additional parameters for summary.inc_boot_est
#' @export
print.inc_boot_est <- function(x, ...){
  if(!is.null(x[["n_success"]]))
    cat(x[["n_success"]], "of", x[["nrep"]], "bootstrap replicates succeeded.\n")
  res <- summary(x,...)
  print(res)
  invisible(x)
}

#' summary of incidence bootstrap
#' @param object a inc_boot_est object
#' @param conf_level confidence level for intervals
#' @param ... additional parameters for print.data.frame
#' @export
summary.inc_boot_est <- function(object, conf_level=.95, ...){
  if(!is.null(object[["n_success"]]) && object[["n_success"]] < object[["nrep"]])
    warning(warningCondition(
      paste0("Only ", object[["n_success"]], " of ", object[["nrep"]],
             " bootstrap replicates succeeded; standard errors and ",
             "intervals use the successful replicates only."),
      class = c("thi_boot_failures", "thi_condition")))
  cival <- qnorm(1 - (1 - conf_level) / 2)

  val <- object$value[,1]
  v <- object$var[,1]
  res <- data.frame(incidence=val,
                    se=sqrt(v),
                    ci_lower=val - cival * sqrt(v),
                    ci_upper=val + cival * sqrt(v))

  val <- object$value[,2]
  v <- object$var[,2]
  res2 <- data.frame(transmission=val,
                     se=sqrt(v),
                     ci_lower=val - cival * sqrt(v),
                     ci_upper=val + cival * sqrt(v))
  #res <- cbind(res,res2,x$value[,-c(1,2), drop=FALSE])
  res <- cbind(res,res2)
  res
}


