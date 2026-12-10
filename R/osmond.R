#' Osmond incidence estimator
#'
#' Estimates incidence from a cross-sectional survey by treating each
#' participant as a retrospective cohort member observed from the debut of
#' the risk behaviour to the interview (Osmond et al., 1994). The estimate is
#' the weighted number of infections divided by the weighted person-years at
#' risk.
#'
#' @param hiv A logical vector indicating hiv status.
#' @param age A numeric vector indicating the age of each subject in years.
#' @param debut_age The age in years at which each subject began the risk
#'   behaviour. Either a numeric vector with one value per subject, or a
#'   single number applied to all subjects.
#' @param weights Survey weights.
#' @param subset An optional logical vector specifying a subset of
#'   observations on which to perform the analysis.
#' @details
#' The time at risk of a subject is \code{age - debut_age}. HIV negative
#' subjects contribute their full time at risk to the person-years. HIV
#' positive subjects contribute half of it, which places infection at the
#' midpoint between debut and interview.
#'
#' The estimator assumes that all subjects were HIV negative at debut, that
#' the hazard of infection is constant over time since debut and over the
#' calendar period the exposure windows span, that the product of the hazard
#' and the time at risk is small, that HIV positive and HIV negative people
#' are equally likely to be sampled, and that debut age is accurately
#' reported. The estimate is an average hazard over the time since debut.
#' The estimate returned by \code{\link{testing_incidence}} is an average
#' over the time between infection and diagnosis, so the two cover different
#' periods and are not directly comparable. Use \code{subset} to
#' restrict the analysis to subjects with short exposure (for example, the
#' young), where the assumptions are most plausible.
#'
#' Records with missing \code{hiv}, \code{age} or \code{debut_age} are
#' dropped with a warning. It is an error for any remaining record to have
#' \code{age} less than \code{debut_age}.
#'
#' No variance estimate is provided, and the result cannot be passed to
#' \code{\link{bootstrap_incidence}}.
#' @return A data.frame of class osmond_inc with elements:
#' 'incidence': the estimated incidence per person-year.
#' 'infections': the weighted number of HIV positive subjects.
#' 'person_years': the weighted person-years at risk.
#' 'mean_time_at_risk': the weighted mean time at risk in years.
#' 'n': the number of records used.
#' @references
#' Osmond DH, Page K, Wiley J, et al. HIV infection in homosexual and
#' bisexual men 18 to 29 years of age: the San Francisco Young Men's Health
#' Study. Am J Public Health 1994;84(12):1933-1937.
#' @examples
#'   hiv <- c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
#'   age <- c(19, 24, 22, 18, 21, 23)
#'   debut_age <- c(17, 16, 18, 17, 15, 19)
#'   osmond_incidence(hiv, age, debut_age)
#'
#'   # Restrict to subjects under 23
#'   osmond_incidence(hiv, age, debut_age, subset = age < 23)
#' @export
osmond_incidence <- function(hiv, age, debut_age,
                             weights=rep(1, length(hiv)),
                             subset=NULL){
  n <- length(hiv)
  if(!is.logical(hiv))
    stop("hiv must be a logical vector")
  if(!is.numeric(age) || length(age) != n)
    stop(paste0("age must be a numeric vector of length ", n))
  if(!is.numeric(debut_age) || !(length(debut_age) %in% c(1, n)))
    stop(paste0("debut_age must be a single number or a numeric vector of length ", n))
  if(length(debut_age) == 1)
    debut_age <- rep(debut_age, n)
  if(length(weights) != n)
    stop(paste0("weights is of length ", length(weights), " expecting ", n))
  if(!is.numeric(weights) || anyNA(weights) || any(weights < 0))
    stop("weights must be non-negative numbers with no missing values")

  if(!is.null(subset)){
    .assert(is.logical(subset), length(subset) == n)
    subset[is.na(subset)] <- FALSE
    hiv <- hiv[subset]
    age <- age[subset]
    debut_age <- debut_age[subset]
    weights <- weights[subset]
  }

  miss <- is.na(hiv) | is.na(age) | is.na(debut_age)
  if(any(miss)){
    warning(warningCondition(
      paste0(sum(miss), " records with missing hiv, age or debut_age are ",
             "dropped from the Osmond estimate."),
      class = c("thi_missing_osmond", "thi_condition")))
    hiv <- hiv[!miss]
    age <- age[!miss]
    debut_age <- debut_age[!miss]
    weights <- weights[!miss]
  }

  time_at_risk <- age - debut_age
  if(any(time_at_risk < 0))
    stop(paste0(sum(time_at_risk < 0), " records have age less than debut_age."))

  infections <- sum(weights * hiv)
  person_years <- sum(weights * time_at_risk / (1 + hiv))
  if(!(person_years > 0))
    stop("The weighted person-years at risk are not positive; the Osmond estimate is undefined.")

  result <- data.frame(incidence=infections / person_years,
                       infections=infections,
                       person_years=person_years,
                       mean_time_at_risk=sum(weights * time_at_risk) / sum(weights),
                       n=length(hiv))
  row.names(result) <- "estimate"
  class(result) <- c("osmond_inc","data.frame")
  result
}
