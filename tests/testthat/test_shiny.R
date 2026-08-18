library(testthat)
context("Shiny app smoke tests")

# Headless smoke tests of the Shiny UI via shiny::testServer, added in
# FIX_PLAN.md Phase 4. They cover app start-up (C-4: the app must source
# under current future), the Run-button concurrency guard (C-5: clicking
# Run before results exist must not lock the button), and the open-ended
# top bin (C-6: the top bound becomes Inf). The bootstrap future itself is
# exercised on a sequential plan with the promise queue drained manually.

skip_if_not_installed("shiny")
skip_if_not_installed("shinyWidgets")
skip_if_not_installed("promises")
skip_if_not_installed("future")
skip_if_not_installed("ipc")
skip_if_not_installed("ggplot2")
skip_if_not_installed("later")

app_dir <- system.file("shiny_ui", package = "TestingHistoryIncidence")
csv_path <- file.path(app_dir, "tstdat.csv")

test_that("app sources and the Run guard survives premature clicks", {
  skip_if(app_dir == "", "shiny_ui not installed")
  app <- shiny::shinyAppDir(app_dir)
  on.exit(future::plan(future::sequential), add = TRUE)
  shiny::testServer(app, {
    # server.R sets plan(multisession) when it sources; run the bootstrap
    # future in-process instead so the pkgload-loaded package is visible.
    future::plan(future::sequential)
    # C-5: Run before any data/results — the guard must not be consumed.
    session$setInputs(run = 1)
    expect_equal(nclicks(), 0)
    expect_null(boot_result())

    # Load data and map variables.
    session$setInputs(file1 = list(datapath = csv_path),
                      hiv = "hiv", report_pos = "report_pos",
                      ever_test = "ever_test", last_test = "last_test",
                      last_test_lower = "", last_test_upper = "",
                      biomarker_art = "biomarker_art", low_viral = "low_viral",
                      age = "", weights = "", strata = "",
                      testing_debut_age = 0, distribution = "Weibull",
                      uniform_missreport = "False", nrep = 3)
    expect_false(is.null(output$inc_results))
    expect_false(is.null(incidence()))
    # The rendered estimates agree with a direct fit on the same CSV.
    direct <- local({
      d <- read.csv(csv_path)
      with(d, testing_incidence(report_pos, hiv, ever_test, last_test,
             biomarker_art = biomarker_art, low_viral = low_viral))
    })
    expect_equal(incidence()[["all"]]$incidence, direct$incidence)

    # C-5 again: a second premature state cannot arise now, but an invalid
    # nrep must refuse without consuming the guard.
    session$setInputs(nrep = 1, run = 2)
    expect_equal(nclicks(), 0)
    session$setInputs(nrep = 1e9, run = 3)
    expect_equal(nclicks(), 0)

    # A valid run takes the guard; the promise chain delivers the result
    # and then its finally() releases the guard one tick later.
    session$setInputs(nrep = 3, run = 4)
    for(i in 1:200){
      later::run_now(0.05)
      if(nclicks() == 0 && !is.null(boot_result()) &&
         is.null(boot_result()$Status)) break
    }
    expect_equal(nclicks(), 0)
    expect_false(is.null(boot_result()))
    expect_true("incidence" %in% names(boot_result()))
  })
})

test_that("weighted, stratified, replicate-weight analysis runs end to end", {
  skip_if(app_dir == "", "shiny_ui not installed")
  app <- shiny::shinyAppDir(app_dir)
  on.exit(future::plan(future::sequential), add = TRUE)
  shiny::testServer(app, {
    future::plan(future::sequential)
    session$setInputs(file1 = list(datapath = csv_path),
                      hiv = "hiv", report_pos = "report_pos",
                      ever_test = "ever_test", last_test = "last_test",
                      last_test_lower = "", last_test_upper = "",
                      biomarker_art = "biomarker_art", low_viral = "low_viral",
                      age = "age", weights = "weights", strata = "area",
                      testing_debut_age = 15, distribution = "Weibull",
                      uniform_missreport = "False",
                      rep_weights = c("repwt1", "repwt2", "repwt3", "repwt4"),
                      type = "bootstrap")
    invisible(output$inc_results)
    expect_equal(length(incidence()), 3)          # one fit per area
    session$setInputs(run = 1)
    for(i in 1:200){
      later::run_now(0.05)
      if(nclicks() == 0 && !is.null(boot_result()) &&
         is.null(boot_result()$Status)) break
    }
    expect_equal(nclicks(), 0)
    br <- boot_result()
    expect_equal(nrow(br), 3)
    expect_true("strata" %in% names(br))
    expect_true(all(is.finite(br$incidence)))
  })
})

test_that("survey-design inputs generate replicate weights and run end to end", {
  skip_if(app_dir == "", "shiny_ui not installed")
  app <- shiny::shinyAppDir(app_dir)
  on.exit(future::plan(future::sequential), add = TRUE)
  shiny::testServer(app, {
    future::plan(future::sequential)
    session$setInputs(file1 = list(datapath = csv_path),
                      hiv = "hiv", report_pos = "report_pos",
                      ever_test = "ever_test", last_test = "last_test",
                      last_test_lower = "", last_test_upper = "",
                      biomarker_art = "biomarker_art", low_viral = "low_viral",
                      age = "age", weights = "weights", strata = "",
                      design_clusters = "psu", design_strata = "area",
                      testing_debut_age = 15, distribution = "Weibull",
                      uniform_missreport = "False", nrep = 4)
    invisible(output$inc_results)
    expect_false(is.null(incidence()))

    # A design without weights must refuse without consuming the guard.
    session$setInputs(weights = "", run = 1)
    invisible(output$inc_results)
    expect_equal(nclicks(), 0)

    session$setInputs(weights = "weights")
    invisible(output$inc_results)
    session$setInputs(run = 2)
    for(i in 1:200){
      later::run_now(0.05)
      if(nclicks() == 0 && !is.null(boot_result()) &&
         is.null(boot_result()$Status)) break
    }
    expect_equal(nclicks(), 0)
    br <- boot_result()
    expect_false(is.null(br))
    expect_true("incidence" %in% names(br))
    expect_true(all(is.finite(br$se)))
  })
})

test_that("C-6: the open-ended top bin gets an infinite upper bound", {
  skip_if(app_dir == "", "shiny_ui not installed")
  # Bounded-time data as it would arrive: binned lower bounds, with the
  # top bin ("more than 24 months ago") having no upper bound.
  d <- read.csv(csv_path)
  lo <- rep(24, nrow(d)); up <- rep(NA_real_, nrow(d))
  lo[!is.na(d$last_test) & d$last_test < 12] <- 0
  up[!is.na(d$last_test) & d$last_test < 12] <- 12
  lo[!is.na(d$last_test) & d$last_test >= 12 & d$last_test < 24] <- 12
  up[!is.na(d$last_test) & d$last_test >= 12 & d$last_test < 24] <- 24
  lo[is.na(d$last_test)] <- NA
  d$lt_lo <- lo; d$lt_up <- up
  tmp <- tempfile(fileext = ".csv")
  write.csv(d, tmp, row.names = FALSE)
  n_top <- sum(!is.na(lo) & lo == 24)

  app <- shiny::shinyAppDir(app_dir)
  shiny::testServer(app, {
    session$setInputs(file1 = list(datapath = tmp),
                      last_test_lower = "lt_lo",
                      last_test_upper = "lt_up")
    upper <- get_last_test_upper()
    expect_equal(sum(is.infinite(upper)), n_top)
    expect_equal(sum(is.na(upper)), sum(is.na(lo)))
  })
  unlink(tmp)
})
