

library(shiny)
library(shinyWidgets)
library(promises)
library(future)
library(ipc)
plan(multisession)
library(ggplot2)
library(TestingHistoryIncidence)
options(shiny.maxRequestSize=300*1024^2)

shinyServer(function(input, output, session) {

  # The example dataset ships with the app, so it is served directly
  # rather than linking through a third-party GitHub download proxy.
  output$example_data <- downloadHandler(
    filename = "tstdat.csv",
    content = function(file){
      file.copy("tstdat.csv", file)
    },
    contentType = "text/csv"
  )

  get_raw_data <- reactive({
    inFile <- input$file1

    if (is.null(inFile))
      return(NULL)

    dat <- read.csv(inFile$datapath, header = TRUE, stringsAsFactors = FALSE)
    vars <- names(dat)

    for(name in c("hiv","biomarker_art","low_viral","ever_test",
                  "report_pos","last_test","last_test_lower",
                  "last_test_upper","age", "weights","strata",
                  "design_strata","design_clusters"))
      updateSelectizeInput(session, name, choices = c("Choose Variable"="",vars))
    updatePickerInput(session, "rep_weights", choices = vars)
    dat
  })

  get_numeric <- function(name){
    dat <- get_raw_data()
    if(is.null(dat) || is.null(input[[name]]) || input[[name]] == "")
      return(NULL)
    v <- suppressWarnings(as.numeric(dat[[input[[name]]]]))
    n_coerced <- sum(is.na(v) & !is.na(dat[[input[[name]]]]))
    if(n_coerced > 0)
      showNotification(
        paste0(n_coerced, " values of '", input[[name]],
               "' could not be interpreted as numbers and became missing."),
        id = paste0("coerce_", name), duration = 10, type = "warning")
    v
  }

  get_categorical <- function(name){
    dat <- get_raw_data()
    if(is.null(dat) || is.null(input[[name]]) || input[[name]] == "")
      return(NULL)
    as.factor(dat[[input[[name]]]])
  }

  get_logical <- function(name){
    dat <- get_raw_data()
    if(is.null(dat) || is.null(input[[name]]) || input[[name]] == "")
      return(NULL)
    variable <- dat[[input[[name]]]]
    if(is.logical(variable))
      return(variable)
    if(is.numeric(variable))
      return(variable == max(variable, na.rm=TRUE))
    variable <- as.factor(variable)
    variable == max(levels(variable))
  }

  render_raw_table <- function(name){
    renderTable({
      dat <- get_raw_data()
      if(is.null(dat))
        return(NULL)
      v <- dat[[input[[name]]]]
      table(v, useNA = "always", dnn=name)
    })
  }

  render_table <- function(name){
    renderTable({
      v <- get(paste0("get_", name), mode = "function")()
      table(v, useNA = "always", dnn=name)
    })
  }

  get_age <- reactive({
    get_numeric("age")
  })

  get_weights <- reactive({
    get_numeric("weights")
  })

  get_hiv <-  reactive({
    get_logical("hiv")
  })

  get_report_pos <-  reactive({
    get_logical("report_pos")
  })

  get_ever_test <-  reactive({
    get_logical("ever_test")
  })

  get_biomarker_art <-  reactive({
    get_logical("biomarker_art")
  })

  get_low_viral <-  reactive({
    get_logical("low_viral")
  })

  get_last_test <-  reactive({
    get_numeric("last_test")
  })

  get_last_test_lower <-  reactive({
    get_numeric("last_test_lower")
  })

  get_rep_weights <- reactive({
    dat <- get_raw_data()
    rw_names <- input$rep_weights
    if(is.null(dat) || length(rw_names) == 0)
      return(NULL)
    rw <- lapply(as.list(rw_names), function(name){
      as.numeric(dat[[name]])
    })
    as.data.frame(rw)
  })

  get_last_test_upper <-  reactive({
    low <- get_numeric("last_test_lower")
    up <- get_numeric("last_test_upper")
    if(is.null(up) || is.null(low) || all(is.na(low)))
      return(up)
    # The open-ended top bin ("tested more than X months ago") has a lower
    # bound but no upper bound in the data; it is right-censored at Inf.
    up[is.na(up) & !is.na(low) & low == max(low, na.rm=TRUE)] <- Inf
    up
  })

  get_strata <-  reactive({
    get_categorical("strata")
  })

  get_design_strata <- reactive({
    get_categorical("design_strata")
  })

  get_design_clusters <- reactive({
    get_categorical("design_clusters")
  })

  # A plain table is enough for a six-row preview; the DataTables widget
  # (shiny's deprecated built-in or the DT package) is not needed.
  output$table <- renderTable({
    if(is.null(get_raw_data()))
      return(NULL)

    head(get_raw_data())
  })

  output$age_desc_plot <- renderPlot({
    age <- get_age()
    if(is.null(age))
      return(NULL)
    print(ggplot(data.frame(age = age[!is.na(age)]), aes(x = age)) +
            geom_histogram(bins = 30))
  })

  output$age_desc_errors <- renderText({
    age <- get_age()
    if(is.null(age))
      return("")
    txt <- ""
    if(sum(is.na(age)) > length(age) / 2)
      txt <- paste(txt, "Error: More than half of values are missing",sep="\n")
    age <- na.omit(age)
    if(any(age < 1))
      txt <- paste(txt, "Error: Age values < 1 detected",sep="\n")
    if(any(age > 100))
      txt <- paste(txt, "Error: Age values > 100 detected",sep="\n")
    txt
  })

  output$last_test_plot <- renderPlot({
    lt <- get_last_test()
    if(is.null(lt))
      return(NULL)
    print(ggplot(data.frame(lt = lt[!is.na(lt)]), aes(x = lt)) +
            geom_histogram(bins = 30) + xlab("Last HIV Test"))
  })

  output$last_test_errors <- renderText({
    lt <- get_last_test()
    if(is.null(lt))
      return("")
    txt <- ""
    if(sum(is.na(lt)) > length(lt) / 2)
      txt <- paste(txt, "Error: More than half of values are missing",sep="\n")
    lt <- na.omit(lt)
    if(any(lt <= 0))
      txt <- paste(txt, "Error: Last HIV test values <= 0 detected",sep="\n")
    if(any(lt > 35 * 12))
      txt <- paste(txt, "Error: Last HIV test values > 35 years ago",sep="\n")
    txt
  })

  output$hiv_desc <- render_table("hiv")
  output$hiv_desc_raw <- render_raw_table("hiv")

  output$report_pos_desc <- render_table("report_pos")
  output$report_pos_desc_raw <- render_raw_table("report_pos")

  output$ever_test <- render_table("ever_test")
  output$ever_test_desc_raw <- render_raw_table("ever_test")

  output$biomarker_art_desc <- render_table("biomarker_art")
  output$biomarker_art_desc_raw <- render_raw_table("biomarker_art")

  output$low_viral_desc <- render_table("low_viral")
  output$low_viral_desc_raw <- render_raw_table("low_viral")

  output$last_test_bound_desc <-     renderTable({
    low <- get_last_test_lower()
    up <- get_last_test_upper()
    hiv <- get_hiv()
    if(is.null(hiv))
      tbl <- table(low, up, useNA = "always",
                   dnn=c("Lower Bound","Upper Bound"))
    else
      tbl <- table(low, up, hiv, useNA = "always",
                   dnn=c("Lower Bound","Upper Bound", "HIV+"))
    tbl
  })

  incidence <- reactiveVal()
  nclicks <- reactiveVal(0)
  # A new set of estimates invalidates any bootstrap results computed from
  # the previous one. (Writing reactive values from inside a render function
  # is an anti-pattern: it could reset the concurrency guard while a
  # bootstrap future was in flight.)
  observeEvent(incidence(), {
    boot_result(NULL)
  })
  # Changing the uncertainty inputs invalidates previously computed
  # intervals without needing to refit the point estimates.
  observeEvent(list(input$rep_weights, input$design_clusters,
                    input$design_strata, input$type),
               boot_result(NULL), ignoreInit = TRUE)
  output$inc_results <- renderTable({
    report_pos <- get_report_pos()
    biomarker_art <- get_biomarker_art()
    low_viral <- get_low_viral()
    hiv <- get_hiv()
    ever_test <- get_ever_test()
    last_test <- get_last_test()
    if(is.null(last_test)){
      last_test <- get_last_test_lower()
      last_upper <- get_last_test_upper()
      if(is.null(last_upper) || is.null(last_test))
        stop("Either an Exact Last Test, or Both a Lower and Upper Bound for Tests Must Be Specified.")
    }else
      last_upper <- last_test
    age <- get_age()
    strata <- get_strata()

    testing_debut_age <- suppressWarnings(as.numeric(input$testing_debut_age))
    if(length(testing_debut_age) != 1 || is.na(testing_debut_age))
      stop("Age of Testing Debut must be a number (it may not be left blank).")
    distribution <- tolower(input$distribution)
    age_breaks <- as.numeric(input$age_breaks)
    if(length(age_breaks) ==0)
      age_breaks <- NULL
    uniform_missreport <- input$uniform_missreport == "True"

    weights <- get_weights()
    if(is.null(weights))
      weights <- rep(1, length(report_pos))

    subset=NULL
    if(is.null(get_raw_data()))
      stop("No Data Uploaded")
    if(is.null(report_pos))
      stop("Required Variable Not Specified: Report Positive")
    if(is.null(hiv))
      stop("Required Variable Not Specified: HIV Status")
    if(is.null(ever_test))
      stop("Required Variable Not Specified: Ever Tested")
    if(is.null(last_test))
      stop("Required Variable Not Specified: Last Test")
    if(is.null(report_pos))
      stop("Required Variable Not Specified: Report Positive")
    if(!is.null(strata) && min(table(strata)) < 5){
      stop("Stratifying Variable Has Strata With Too Few Observations")
    }
    if(is.null(biomarker_art))
      biomarker_art <- rep(FALSE, length(report_pos))
    if(is.null(low_viral))
      low_viral <- rep(FALSE, length(report_pos))
    inc <- list()
    if(is.null(strata)){
      inc[["all"]] <- testing_incidence(report_pos=report_pos,
                                        biomarker_art=biomarker_art,
                                        low_viral=low_viral,
                      hiv=hiv,
                      ever_test=ever_test,
                      last_test=last_test,
                      last_upper=last_upper,
                      age=age,
                      testing_debut_age=testing_debut_age,
                      weights=weights,
                      distribution=distribution,
                      test_pop="negative",
                      age_breaks=age_breaks,
                      subset=subset,
                      uniform_missreport=uniform_missreport)
      result <- inc[[1]]
      if(!is.null(age_breaks)){
        result <- cbind(row.names(result), result)
        colnames(result)[1] <- "age_subgroup"
      }
    }else{
      lvls <- levels(strata)
      for(lv in lvls){
        inc[[lv]] <- testing_incidence(report_pos=report_pos,
                                       biomarker_art=biomarker_art,
                                       low_viral=low_viral,
                                          hiv=hiv,
                                          ever_test=ever_test,
                                       last_test=last_test,
                                          last_upper=last_upper,
                                          age=age,
                                       testing_debut_age=testing_debut_age,
                                          weights=weights,
                                          distribution=distribution,
                                       test_pop="negative",
                                          age_breaks=age_breaks,
                                          subset=strata == lv,
                                          uniform_missreport=uniform_missreport)
      }
      result <- inc
      for(i in seq_along(inc)){
        result[[i]] <- cbind(names(result)[[i]], result[[i]])
        if(!is.null(age_breaks)){
          result[[i]] <- cbind(row.names(result[[i]]), result[[i]])
        }else
          row.names(result[[i]]) <- NULL
      }
      names(result) <- NULL
      result <- do.call(rbind,result)
      if(!is.null(age_breaks))
        colnames(result)[1:2] <- c("age_subgroup", "strata")
      else
        colnames(result)[1] <- "strata"
    }
    incidence(inc)
    as.data.frame(result)
  }, rownames=FALSE,
  width="400px", digits=4)

  interruptor <- AsyncInterruptor$new()
  session$onSessionEnded(function(){
    interruptor$destroy()
  })

  boot_result <- reactiveVal()
  observeEvent(input$run,{
    # All validation happens before the concurrency guard is taken: an
    # early return after incrementing nclicks would lock the button forever
    # (the guard is only released in the future's finally).
    if(nclicks() != 0){
      showNotification("A bootstrap is already running.")
      return(NULL)
    }
    if(is.null(incidence())){
      showNotification("Compute the incidence estimates before running the bootstrap.")
      return(NULL)
    }
    rep_weights <- get_rep_weights()
    design_strata <- get_design_strata()
    design_clusters <- get_design_clusters()
    # Explicit replicate weights take precedence over a design
    # specification; a design generates bootstrap replicate weights below.
    use_design <- is.null(rep_weights) &&
      (!is.null(design_strata) || !is.null(design_clusters))
    if(is.null(rep_weights)){
      nrep <- suppressWarnings(as.numeric(input$nrep))
      max_rep <- if(use_design) 5000 else 10000
      if(length(nrep) != 1 || is.na(nrep) || nrep != round(nrep) ||
         nrep < 2 || nrep > max_rep){
        showNotification(paste0("# of Bootstraps must be a whole number between 2 and ",
                                max_rep, "."),
                         type = "error")
        return(NULL)
      }
      if(use_design){
        if(is.null(get_weights())){
          showNotification("A survey design (clusters/strata) was specified without weights. Please map the Weights variable.",
                           type = "error")
          return(NULL)
        }
        if((!is.null(design_clusters) && anyNA(design_clusters)) ||
           (!is.null(design_strata) && anyNA(design_strata))){
          showNotification("Design cluster and strata variables may not contain missing values.",
                           type = "error")
          return(NULL)
        }
      }else if(!is.null(get_weights()))
        showNotification(
          paste("Survey weights were supplied without replicate weights",
                "or a survey design: the bootstrap resamples individuals",
                "as a simple random sample, which may misstate the",
                "variance for a complex survey design."),
          duration = 15, type = "warning")
    }else{
      nrep <- ncol(rep_weights)
    }
    nclicks(nclicks() + 1)
    boot_result(data.frame(Status="Running..."))
    incc <- incidence()
    weights <- get_weights()

    progress <- AsyncProgress$new(message="Generating Bootstrap Samples")
    prog <- function(i, strata, nstrata){
      interruptor$execInterrupts()
      progress$set(( (strata - 1) * nrep + i) / (nrep*nstrata))
    }

    type <- input$type
    stratified <- length(incc) > 1
    result <- finally(
                catch(
                  future({
                    # Distinct local names: assigning to `rep_weights` or
                    # `type` here would make future treat them as locals
                    # and skip exporting the enclosing values.
                    rep_weights_use <- rep_weights
                    type_use <- type
                    if(use_design){
                      # Generate bootstrap replicate weights from the
                      # declared survey design (inside the future so a
                      # large design does not freeze the UI).
                      des <- if(!is.null(design_clusters) && !is.null(design_strata)){
                        survey::svydesign(id = ~design_clusters,
                                          strata = ~design_strata,
                                          weights = ~weights,
                                          data = data.frame(design_clusters,
                                                            design_strata,
                                                            weights))
                      }else if(!is.null(design_clusters)){
                        survey::svydesign(id = ~design_clusters,
                                          weights = ~weights,
                                          data = data.frame(design_clusters,
                                                            weights))
                      }else{
                        survey::svydesign(id = ~1,
                                          strata = ~design_strata,
                                          weights = ~weights,
                                          data = data.frame(design_strata,
                                                            weights))
                      }
                      rdes <- survey::as.svrepdesign(des, type = "bootstrap",
                                                     compress = FALSE,
                                                     replicates = nrep)
                      rep_weights_use <- rdes$repweights * weights
                      type_use <- "bootstrap"
                    }
                    blist <- list()
                    nstrata <- length(incc)
                    for(i in seq_len(nstrata)){
                      callback <- function(k) prog(k, i, nstrata)
                      if(is.null(rep_weights_use))
                        boot <- as.data.frame(summary(bootstrap_incidence(incc[[i]],
                                                                          nrep=nrep,
                                                                          show_progress=callback)))
                      else
                        boot <- as.data.frame(summary(bootstrap_incidence(incc[[i]],
                                                                          rep_weights=rep_weights_use,
                                                                          type=type_use,
                                                                          show_progress=callback)))
                      if(stratified){
                        boot <- cbind(names(incc)[i], boot)
                        names(boot)[1] <- "strata"
                      }
                      if(nrow(boot) > 1){
                        boot <- cbind(row.names(boot), boot)
                        names(boot)[1] <- "age_subgroup"
                      }
                      blist[[i]] <- boot
                    }
                    do.call(rbind, blist)
                  }, seed = TRUE)  %...>% boot_result,
                  function(e) {
                      boot_result(NULL)
                      print(e$message)
                      showNotification(e$message)
                    }
                  ),
                function(){
                  progress$sequentialClose()
                  nclicks(0)
                }
    )

    NULL
  })
  output$bootstrap <- renderTable({
    req(boot_result())
  },digits=4)

  observeEvent(input$cancel,{
    print("cancel")
    interruptor$interrupt("User Interrupt")
  })

  })
