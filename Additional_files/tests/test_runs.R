## Run isolation, completed-run selection and saved plotting settings.
## The end-to-end smoke runs use 2 trials, 2 baskets and tiny calibration only.
tmp <- tempfile("runs_test_")
dir.create(tmp)
run_root <- file.path(tmp, "helper_results")
first <- new_run_folder("fixed", 2, 17, "first", root = run_root)
second <- new_run_folder("fixed", 2, 17, "second", root = run_root)
check("run folders: separate names preserve separate output locations",
      first != second && dir.exists(file.path(first, "cells")) && dir.exists(file.path(second, "cells")))
check_error("run folders: explicit existing name is refused",
            new_run_folder("fixed", 2, 17, "first", root = run_root))
check_error("run folders: latest.txt is reserved for the completed-run marker",
            new_run_folder("fixed", 2, 17, "latest.txt", root = run_root))
automatic_a <- new_run_folder("open", 2, 17, root = run_root)
automatic_b <- new_run_folder("open", 2, 17, root = run_root)
check("run folders: repeated automatic requests never share a folder", automatic_a != automatic_b)

Results <- data.frame(trial = 1)
save(Results, file = file.path(first, "results.Rdata"))
Run <- list(id = "first", horizon = "fixed", complete = TRUE, settings = list())
write_run_info(Run, first)
writeLines("first", file.path(run_root, "fixed", "latest.txt"))
Run$id <- "second"; Run$complete <- FALSE
write_run_info(Run, second)
check("run selection: latest selects the completed run while another run is incomplete",
      identical(resolve_run_folder("fixed", root = run_root), first))
check_error("run selection: explicit incomplete run is refused",
            resolve_run_folder("fixed", "second", root = run_root))

needed <- c("Matrix", "foreach", "doParallel", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if(!length(missing)){
  work <- file.path(tmp, "smoke")
  dir.create(work)
  for(f in c("setting.R", "additional_functions.R", "simulate.R", "create_plots.R")){
    file.copy(file.path(root, f), work)
  }
  cat(paste0("\n# Bounded test settings\n",
             "J <- 1; L <- 2; n_max <- 6; n_fixed <- 6; n_cap <- 10; look_every <- 2\n",
             "Platform <- list(events = data.frame(time = numeric(), action = character(), col = integer(), row = integer()), expansion = list(enabled = FALSE))\n",
             "Recruitment <- list(balanced = list(rate = c(1, 0.5), entry = c(0, 0)))\n",
             "Scenario <- list('global null' = c(p0, p0), 'mixed' = c(p1, p0))\n",
             "Models <- c('no borrowing', 'frequentist: binomial test', 'Bayesian: no borrowing', 'Bayesian: EXNEX')\n",
             "n_calibration <- 8; keep_cell_files <- FALSE\n"),
      file = file.path(work, "setting.R"), append = TRUE)
  small_settings <- readLines(file.path(work, "setting.R"))

  run_script <- function(script, arguments){
    previous <- setwd(work)
    on.exit(setwd(previous))
    system2(file.path(R.home("bin"), "Rscript"), c(script, arguments),
            stdout = file.path(work, "last-command.log"), stderr = file.path(work, "last-command.log"))
  }
  completed <- list()
  for(h in c("fixed", "open")){
    id <- paste0(h, "-smoke")
    status <- run_script("simulate.R", c(h, "2", "17", "FALSE", id))
    check(paste0("simulate.R: bounded ", h, " smoke run completes"), status == 0)
    if(status != 0){
      stop(paste(readLines(file.path(work, "last-command.log")), collapse = "\n"))
    }
    folder <- file.path(work, "Result", h, id)
    info <- readRDS(file.path(folder, "run.rds"))
    results_env <- new.env()
    load(file.path(folder, "results.Rdata"), envir = results_env)
    completed[[h]] <- results_env$Results
    check(paste0(h, " run: completed metadata preserves actual arguments and evaluated settings"),
          isTRUE(info$complete) && info$R == 2 && info$seed == 17 && info$settings$R == 2 &&
            identical(info$settings$use_cluster, FALSE) && info$settings$n_fixed == 6 &&
            length(info$settings$Models) == 4 && !is.null(info$source_md5) && !is.null(info$completed_utc))
    check(paste0(h, " run: preflight calendar and lifecycle settings are saved"),
          is.data.frame(info$design_validation) && nrow(info$design_validation) > 0 &&
            identical(info$settings$Platform$expansion$enabled, FALSE) &&
            file.exists(file.path(folder, "design_validation.csv")) &&
            identical(info$sample_size_definitions$n, "total recruited"))
    check(paste0(h, " run: all expected cells and rows are present"),
          nrow(results_env$Results) == 2 * 4 * 2 * 2 && length(unique(results_env$Results$Simulation)) == 8)
    check(paste0(h, " run: completed cell files are removed after results are combined"),
          length(list.files(file.path(folder, "cells"), pattern = "\\.Rdata$")) == 0)
    check(paste0(h, " run: default selection resolves the completed folder"),
          identical(resolve_run_folder(h, root = file.path(work, "Result")), folder))
  }
  comparator_rows <- function(x){
    x[comparator_type(as.character(x$engine)) != "e-value",
      c("scenario", "engine", "trial", "basket", "y", "n", "reject", "p_above")]
  }
  check("fixed/open smoke runs: comparators use identical data and decisions",
        identical(comparator_rows(completed$fixed), comparator_rows(completed$open)))

  fixed_folder <- file.path(work, "Result", "fixed", "fixed-smoke")
  original <- tools::md5sum(file.path(fixed_folder, c("results.Rdata", "run.rds")))
  latest_file <- file.path(work, "Result", "fixed", "latest.txt")
  latest <- readLines(latest_file)
  status <- run_script("simulate.R", c("fixed", "2", "17", "FALSE", "fixed-smoke"))
  check("duplicate run ID refuses a write and preserves completed output and latest marker",
        status != 0 && identical(original, tools::md5sum(names(original))) && identical(readLines(latest_file), latest))

  # Unsupported methods fail preflight before a run folder or calibration is created.
  cat("\nModels <- c('no borrowing', 'unknown test model')\n", file = file.path(work, "setting.R"), append = TRUE)
  status <- run_script("simulate.R", c("fixed", "1", "17", "FALSE", "invalid-smoke"))
  check("preflight refuses an unknown method before creating a run folder",
        status != 0 && !dir.exists(file.path(work, "Result", "fixed", "invalid-smoke")))

  # Fail after a valid study has started. Inject a failure into the TEMPORARY
  # function copy for a supported model, after earlier cells have checkpointed.
  writeLines(c(small_settings, "Models <- c('no borrowing', 'oracle')"), file.path(work, "setting.R"))
  function_file <- file.path(work, "additional_functions.R")
  original_functions <- readBin(function_file, "raw", n = file.info(function_file)$size)
  cat(paste0("\nmake_engine <- local({\n",
             "  original <- make_engine\n",
             "  function(model, layout, p_true){\n",
             "    if(identical(model, 'oracle')) stop('intentional smoke-fit failure')\n",
             "    original(model, layout, p_true)\n",
             "  }\n",
             "})\n"), file = function_file, append = TRUE)
  status <- run_script("simulate.R", c("fixed", "1", "17", "FALSE", "failed-smoke"))
  writeBin(original_functions, function_file)
  failed <- readRDS(file.path(work, "Result", "fixed", "failed-smoke", "run.rds"))
  check("failed run leaves earlier results and the latest completed marker unchanged",
        status != 0 && identical(failed$complete, FALSE) && identical(readLines(latest_file), latest) &&
          identical(original, tools::md5sum(names(original))))
  check("failed run retains completed cell checkpoints despite keep_cell_files = FALSE",
        length(list.files(file.path(work, "Result", "fixed", "failed-smoke", "cells"), pattern = "\\.Rdata$")) > 0)
  check_error("plot selection refuses the failed run",
              resolve_run_folder("fixed", "failed-smoke", root = file.path(work, "Result")))

  # Make current settings and loose threshold CSVs disagree with the completed runs.
  # Plotting must restore the saved snapshot instead of silently relabelling old data.
  writeLines(c(small_settings, "p0 <- 0.9; p1 <- 0.95; alpha <- 0.2; beta <- 0.4",
               "n_fixed <- 99; n_max <- 99; n_cap <- 99; bayes_a0 <- 12; bayes_b0 <- 34",
               "Scenario <- list('wrong scenario' = c(p0, p0)); Models <- 'oracle'"),
             file.path(work, "setting.R"))
  writeLines(c("source('create_plots.R')",
               "saveRDS(list(p0 = p0, n_fixed = n_fixed, thresholds = Thresholds, note = note_methods('balanced')), file.path(folder, 'plot_capture.rds'))"),
             file.path(work, "plot_and_capture.R"))
  for(h in c("fixed", "open")){
    id <- paste0(h, "-smoke")
    folder <- file.path(work, "Result", h, id)
    saved <- readRDS(file.path(folder, "run.rds"))
    wrong_thresholds <- saved$thresholds
    wrong_thresholds$threshold <- 0
    write.csv(wrong_thresholds, file.path(folder, "thresholds.csv"), row.names = FALSE)
    plot_args <- if(h == "fixed") c(h, id) else h
    status <- run_script("plot_and_capture.R", plot_args)
    check(paste0("create_plots.R: ", h, " smoke plots run from saved settings"), status == 0)
    if(status != 0){
      stop(paste(readLines(file.path(work, "last-command.log")), collapse = "\n"))
    }
    capture <- readRDS(file.path(folder, "plot_capture.rds"))
    tab <- read.csv(file.path(folder, "Tables", "table_balanced.csv"))
    sample_columns <- c("n_null", "n_active", "n_decision_null", "n_decision_active",
                        "n_expansion_null", "n_expansion_active")
    check(paste0(h, " plot: primary, expansion and total sample-size columns exist"),
          all(sample_columns %in% names(tab)))
    check(paste0(h, " plot: saved settings determine scenario labels, null classification and priors"),
          capture$p0 == 0.1 && capture$n_fixed == 6 && nrow(tab) == 8 &&
            setequal(tab$scenario, c("global null", "mixed")) &&
            all(!is.na(tab$power_pct[tab$scenario == "mixed"])) &&
            "Bayesian | No borrowing, Beta(1, 1)" %in% tab$model &&
            all(sample_columns %in% names(tab)) &&
            all(tab$n_null[tab$type != "e-value"] == 6) &&
            all(tab$n_active[tab$type != "e-value" & tab$scenario == "mixed"] == 6) &&
            all(tab$n_decision_null[tab$type != "e-value"] == 6) &&
            all(tab$n_expansion_null[tab$type != "e-value"] == 0))
    check(paste0(h, " plot: thresholds come from run.rds, not a mismatched CSV"),
          identical(capture$thresholds, saved$thresholds))
    expected_rule <- if(h == "open") "futility E^f >= 5 (p1 = 0.3); n_cap = 10 is computational censoring" else "completion at n_max = 6"
    check(paste0(h, " plot: stopping rule and calibration descriptions are correct"),
          grepl(expected_rule, capture$note, fixed = TRUE) &&
            grepl("gamma approximately", capture$note, fixed = TRUE) &&
            grepl("exact binomial-equivalent calibration", capture$note, fixed = TRUE) &&
            grepl("empirical global-null calibration", capture$note, fixed = TRUE))
    check(paste0(h, " plot: figures and tables are saved inside the selected run"),
          all(file.exists(file.path(folder, "Figures", c("fig_baskets_balanced.pdf", "fig_baskets_balanced.png",
                                                       "fig_tradeoff_balanced.pdf", "fig_tradeoff_balanced.png")))) &&
            file.exists(file.path(folder, "Tables", "table_balanced.tex")))
  }
}else{
  skip("bounded fixed/open simulation and plotting smoke runs", paste("missing packages:", paste(missing, collapse = ", ")))
}
unlink(tmp, recursive = TRUE)
