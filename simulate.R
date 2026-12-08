################################################################################
# Simulation of the e-value test with Bayesian borrowing (framework.tex)
################################################################################

# Run from this folder:
#   Rscript simulate.R                         test setting: 2 trials per cell
#   Rscript simulate.R fixed 1000 20261126 TRUE [run_id]
# Arguments: horizon, R, start seed, use_cluster, optional new run name.
# On the cluster: Additional_files/slurm/sim.slurm (one line of parameters.txt per task).
# Figures afterwards: Rscript create_plots.R fixed   (or open)

settings_env <- new.env(parent = globalenv())
sys.source('setting.R', envir = settings_env)
Settings <- as.list(settings_env)
invisible(list2env(Settings, envir = globalenv()))

if(length(commandArgs(trailingOnly = TRUE)) == 0){
  # Test setting when in R and don't want to run the full simulation.
  args <- c('fixed', 2, startSeed0, TRUE)
}else{
  args <- commandArgs(trailingOnly = TRUE)
}

if(!length(args) %in% c(4, 5)) stop('Use: simulate.R <fixed|open> <R> <seed> <TRUE|FALSE> [run_id]')

horizon <- args[1]                 # primary test: 'fixed' at n_max; 'open' censored at n_cap
R <- as.integer(args[2])           # Monte Carlo repeats (trials per simulation cell)
startSeed <- as.integer(args[3])   # seed for reproducibility
use_cluster <- as.logical(args[4]) # parallel computing or not
if(!horizon %in% c('fixed', 'open') || is.na(R) || R < 1 || is.na(startSeed) || startSeed < 0 || is.na(use_cluster)){
  stop('Invalid horizon, R, seed or use_cluster.')
}
Settings$R <- R
Settings$use_cluster <- use_cluster
Settings$startSeed0 <- startSeed

cat('\n', horizon, R, startSeed, use_cluster)
cat('\n BLAS:', sessionInfo()$BLAS, '| OMP_NUM_THREADS =', Sys.getenv('OMP_NUM_THREADS', 'unset'))

# All simulation cells: recruitment design x scenario x borrowing model
sim <- expand.grid('Recruitment' = names(Recruitment),
                   'Scenario' = names(Scenario),
                   'Model' = Models,
                   stringsAsFactors = FALSE)
sim$id <- 1:nrow(sim)

################################################################################
# Libraries and additional functions to create simulation.
################################################################################

# Necessary libraries
library(Matrix)
library(foreach)
library(doParallel)

# Additional functions in use.
source('additional_functions.R')

# Validate the entire study before calibration, worker launch, or expensive fits.
# Includes calendar scopes/windows, compatible comparator quotas and expansion.
DesignValidation <- validate_simulation_design(Recruitment, Scenario, Models, horizon)
cat('\n Validated study calendar and sampling plans:', nrow(DesignValidation), 'design rows\n')
calendar_status <- table(DesignValidation$status)
cat(' Calendar status:', paste(names(calendar_status), as.integer(calendar_status), sep = '=', collapse = ', '), '\n')
if(any(DesignValidation$status != 'PASS')){
  message('Some sampling caps or scheduled closures precede planned analysis quotas. These are valid administrative limits; ',
          'their counts and affected cohorts are recorded in design_validation.csv.')
}

folder <- new_run_folder(horizon, R, startSeed, if(length(args) == 5) args[5] else NULL)
sha <- suppressWarnings(tryCatch(system2('git', c('rev-parse', 'HEAD'), stdout = TRUE, stderr = FALSE),
                                error = function(e) character()))
if(length(sha) != 1 || !is.null(attr(sha, 'status'))) sha <- NA_character_
Run <- list(id = basename(folder), horizon = horizon, R = R, seed = startSeed,
            started_utc = format(Sys.time(), tz = 'UTC', usetz = TRUE), complete = FALSE,
            settings = Settings, thresholds = NULL, git_sha = sha,
            result_schema = 2L, design_validation = DesignValidation,
            sample_size_definitions = list(n = 'total recruited', n_decision = 'at primary decision',
                                           n_expansion = 'recruited after efficacy rejection',
                                           time = 'primary decision', time_close = 'end of recruitment'),
            source_md5 = tools::md5sum(c('setting.R', 'simulate.R', 'additional_functions.R', 'create_plots.R')))
write.csv(DesignValidation, file.path(folder, 'design_validation.csv'), row.names = FALSE)
write_run_info(Run, folder)
cat('\n Run:', folder, '\n')


################################################################################
# Bayesian comparators: posterior and threshold per recruitment design
################################################################################

# The threshold gamma is calibrated once per recruitment design (the number of baskets
# differs) under the global null, or taken from bayes_threshold (setting.R).
# With use_cluster the calibration runs in a separate process: in this process its matrix
# products would start the threads of an OpenMP BLAS, and the workers forked below would
# then hang for ever (Additional_files/tests/fork_safety.R).
Calibration <- make_comparators(Recruitment, Models, horizon, startSeed, separate_process = use_cluster)
Comparators <- Calibration$comparators
Thresholds <- Calibration$thresholds
if(!is.null(Thresholds)){
  write.csv(Thresholds, file.path(folder, 'thresholds.csv'), row.names = FALSE)
  print(Thresholds)
}
Run$thresholds <- Thresholds

# Simon's two-stage design of the comparator 'frequentist: Simon two-stage': the same design
# in every cohort, from p0, p1, alpha and beta (simon_type in setting.R).
Simon <- simon_design(p0, p1, alpha, beta, type = simon_type)
cat(sprintf('\n Simon (%s): stop after n1 = %d with <= %d responses; reject with > %d of n = %d (EN(p0) = %.1f)\n',
            simon_type, Simon$n1, Simon$r1, Simon$r, Simon$n, Simon$EN0))
Run$simon <- Simon
write_run_info(Run, folder)


################################################################################
# Simulation function
################################################################################

genSim <- function(R, recruitment, scenario, model, horizon, startSeed, id, folder){
  # R = number of Monte Carlo repeats (trials, simulated together)
  # recruitment = name of the recruitment design (Recruitment in setting.R)
  # scenario = name of the scenario (Scenario in setting.R)
  # model = method (Models in setting.R): an e-value method or a comparator
  # horizon = 'fixed' or 'open'
  # startSeed = seed for reproducibility
  # id = the simulation number
  # folder = isolated output folder for this run
  cat('\n id =', id, ':', recruitment, '|', scenario, '|', model)
  start <- proc.time()

  # True response rates of the baskets in the trial
  p_true <- Scenario[[scenario]][!is.na(Recruitment[[recruitment]]$rate)]

  # The design of this cell
  design <- make_design(Recruitment[[recruitment]], model, horizon)

  # Seeds. The patient outcomes only depend on the recruitment design and the scenario,
  # so all borrowing models see the same patients. The borrowing model (the two-way
  # sampler) has its own seeds, which never overlap with those of the outcomes.
  seed_outcome <- startSeed + 1000 * match(scenario, names(Scenario)) +
    match(recruitment, names(Recruitment))
  seed_fit <- startSeed + 10^6 + 10^4 * id

  if(comparator_type(model) == 'e-value'){
    # E-value method: the borrowing model of this cell (the oracle needs the true rates)
    engine <- make_engine(model, design$layout, p_true)
    Result <- simulate_trials(p_true, design, engine, R, seed = seed_outcome, fit_seed = seed_fit)
  }else if(model == 'frequentist: Simon two-stage'){
    # Simon's two-stage design in every cohort (same patients)
    Result <- simulate_simon(p_true, design, R, Simon, p0, seed = seed_outcome)
  }else{
    # Comparator: one analysis per basket at n_fixed patients (same patients)
    comp <- Comparators[[recruitment]][[model]]
    Result <- simulate_comparator(p_true, design, model, R, n_fixed, p0, alpha, seed = seed_outcome,
                                  threshold = comp$threshold, post = comp$post)
  }

  # We also add the parameters here to store the information.
  Result$recruitment <- recruitment
  Result$scenario <- scenario
  Result$engine <- model
  Result$horizon <- horizon
  Result$Simulation <- id
  Result$seconds <- (proc.time() - start)[['elapsed']]

  # We save the results for every simulation cell (combined into one data frame at the end).
  save(Result, file = file.path(folder, 'cells', paste0('sim-', R, '-', startSeed, '-', id, '.Rdata')))

  # Return the id.
  return(id)
}

if(use_cluster){
  message("SLURM_CPUS_PER_TASK: ", Sys.getenv("SLURM_CPUS_PER_TASK"))
  message("SLURM_JOB_ID: ", Sys.getenv("SLURM_JOB_ID"))
  message("detectCores: ", parallel::detectCores())
  if(Sys.getenv("OMP_NUM_THREADS") != "1"){
    message("Note: OMP_NUM_THREADS is not 1, so every worker may start BLAS threads of its own ",
            "and compete for the cores. sim.slurm sets it to 1.")
  }

  # Want to know the time
  start <- proc.time()
  # Workers: the cores of the slurm job, otherwise all cores of this computer
  n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = parallel::detectCores()))
  registerDoParallel(cores = n_cores)

  message("Registered parallel backend: ", getDoParName())
  message("Number of workers: ", getDoParWorkers())

  # The cells differ a lot in run time (two-way EXNEX is slowest), so every worker
  # takes the next cell when it is done (no prescheduling).
  foreach(i = 1:nrow(sim),
          .options.multicore = list(preschedule = FALSE)) %dopar% {genSim(R,
                                                                          sim$Recruitment[i],
                                                                          sim$Scenario[i],
                                                                          sim$Model[i],
                                                                          horizon,
                                                                          startSeed,
                                                                          i,
                                                                          folder)}

  # Stop clusters.
  stopImplicitCluster()
  print(proc.time() - start)
}

if(!use_cluster){
  start <- proc.time()

  for(i in 1:nrow(sim)){
    genSim(R,
           sim$Recruitment[i],
           sim$Scenario[i],
           sim$Model[i],
           horizon,
           startSeed,
           i,
           folder)
  }
  print(proc.time() - start)
}


################################################################################
# Combine all cells into one data frame, and summaries
################################################################################

files <- file.path(folder, 'cells', paste0('sim-', R, '-', startSeed, '-', sim$id, '.Rdata'))

if(all(file.exists(files))){
  # One data frame with all cells: one row per trial and basket.
  Results <- combine_results(files, names(Scenario), Models)
  save(Results, file = file.path(folder, 'results.Rdata'), compress = 'gzip')

  # Per basket and per platform: type I error per null basket, type II error and power per
  # active basket, sample size per cohort; the FWER is kept as a separate column.
  # Expansion is recruitment after the first efficacy rejection. Keep total,
  # primary-decision and expansion sample sizes distinct in both summary exports.
  # The separate continuation diagnostic compares primary N with Simon's n1.
  baskets <- summarise_baskets(Results, n_stage1 = Simon$n1)
  platform <- summarise_platform(Results, n_stage1 = Simon$n1)
  write.csv(baskets, file.path(folder, 'baskets.csv'), row.names = FALSE)
  write.csv(platform, file.path(folder, 'platform.csv'), row.names = FALSE)

  # Run time per cell
  timing <- unique(Results[, c('Simulation', 'recruitment', 'scenario', 'engine', 'seconds')])
  write.csv(timing, file.path(folder, 'timing.csv'), row.names = FALSE)

  # What was run, for reproducibility
  writeLines(c(paste('git', sha), paste('arguments:', paste(args, collapse = ' ')),
               capture.output(sessionInfo())),
             file.path(folder, 'session.txt'))
  Run$complete <- TRUE
  Run$completed_utc <- format(Sys.time(), tz = 'UTC', usetz = TRUE)
  write_run_info(Run, folder)
  latest <- tempfile('latest-', tmpdir = dirname(folder))
  writeLines(Run$id, latest)
  if(!file.rename(latest, file.path(dirname(folder), 'latest.txt'))) stop('Cannot update latest completed run.')
  if(!keep_cell_files) file.remove(files)
  cat('\n Results and summaries in', folder,
      '\n Figures: Rscript create_plots.R', horizon, Run$id, '\n')
}else{
  stop('Incomplete run; checkpoints retained in ', folder)
}
