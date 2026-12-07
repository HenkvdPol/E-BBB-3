################################################################################
# Run time of the platform study (look_every = 1), estimated per cell (2026-12-07)
################################################################################

# Run from the repository folder (after method_computation_checks.R, which measures the
# cost per fit):
#   Rscript Additional_files/validation/timing_platform.R [fixed|open] [cores]   about 5 min
# Results: Additional_files/validation/results/timing_platform_cells_<horizon>.csv and
#          timing_platform_total_<horizon>.csv (CPU hours and wall time on 'cores' workers,
#          R = 1000 and 2000).
#
# Method. The cost of a borrowing model is a + b x (distinct data states) per fit, and there is
# one fit per analysis (method_computation_checks.R, section A). The number of analyses and of
# distinct data states per analysis depend on the stopping decisions, which are similar for all
# e-value methods. They are counted here with the cheap 'no borrowing' model for every
# recruitment design and scenario (R = 200, scaled to R = 2000 with the measured share of
# distinct states). a and b per model come from section A (R = 20 and 60, balanced design);
# the rest of the simulation is linear in R. Measured on this computer (2 cores); the cluster's
# speed per core differs.

args <- commandArgs(TRUE)
horizon <- if(length(args) >= 1) args[1] else 'fixed'
cores <- if(length(args) >= 2) as.integer(args[2]) else 8
source('setting.R')
source('additional_functions.R')
out_dir <- 'Additional_files/validation/results'
fits <- read.csv(file.path(out_dir, 'method_computation_fits.csv'))
fits <- fits[fits$look_every == look_every, ]
R_target <- 2000
R_count <- 200

# Cost per fit and per data state, per model (two runs: R = 20 and R = 60)
cost <- do.call(rbind, lapply(split(fits, fits$model), function(x){
  x <- x[order(x$R), ]
  b <- diff(x$seconds_fits) / diff(x$states)
  a <- (x$seconds_fits[1] - b * x$states[1]) / x$fits[1]
  rest <- x$seconds_cell[2] - x$seconds_fits[2]   # simulation outside the fits, at R = 60
  data.frame(model = x$model[1], a = max(a, 0), b = max(b, 0), rest_per_trial = rest / x$R[2],
             share_distinct = x$distinct_share[2])
}))
print(cost)

# Fits and distinct data states per cell, counted with 'no borrowing'
count_engine <- function(engine){
  log <- new.env()
  log$states <- integer()
  inner <- engine$posterior
  engine$posterior <- function(Y, N, need = NULL, seed = NULL){
    log$states <- c(log$states, nrow(Y))
    return(inner(Y, N, need, seed))
  }
  engine$log <- log
  return(engine)
}
cells <- list()
for(rec in names(Recruitment)){
  for(sc in names(Scenario)){
    d <- make_design(Recruitment[[rec]], 'no borrowing', horizon)
    p_true <- Scenario[[sc]][!is.na(Recruitment[[rec]]$rate)]
    eng <- count_engine(make_engine('no borrowing', d$layout, p_true))
    r <- simulate_trials(p_true, d, eng, R_count, seed = 1)
    st <- eng$log$states
    # Distinct states per fit at R = 2000: at most R; the share of distinct states measured at
    # R = 200 is used as an upper bound (it falls with R)
    cells[[length(cells) + 1]] <- data.frame(recruitment = rec, scenario = sc, fits = length(st),
                                             share = sum(st[-1]) / (R_count * (length(st) - 1)),
                                             duration = mean(tapply(r$time, r$trial, max)))
  }
}
cells <- do.call(rbind, cells)

# Predicted minutes per cell and model, at R = 1000 and R = 2000
predict_cells <- function(R_run){
  pred <- merge(cells, cost, by = NULL)
  pred$R <- R_run
  pred$minutes <- with(pred, (fits * a + b * fits * pmin(share, 1) * R_run + rest_per_trial * R_run) / 60)
  return(pred)
}

# Wall time of simulate.R: the cells in the order of simulate.R (expand.grid: recruitment
# fastest, then scenario, then model), every free worker takes the next cell
# (preschedule = FALSE). Comparator cells take about a minute; the calibration of the
# comparators (before the workers start) about 5 minutes.
wall_time <- function(pred, cores){
  sim <- expand.grid(recruitment = names(Recruitment), scenario = names(Scenario), model = Models,
                     stringsAsFactors = FALSE)
  m <- merge(sim, pred[, c('recruitment', 'scenario', 'model', 'minutes')], all.x = TRUE, sort = FALSE)
  m <- m[order(match(m$model, Models), match(m$scenario, names(Scenario)), match(m$recruitment, names(Recruitment))), ]
  m$minutes[is.na(m$minutes)] <- 1
  free <- rep(0, cores)
  for(x in m$minutes){
    i <- which.min(free)
    free[i] <- free[i] + x
  }
  return(5 + max(free))
}

tot <- NULL
for(R_run in c(1000, R_target)){
  pred <- predict_cells(R_run)
  if(R_run == R_target){
    write.csv(pred[order(pred$model, pred$recruitment, pred$scenario), ],
              file.path(out_dir, sprintf('timing_platform_cells_%s.csv', horizon)), row.names = FALSE)
  }
  by_model <- aggregate(minutes ~ model, pred, sum)
  tot <- rbind(tot, data.frame(horizon = horizon, R = R_run, model = c(by_model$model, 'all e-value methods'),
                               cpu_hours = c(by_model$minutes, sum(pred$minutes)) / 60,
                               longest_cell_hours = c(tapply(pred$minutes, pred$model, max)[by_model$model],
                                                      max(pred$minutes)) / 60,
                               wall_hours = c(rep(NA, nrow(by_model)), wall_time(pred, cores) / 60), cores = cores))
}
write.csv(tot, file.path(out_dir, sprintf('timing_platform_total_%s.csv', horizon)), row.names = FALSE)
print(cells, digits = 3)
print(tot, digits = 3, row.names = FALSE)
