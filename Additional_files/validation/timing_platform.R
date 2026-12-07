################################################################################
# Run time of the platform study (look_every = 1), estimated per cell (2026-12-07)
################################################################################

# Run from the repository folder (after method_computation_checks.R, which measures the
# cost per fit):
#   Rscript Additional_files/validation/timing_platform.R         about 5 min
# Results: Additional_files/validation/results/timing_platform_cells.csv and
#          timing_platform_total.csv.
#
# Method. The cost of a borrowing model is a + b x (distinct data states) per fit, and there is
# one fit per analysis (method_computation_checks.R, section A). The number of analyses and of
# distinct data states per analysis depend on the stopping decisions, which are similar for all
# e-value methods. They are counted here with the cheap 'no borrowing' model for every
# recruitment design and scenario (R = 200, scaled to R = 2000 with the measured share of
# distinct states). a and b per model come from section A (R = 20 and 60, balanced design);
# the rest of the simulation is linear in R. Measured on this computer (2 cores); the cluster's
# speed per core differs.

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
    d <- make_design(Recruitment[[rec]], 'no borrowing', 'fixed')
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

# Predicted minutes per cell and model at R = 2000
pred <- merge(cells, cost, by = NULL)
pred$minutes <- with(pred, (fits * a + b * fits * pmin(share, 1) * R_target + rest_per_trial * R_target) / 60)
pred <- pred[order(pred$model, pred$recruitment, pred$scenario), ]
write.csv(pred, file.path(out_dir, 'timing_platform_cells.csv'), row.names = FALSE)
tot <- aggregate(minutes ~ model + recruitment, pred, sum)
tot$cpu_hours <- tot$minutes / 60
write.csv(tot, file.path(out_dir, 'timing_platform_total.csv'), row.names = FALSE)
print(cells, digits = 3)
print(tot, digits = 3)
cat(sprintf('\nTotal for the e-value methods at R = %d, look_every = %g: %.1f CPU hours (fixed design); comparators add minutes.\n',
            R_target, look_every, sum(tot$minutes) / 60))
cat(sprintf('Longest cell: %.0f minutes (%s, %s, %s).\n', max(pred$minutes), pred$model[which.max(pred$minutes)],
            pred$recruitment[which.max(pred$minutes)], pred$scenario[which.max(pred$minutes)]))
