################################################################################
# Figures of the simulation study
################################################################################

# Run from this folder after simulate.R:
#   Rscript create_plots.R fixed             latest completed run (or open)
#   Rscript create_plots.R fixed <run_id>    one completed run
#   Rscript create_plots.R open legacy       older results in Result/open/
#   Rscript create_plots.R open 2000 2026    older cell files with this R and seed
# Reads Result/<horizon>/<run_id>/results.Rdata and its saved run.rds settings.
# Older results without saved settings use setting.R with an explicit warning.
# The main results are the type I error per null cohort, the type II error and power per
# active cohort (power first), and the sample size per cohort. The FWER is still computed
# (Tables/statistics_<recruitment>.csv) but is left out of the figures and the main table.
# Saves alongside the selected results, per recruitment design:
#   Figures/fig_main_<recruitment>        type I error and power per scenario and method
#   Figures/fig_baskets_<recruitment>     rejection rate per basket (mean +/- 2 SE), all scenarios
#   Figures/fig_samplesize_<recruitment>  primary, expansion and total N per cohort
#   Figures/fig_tradeoff_<recruitment>    mean power against mean sample size per cohort
#   Tables/table_<recruitment>            per scenario and model: type I error, type II error,
#                                         power and sample size per null and active cohort,
#                                         each with its standard-error interval; .csv and .tex
#   Tables/samplesize_<recruitment>.csv   primary/expansion/total N and scheduled closure
#   Tables/statistics_<recruitment>.csv   all statistics per scenario and model, FWER included
# The figures as .png and .pdf. The legend and the table name the type of every method:
# e-value (sequential), frequentist or Bayesian.
# To leave methods out of the figures and tables, set models_to_plot below.

if(length(commandArgs(trailingOnly = TRUE)) == 0){
  args <- c('fixed')
}else{
  args <- commandArgs(trailingOnly = TRUE)
}
horizon <- args[1]
if(length(args) > 3){
  stop('Use create_plots.R <horizon> [run_id], or <horizon> <R> <seed> for legacy cells.')
}
legacy_selection <- length(args) == 3
if(legacy_selection && (!grepl('^[1-9][0-9]*$', args[2]) || !grepl('^[0-9]+$', args[3]))){
  stop('Legacy cell selection requires a positive integer R and a non-negative integer seed.')
}
run_id <- if(legacy_selection) 'legacy' else if(length(args) == 2) args[2] else NULL

# Additional functions in use (combine_results, summarise_trials).
source('additional_functions.R')


################################################################################
# Load the dataframe
################################################################################

folder <- resolve_run_folder(horizon, run_id)
run_file <- file.path(folder, 'run.rds')
Run <- if(file.exists(run_file)) readRDS(run_file) else NULL
legacy_settings_unknown <- is.null(Run)
if(!is.null(Run)){
  if(!isTRUE(Run$complete) || !is.list(Run$settings) || !identical(Run$horizon, horizon)){
    stop('The selected run has incomplete or inconsistent saved metadata: ', folder)
  }
  invisible(list2env(Run$settings, envir = environment()))
  Thresholds <- Run$thresholds
}else{
  warning('Legacy results have no saved settings: using current setting.R. Check that its settings match this run.',
          call. = FALSE)
  source('setting.R')
  thr_file <- file.path(folder, 'thresholds.csv')
  Thresholds <- if(file.exists(thr_file)) read.csv(thr_file) else NULL
}
# Runs before 2026-12-07 had no futility in the fixed design and no Simon comparator.
if(!exists('futility_rule')) futility_rule <- 'none'
if(!exists('simon_type')) simon_type <- 'optimal'
Simon <- if(!is.null(Run$simon)) Run$simon else simon_design(p0, p1, alpha, beta, type = simon_type)
# A current setting.R must never invent an expansion policy for an older run.
Platform <- if(!is.null(Run$settings$Platform)) Run$settings$Platform else NULL

result_file <- file.path(folder, 'results.Rdata')
if(!legacy_selection && file.exists(result_file)){
  result_env <- new.env(parent = emptyenv())
  load(result_file, envir = result_env)
  if(!exists('Results', envir = result_env, inherits = FALSE)){
    stop('The selected result file does not contain Results: ', result_file)
  }
  Results <- result_env$Results
}else{
  # Explicit legacy selectors always read their exact cells, even when an unrelated
  # combined results.Rdata already exists. They never replace that combined file.
  pattern <- if(legacy_selection) paste0('^sim-', args[2], '-', args[3], '-[0-9]+\\.Rdata$') else '^sim-.*\\.Rdata$'
  files <- c(list.files(file.path(folder, 'cells'), pattern = pattern, full.names = TRUE),
             list.files(folder, pattern = pattern, full.names = TRUE))
  runs <- unique(sub('-[0-9]+\\.Rdata$', '', basename(files)))
  if(length(files) == 0){
    stop('No matching cell files in ', folder, if(legacy_selection) paste0(' for R = ', args[2], ', seed = ', args[3]) else '',
         '. Refusing to substitute another run.')
  }
  if(anyDuplicated(basename(files))){
    stop('Duplicate cell filenames in the legacy folder and cells/; select one consistent set before plotting.')
  }
  if(length(runs) > 1){
    stop('Cells of more than one run in ', folder, ' (', paste(runs, collapse = ', '),
         '): give R and the start seed, e.g. Rscript create_plots.R ', horizon, ' 2000 2026')
  }
  Results <- combine_results(files, names(Scenario), Models)
}
dir.create(file.path(folder, 'Figures'), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(folder, 'Tables'), showWarnings = FALSE, recursive = TRUE)

# Null basket: p <= p0. Runs before 2026-11-30 marked basket (1,1) of the additive
# scenario (p = p0 up to rounding, 1e-17 above) as active; this corrects it.
Results$null <- Results$p_true <= p0 + 1e-12
Results <- reporting_columns(Results, n_stage1 = Simon$n1)


################################################################################
# Necessary Libraries
################################################################################
library(ggplot2)


################################################################################
# Colour coding and names of the borrowing models
################################################################################

# Colours of the methods (Okabe-Ito, then Tol for the comparators); black = reference,
# grey = benchmark. The shape shows the type of method (circle: e-value, triangle:
# frequentist, square: Bayesian).
model_colours <- c('no borrowing' = '#000000', 'power, equal' = '#E69F00', 'power, column' = '#56B4E9',
                   'EX/NEX' = '#009E73', 'EXNEX' = '#44AA99', 'similarity' = '#CC79A7',
                   'two-way EX/NEX' = '#D55E00', 'oracle' = '#999999', 'frequentist: binomial test' = '#0072B2',
                   'frequentist: Simon two-stage' = '#117733',
                   'Bayesian: no borrowing' = '#882255', 'Bayesian: EXNEX' = '#332288')
type_shapes <- c('e-value' = 21, 'frequentist' = 24, 'Bayesian' = 22)
type_labels <- c('e-value' = 'E-value (sequential)',
                 'frequentist' = 'Frequentist',
                 'Bayesian' = 'Bayesian')

# Names in the figures and tables: the type of method, then what it borrows from. In the
# platform, every biomarker group (column) is one targeted therapy.
model_labels <- c('no borrowing'   = 'E-value | No borrowing',
                  'power, equal'   = 'E-value | Power prior: cancer type + therapy',
                  'power, column'  = 'E-value | Power prior: therapy',
                  'EX/NEX'         = 'E-value | EX/NEX, conjugate (eBBB): therapy',
                  'EXNEX'          = 'E-value | EXNEX (hierarchical): therapy',
                  'similarity'     = 'E-value | Similarity weights (JSD)',
                  'two-way EX/NEX' = 'E-value | Two-way EX/NEX',
                  'oracle'         = 'E-value | Oracle (true rate)',
                  'frequentist: binomial test'   = 'Frequentist | Exact binomial test',
                  'frequentist: Simon two-stage' = sprintf('Frequentist | Simon two-stage (%d/%d, %d/%d)',
                                                           Simon$r1, Simon$n1, Simon$r, Simon$n),
                  'Bayesian: no borrowing'     = sprintf('Bayesian | No borrowing, Beta(%g, %g)', bayes_a0, bayes_b0),
                  'Bayesian: EXNEX'            = 'Bayesian | EXNEX (all cohorts)')

# Methods in the figures and tables: NULL = all methods in the results; or a selection,
# e.g. c('no borrowing', 'two-way EX/NEX', 'frequentist: binomial test', 'Bayesian: EXNEX').
models_to_plot <- NULL
if(!is.null(models_to_plot)){
  Results <- Results[Results$engine %in% models_to_plot, ]
}
models_in <- intersect(Models, unique(as.character(Results$engine)))


################################################################################
# Pre-processing
################################################################################

# Interval in the figures and tables: mean +/- z_se standard errors (2: about 95%).
z_se <- 2

# Type of every method; thresholds were loaded from this run's metadata above.
Results$type <- comparator_type(as.character(Results$engine))
note_methods <- function(recruitment){
  # Stopping rules and rounded thresholds of the selected run.
  if(legacy_settings_unknown){
    return('Legacy run: original stopping, analysis and expansion settings are unavailable. Hypothesis labels use current setting.R; verify against the original study settings.')
  }
  txt <- if(horizon == 'open'){
    sprintf('E-value primary test: efficacy E >= %g or futility E^f >= %g (p1 = %g); n_cap = %d is computational censoring.',
            1 / alpha, 1 / beta, p1, n_cap)
  }else if(futility_rule == 'evalue'){
    sprintf('E-value primary test: efficacy E >= %g, futility E^f >= %g (p1 = %g) or completion at n_max = %d.',
            1 / alpha, 1 / beta, p1, n_max)
  }else{
    sprintf('E-value primary test: efficacy E >= %g or completion at n_max = %d.', 1 / alpha, n_max)
  }
  txt <- paste0(txt, sprintf(' Analyses every %g time unit(s).', look_every))
  if(isTRUE(Platform$expansion$enabled)){
    txt <- paste0(txt, sprintf('\nAfter efficacy rejection: up to %d additional patients at %g times the original rate; the first decision is retained.',
                               Platform$expansion$additional_n, Platform$expansion$rate_multiplier))
  }
  if(!is.null(Platform$events) && nrow(Platform$events)){
    txt <- paste0(txt, ' Scheduled cohort/group openings and closures also apply (saved study calendar).')
  }
  if(any(models_in %in% c('frequentist: binomial test', 'Bayesian: no borrowing', 'Bayesian: EXNEX'))){
    txt <- paste0(txt, sprintf('\nBinomial/Bayesian primary tests: planned quota n = %d per cohort; scheduled closures may end recruitment earlier.', n_fixed))
  }
  if('frequentist: Simon two-stage' %in% models_in){
    txt <- paste0(txt, sprintf('\nSimon: pause at %d patients for stage 1; stop with <= %d responses, otherwise reject with > %d of %d.',
                               Simon$n1, Simon$r1, Simon$r, Simon$n))
  }
  th <- if(!is.null(Thresholds)) Thresholds[Thresholds$recruitment == recruitment, , drop = FALSE] else NULL
  if(!is.null(th) && nrow(th)){
    descriptions <- vapply(seq_len(nrow(th)), function(i){
      calibration <- if(!isTRUE(th$calibrated[i])){
        'user-set threshold'
      }else if(th$model[i] == 'Bayesian: no borrowing'){
        'exact binomial-equivalent calibration'
      }else{
        'empirical global-null calibration'
      }
      sprintf('%s: gamma approximately %.4f (%s)', sub('Bayesian: ', '', th$model[i]), th$threshold[i], calibration)
    }, character(1))
    txt <- paste0(txt, '\nBayesian: reject if P(p > p0 | data) > gamma.\n', paste(descriptions, collapse = '\n'), '.')
  }
  return(txt)
}

# One row per trial: false rejections, missed active baskets, sample sizes.
Trials <- summarise_trials(Results)

# Per cohort: the original primary decision, subsequent expansion, and total N.
# Unknown historical expansion fields stay NA rather than becoming N > n1.
Baskets <- summarise_baskets(Results, n_stage1 = Simon$n1)
Baskets$n <- Baskets$n_mean
Baskets$n_decision <- Baskets$n_decision_mean
Baskets$n_expansion <- Baskets$n_expansion_mean

# Mean and standard error of a per-trial quantity
mean_se <- function(x){
  if(!length(x) || any(!is.finite(x))) return(c(mean = NA_real_, se = NA_real_))
  return(c(mean = mean(x), se = sd(x) / sqrt(length(x))))
}

# Per scenario and model: means and standard errors over the trials
summary_cell <- function(x){
  ti <- if(x$n_null[1] > 0) mean_se(x$false_rej / x$n_null) else c(NA, NA)
  fw <- if(x$n_null[1] > 0) mean_se(x$false_rej > 0) else c(NA, NA)
  pw <- if(x$n_active[1] > 0) mean_se(x$true_rej / x$n_active) else c(NA, NA)
  nn <- mean_se(x$N)
  n0 <- if(x$n_null[1] > 0) mean_se(x$N_null / x$n_null) else c(NA, NA)
  n1 <- if(x$n_active[1] > 0) mean_se(x$N_active / x$n_active) else c(NA, NA)
  nc <- mean_se(x$N / (x$n_null + x$n_active))
  f0 <- if(x$n_null[1] > 0) mean_se(x$fut_null / x$n_null) else c(NA, NA)
  f1 <- if(x$n_active[1] > 0) mean_se(x$fut_active / x$n_active) else c(NA, NA)
  out <- data.frame(recruitment = x$recruitment[1], scenario = x$scenario[1], engine = x$engine[1],
                    trials = nrow(x),
                    typeI = ti[[1]], typeI_se = ti[[2]],
                    power = pw[[1]], power_se = pw[[2]], typeII = 1 - pw[[1]], typeII_se = pw[[2]],
                    n_null = n0[[1]], n_null_se = n0[[2]], n_active = n1[[1]], n_active_se = n1[[2]],
                    n_cohort = nc[[1]], n_cohort_se = nc[[2]], N = nn[[1]], N_se = nn[[2]],
                    futility_null = f0[[1]], futility_active = f1[[1]],
                    FWER = fw[[1]], FWER_se = fw[[2]])
  for(phase in c('decision', 'expansion')){
    total <- mean_se(x[[paste0('N_', phase)]])
    per_cohort <- mean_se(x[[paste0('N_', phase)]] / (x$n_null + x$n_active))
    out[[paste0('N_', phase)]] <- total[[1]]
    out[[paste0('N_', phase, '_se')]] <- total[[2]]
    out[[paste0('n_', phase, '_cohort')]] <- per_cohort[[1]]
    out[[paste0('n_', phase, '_cohort_se')]] <- per_cohort[[2]]
    for(group in c('null', 'active')){
      den <- x[[paste0('n_', group)]]
      v <- if(all(den > 0)) mean_se(x[[paste0('N_', phase, '_', group)]] / den) else c(NA, NA)
      nm <- paste0('n_', phase, '_', group)
      out[[nm]] <- v[[1]]
      out[[paste0(nm, '_se')]] <- v[[2]]
    }
  }
  for(metric in c('expanded', 'expansion_triggered', 'closed_scheduled')){
    for(group in c('null', 'active')){
      den <- x[[paste0('n_', group)]]
      nm <- paste0(metric, '_', group)
      out[[nm]] <- if(all(den > 0)) mean_se(x[[nm]] / den)[[1]] else NA_real_
    }
  }
  return(out)
}
g <- interaction(Trials$recruitment, Trials$scenario, Trials$engine, drop = TRUE, lex.order = TRUE)
Summary <- do.call(rbind, lapply(split(Trials, g), summary_cell))
rownames(Summary) <- NULL
Summary$scenario <- factor(Summary$scenario, levels = names(Scenario))
Summary$engine <- factor(Summary$engine, levels = models_in)
Summary <- Summary[order(Summary$recruitment, Summary$scenario, Summary$engine), ]


################################################################################
# Figure: type I error and power per scenario and method (the main results)
################################################################################

figure_main <- function(recruitment){
  # recruitment = name in setting.R
  # Left: mean type I error per null cohort (dashed: alpha). Middle: mean power per active
  # cohort, i.e. 1 - type II error (dashed: 1 - beta). Bars: mean +/- z_se standard errors.
  # Third panel: total N, including expansion, by null/active cohort status.
  x <- Summary[Summary$recruitment == recruitment, ]
  lab_t1 <- 'Type I error per null cohort'
  lab_pw <- 'Power per active cohort (= 1 - type II error)'
  lab_n <- 'Total N incl. expansion (open: null, filled: active)'
  labs3 <- c(lab_t1, lab_pw, lab_n)
  long <- rbind(data.frame(scenario = x$scenario, engine = x$engine, measure = lab_t1, value = x$typeI, se = x$typeI_se,
                           active = FALSE, upper = 1),
                data.frame(scenario = x$scenario, engine = x$engine, measure = lab_pw, value = x$power, se = x$power_se,
                           active = TRUE, upper = 1),
                data.frame(scenario = x$scenario, engine = x$engine, measure = lab_n, value = x$n_null, se = x$n_null_se,
                           active = FALSE, upper = Inf),
                data.frame(scenario = x$scenario, engine = x$engine, measure = lab_n, value = x$n_active, se = x$n_active_se,
                           active = TRUE, upper = Inf))
  long <- long[!is.na(long$value), ]
  long$measure <- factor(long$measure, levels = labs3)
  long$engine <- factor(long$engine, levels = rev(models_in))
  long$type <- factor(comparator_type(as.character(long$engine)), levels = names(type_shapes))
  long$fill <- ifelse(long$active | long$measure != lab_n, model_colours[as.character(long$engine)], 'white')
  refs <- data.frame(measure = factor(c(lab_t1, lab_pw), levels = labs3), ref = c(alpha, 1 - beta))
  p <- ggplot(long, aes(value, engine, colour = engine, fill = fill, shape = type)) +
    geom_vline(data = refs, aes(xintercept = ref), linetype = 'dashed', colour = 'grey40') +
    geom_linerange(aes(xmin = pmax(value - z_se * se, 0), xmax = pmin(value + z_se * se, upper)), linewidth = 0.4) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = model_colours, labels = model_labels, guide = 'none') +
    scale_fill_identity() +
    scale_shape_manual(values = type_shapes, labels = type_labels, drop = TRUE) +
    scale_y_discrete(labels = model_labels) +
    facet_grid(scenario ~ measure, scales = 'free_x', labeller = labeller(scenario = label_wrap_gen(18))) +
    labs(x = NULL, y = NULL, shape = 'type',
         title = sprintf('Type I error and power (%s recruitment, %s run)', recruitment, horizon),
         subtitle = paste0('Dashed: alpha = ', alpha, ' and power reference 1 - beta = ', 1 - beta,
                           ' (not a finite-horizon power guarantee). Bars: +/- ', z_se, ' Monte Carlo SE.\n',
                           note_methods(recruitment))) +
    theme_bw(base_size = 9) +
    theme(legend.position = 'bottom', strip.text.y = element_text(angle = 0))
  return(p)
}


################################################################################
# Figure: rejection rate per basket
################################################################################

figure_baskets <- function(recruitment){
  # recruitment = name in setting.R
  # Open symbols: null baskets (type I error, against alpha); filled: active baskets
  # (power). Shape: type of method. Bars: mean +/- z_se standard errors.
  b <- Baskets[Baskets$recruitment == recruitment, ]
  b$engine <- factor(b$engine, levels = models_in)
  b$type <- factor(comparator_type(as.character(b$engine)), levels = names(type_shapes))
  b$fill <- ifelse(b$null, 'white', model_colours[as.character(b$engine)])
  p <- ggplot(b, aes(basket, reject, colour = engine, shape = type, fill = fill)) +
    geom_hline(yintercept = alpha, linetype = 'dashed', colour = 'grey40') +
    geom_linerange(aes(ymin = pmax(reject - z_se * reject_se, 0), ymax = pmin(reject + z_se * reject_se, 1)),
                   position = position_dodge(width = 0.8), linewidth = 0.4) +
    geom_point(position = position_dodge(width = 0.8), size = 1.6, stroke = 0.6) +
    scale_shape_manual(values = type_shapes, labels = type_labels, drop = TRUE) +
    scale_colour_manual(values = model_colours, labels = model_labels) +
    scale_fill_identity() +
    guides(colour = guide_legend(ncol = 3, override.aes = list(shape = 16)),
           shape = guide_legend(override.aes = list(fill = 'grey40', colour = 'grey40'))) +
    facet_wrap(~ scenario, ncol = 2) +
    labs(x = 'cohort (cancer type - biomarker group/therapy)', y = 'rejection rate', colour = 'method', shape = 'type',
         title = sprintf('Rejection per basket (%s recruitment, %s run); dashed line: alpha per basket',
                         recruitment, horizon),
         subtitle = paste0('Filled: active baskets (power); open: null baskets (type I error). Bars: +/- ', z_se, ' SE.\n',
                           note_methods(recruitment))) +
    theme_bw(base_size = 10) +
    theme(legend.position = 'bottom', legend.box = 'vertical',
          axis.text.x = element_text(angle = 45, hjust = 1))
  return(p)
}


################################################################################
# Figure: sample size per basket (cohort)
################################################################################

figure_samplesize <- function(recruitment){
  # Three phases are displayed together so post-rejection recruitment is visible.
  # Open symbols: null cohorts; filled: active cohorts. N is averaged across all
  # trials, including zeros when expansion was not triggered.
  b <- Baskets[Baskets$recruitment == recruitment, ]
  phases <- c('At primary decision', 'Expansion after rejection', 'Total recruited')
  keep <- c('scenario', 'engine', 'basket', 'null')
  b <- rbind(data.frame(b[, keep], phase = phases[1], n = b$n_decision, n_se = b$n_decision_se),
             data.frame(b[, keep], phase = phases[2], n = b$n_expansion, n_se = b$n_expansion_se),
             data.frame(b[, keep], phase = phases[3], n = b$n, n_se = b$n_se))
  b <- b[!is.na(b$n), ]
  b$phase <- factor(b$phase, levels = phases)
  b$engine <- factor(b$engine, levels = models_in)
  b$type <- factor(comparator_type(as.character(b$engine)), levels = names(type_shapes))
  b$fill <- ifelse(b$null, 'white', model_colours[as.character(b$engine)])
  p <- ggplot(b, aes(basket, n, colour = engine, shape = type, fill = fill)) +
    geom_linerange(aes(ymin = pmax(n - z_se * n_se, 0), ymax = n + z_se * n_se),
                   position = position_dodge(width = 0.8), linewidth = 0.4) +
    geom_point(position = position_dodge(width = 0.8), size = 1.6, stroke = 0.6) +
    scale_shape_manual(values = type_shapes, labels = type_labels, drop = TRUE) +
    scale_colour_manual(values = model_colours, labels = model_labels) +
    scale_fill_identity() +
    guides(colour = guide_legend(ncol = 3, override.aes = list(shape = 16)),
           shape = guide_legend(override.aes = list(fill = 'grey40', colour = 'grey40'))) +
    facet_grid(scenario ~ phase, scales = 'free_y') +
    labs(x = 'cohort (cancer type - biomarker group/therapy)', y = 'mean sample size per cohort', colour = 'method',
         shape = 'type',
         title = sprintf('Primary, expansion and total sample size (%s recruitment, %s run)', recruitment, horizon),
         subtitle = paste0('Filled: active cohorts; open: null cohorts. Expansion is recruitment after the first rejection.',
                           ' Unknown historical expansion is omitted. Bars: +/- ', z_se, ' Monte Carlo SE.\n', note_methods(recruitment))) +
    theme_bw(base_size = 10) +
    theme(legend.position = 'bottom', legend.box = 'vertical',
          axis.text.x = element_text(angle = 45, hjust = 1))
  return(p)
}


################################################################################
# Figure: power against mean sample size per cohort
################################################################################

figure_tradeoff <- function(recruitment){
  # recruitment = name in setting.R; one panel per scenario with active baskets
  pl <- Summary[Summary$recruitment == recruitment & !is.na(Summary$power), ]
  pl <- droplevels(pl)
  pl$type <- factor(comparator_type(as.character(pl$engine)), levels = names(type_shapes))
  p <- ggplot(pl, aes(n_cohort, power, colour = engine, fill = engine, shape = type)) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = model_colours, labels = model_labels) +
    scale_fill_manual(values = model_colours, guide = 'none') +
    scale_shape_manual(values = type_shapes, labels = type_labels, drop = TRUE) +
    guides(colour = guide_legend(ncol = 3, override.aes = list(shape = 16)),
           shape = guide_legend(override.aes = list(fill = 'grey40', colour = 'grey40'))) +
    facet_wrap(~ scenario, ncol = 3, scales = 'free_x') +
    labs(x = 'mean total sample size per cohort, including expansion', y = 'mean power over active cohorts', colour = 'method',
         shape = 'type',
         title = sprintf('Power against sample size (%s recruitment, %s run)', recruitment, horizon),
         subtitle = note_methods(recruitment)) +
    theme_bw(base_size = 10) +
    theme(legend.position = 'bottom', legend.box = 'vertical')
  return(p)
}


################################################################################
# Table: means and standard-error intervals per scenario and model
################################################################################

table_summary <- function(recruitment){
  # recruitment = name in setting.R
  # Returns the main table with numbers (for .csv) and writes nothing: type I error per null
  # cohort, type II error and power per active cohort, primary/expansion/total N
  # per null and active cohort. Existing n_null/n_active columns mean total N.
  # Intervals of percentages are cut at 0 and 100. No FWER (see
  # table_statistics).
  x <- Summary[Summary$recruitment == recruitment, ]
  lo <- function(m, se, floor = -Inf){pmax(floor, m - z_se * se)}
  hi <- function(m, se, ceiling = Inf){pmin(ceiling, m + z_se * se)}
  out <- data.frame(scenario = x$scenario, type = comparator_type(as.character(x$engine)),
                    model = model_labels[as.character(x$engine)], trials = x$trials,
                    typeI_pct = 100 * x$typeI, typeI_lo = 100 * lo(x$typeI, x$typeI_se, 0), typeI_hi = 100 * hi(x$typeI, x$typeI_se, 1),
                    typeII_pct = 100 * x$typeII, typeII_lo = 100 * lo(x$typeII, x$typeII_se, 0), typeII_hi = 100 * hi(x$typeII, x$typeII_se, 1),
                    power_pct = 100 * x$power, power_lo = 100 * lo(x$power, x$power_se, 0), power_hi = 100 * hi(x$power, x$power_se, 1),
                    n_null = x$n_null, n_null_lo = lo(x$n_null, x$n_null_se, 0), n_null_hi = hi(x$n_null, x$n_null_se),
                    n_active = x$n_active, n_active_lo = lo(x$n_active, x$n_active_se, 0), n_active_hi = hi(x$n_active, x$n_active_se))
  for(phase in c('decision', 'expansion')){
    for(group in c('null', 'active')){
      nm <- paste0('n_', phase, '_', group)
      se <- x[[paste0(nm, '_se')]]
      out[[nm]] <- x[[nm]]
      out[[paste0(nm, '_lo')]] <- lo(x[[nm]], se, 0)
      out[[paste0(nm, '_hi')]] <- hi(x[[nm]], se)
    }
  }
  rownames(out) <- NULL
  return(out)
}

table_statistics <- function(recruitment){
  # All statistics per scenario and model, the FWER included (kept as a statistic, not shown).
  x <- Summary[Summary$recruitment == recruitment, ]
  x$model <- model_labels[as.character(x$engine)]
  return(x)
}

table_samplesize <- function(recruitment){
  # Per cohort: primary, expansion and total sample size with SE; actual
  # post-rejection recruitment; calendar closure and primary decision rates.
  b <- Baskets[Baskets$recruitment == recruitment, ]
  b$model <- model_labels[as.character(b$engine)]
  b <- b[order(b$scenario, match(b$engine, models_in), b$basket), ]
  return(b[, c('scenario', 'model', 'basket', 'p_true', 'null', 'entry', 'trials',
               'n_decision', 'n_decision_se', 'n_expansion', 'n_expansion_se', 'n', 'n_se',
               'time_mean', 'time_close_mean', 'stopped', 'expanded', 'expansion_triggered', 'closed_scheduled',
               'continued_past_stage1',
               'reject', 'reject_se')])
}

write_tex <- function(tab, file, recruitment){
  # tab = table_summary output; file = path of the .tex file
  # A longtable (breaks over pages); needs \\usepackage{booktabs, longtable}.
  cell <- function(m, l, h, d){
    ifelse(is.na(m), '--', sprintf(paste0('%.', d, 'f [%.', d, 'f, %.', d, 'f]'), m, l, h))
  }
  rows <- character(0)
  sample_rows <- character(0)
  for(i in seq_len(nrow(tab))){
    first <- i == 1 || tab$scenario[i] != tab$scenario[i - 1]
    if(first && i > 1){
      rows <- c(rows, '\\midrule')
    }
    line <- paste(if(first) as.character(tab$scenario[i]) else '', tab$model[i],
                  cell(tab$typeI_pct[i], tab$typeI_lo[i], tab$typeI_hi[i], 2),
                  cell(tab$typeII_pct[i], tab$typeII_lo[i], tab$typeII_hi[i], 1),
                  cell(tab$power_pct[i], tab$power_lo[i], tab$power_hi[i], 1), sep = ' & ')
    rows <- c(rows, paste0(line, ' \\\\'))
    for(group in c('null', 'active')){
      value_cell <- function(prefix){
        nm <- paste0(prefix, group)
        cell(tab[[nm]][i], tab[[paste0(nm, '_lo')]][i], tab[[paste0(nm, '_hi')]][i], 1)
      }
      sample_line <- paste(if(first && group == 'null') as.character(tab$scenario[i]) else '',
                           if(group == 'null') tab$model[i] else '', group,
                           value_cell('n_decision_'), value_cell('n_expansion_'), value_cell('n_'),
                           sep = ' & ')
      sample_rows <- c(sample_rows, paste0(sample_line, ' \\\\'))
    }
  }
  writeLines(c(sprintf('%% %s recruitment, %s design: mean [mean - %g SE, mean + %g SE] over %d trials per cell',
                       recruitment, horizon, z_se, z_se, max(tab$trials)),
               '% Needs \\usepackage{booktabs, longtable}',
               '\\begingroup\\footnotesize',
               '\\begin{longtable}{p{2.1cm}p{4.3cm}rrr}', '\\toprule',
               paste('Scenario & Model & Type I error per null cohort (\\%) & Type II error per active cohort (\\%)',
                     '& Power (\\%) \\\\'),
               '\\midrule', '\\endhead', '\\bottomrule', '\\endfoot',
               rows, '\\end{longtable}',
               '% Sample size: primary decision, post-rejection expansion, total recruitment.',
               '\\begin{longtable}{p{1.8cm}p{3.4cm}lrrr}', '\\toprule',
               'Scenario & Model & Cohorts & Primary $n$ & Expansion $n$ & Total $n$ \\\\',
               '\\midrule', '\\endhead', '\\bottomrule', '\\endfoot',
               sample_rows, '\\end{longtable}', '\\endgroup'), file)
}


################################################################################
# Create all figures and tables
################################################################################

for(r in levels(droplevels(Results$recruitment))){
  n_scen <- length(unique(Summary$scenario[Summary$recruitment == r]))
  h_main <- 2 + 0.25 * length(models_in) * n_scen
  ggsave(file.path(folder, 'Figures', paste0('fig_main_', r, '.pdf')), figure_main(r), width = 11, height = h_main, limitsize = FALSE)
  ggsave(file.path(folder, 'Figures', paste0('fig_main_', r, '.png')), figure_main(r), width = 11, height = h_main, dpi = 150,
         limitsize = FALSE)
  ggsave(file.path(folder, 'Figures', paste0('fig_baskets_', r, '.pdf')), figure_baskets(r), width = 11, height = 15)
  ggsave(file.path(folder, 'Figures', paste0('fig_baskets_', r, '.png')), figure_baskets(r), width = 11, height = 15, dpi = 150)
  h_sample <- max(7, 3 * n_scen + 3)
  ggsave(file.path(folder, 'Figures', paste0('fig_samplesize_', r, '.pdf')), figure_samplesize(r), width = 16, height = h_sample,
         limitsize = FALSE)
  ggsave(file.path(folder, 'Figures', paste0('fig_samplesize_', r, '.png')), figure_samplesize(r), width = 16, height = h_sample,
         dpi = 150, limitsize = FALSE)
  ggsave(file.path(folder, 'Figures', paste0('fig_tradeoff_', r, '.pdf')), figure_tradeoff(r), width = 11, height = 9)
  ggsave(file.path(folder, 'Figures', paste0('fig_tradeoff_', r, '.png')), figure_tradeoff(r), width = 11, height = 9, dpi = 150)
  tab <- table_summary(r)
  write.csv(tab, file.path(folder, 'Tables', paste0('table_', r, '.csv')), row.names = FALSE)
  write_tex(tab, file.path(folder, 'Tables', paste0('table_', r, '.tex')), r)
  write.csv(table_samplesize(r), file.path(folder, 'Tables', paste0('samplesize_', r, '.csv')), row.names = FALSE)
  write.csv(table_statistics(r), file.path(folder, 'Tables', paste0('statistics_', r, '.csv')), row.names = FALSE)
}
cat('\n Figures in', file.path(folder, 'Figures'), 'and tables in', file.path(folder, 'Tables'), '\n')
