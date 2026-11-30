################################################################################
# Figures of the simulation study
################################################################################

# Run from this folder after simulate.R:
#   Rscript create_plots.R open              (or fixed)
#   Rscript create_plots.R open 2000 2026    (R and start seed: only needed when the
#                                             cells are not yet combined and the folder
#                                             holds cells of more than one run)
# Reads Result/<horizon>/results.Rdata (made by simulate.R; otherwise the files of the
# separate cells are combined first) and saves, per recruitment design:
#   Figures/fig_baskets_<recruitment>   rejection rate per basket (mean +/- 2 SE), all scenarios
#   Figures/fig_tradeoff_<recruitment>  mean power against expected total sample size
#   Tables/table_<recruitment>          per scenario and model: mean type I error per null basket,
#                                       FWER, mean power and total sample size, each with its
#                                       standard-error interval (mean +/- z_se SE); .csv and .tex
# The figures as .png and .pdf. The legend and the table name the type of every method:
# e-value (sequential), frequentist or Bayesian (one analysis at n_fixed patients).
# To leave methods out of the figures and tables, set models_to_plot below.

source('setting.R')

if(length(commandArgs(trailingOnly = TRUE)) == 0){
  args <- c('fixed')
}else{
  args <- commandArgs(trailingOnly = TRUE)
}
horizon <- args[1]

# Additional functions in use (combine_results, summarise_trials).
source('additional_functions.R')


################################################################################
# Load the dataframe
################################################################################

folder <- file.path('Result', horizon)
if(file.exists(file.path(folder, 'results.Rdata'))){
  load(file.path(folder, 'results.Rdata'))
}else{
  # The separate cells: in cells/ (simulate.R) or in the folder itself (older runs).
  pattern <- if(length(args) >= 3) paste0('^sim-', args[2], '-', args[3], '-[0-9]+\\.Rdata$') else '^sim-.*\\.Rdata$'
  files <- c(list.files(file.path(folder, 'cells'), pattern = pattern, full.names = TRUE),
             list.files(folder, pattern = pattern, full.names = TRUE))
  runs <- unique(sub('-[0-9]+\\.Rdata$', '', basename(files)))
  if(length(files) == 0){
    stop('No results in ', folder, ': run simulate.R first.')
  }
  if(length(runs) > 1){
    stop('Cells of more than one run in ', folder, ' (', paste(runs, collapse = ', '),
         '): give R and the start seed, e.g. Rscript create_plots.R ', horizon, ' 2000 2026')
  }
  Results <- combine_results(files, names(Scenario), Models)
  save(Results, file = file.path(folder, 'results.Rdata'))
}
dir.create(file.path(folder, 'Figures'), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(folder, 'Tables'), showWarnings = FALSE, recursive = TRUE)

# Null basket: p <= p0. Runs before 2026-11-30 marked basket (1,1) of the additive
# scenario (p = p0 up to rounding, 1e-17 above) as active; this corrects it.
Results$null <- Results$p_true <= p0 + 1e-12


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
                   'EX/NEX' = '#009E73', 'similarity' = '#CC79A7', 'two-way EX/NEX' = '#D55E00',
                   'oracle' = '#999999', 'frequentist: binomial test' = '#0072B2',
                   'Bayesian: no borrowing' = '#882255', 'Bayesian: EXNEX' = '#332288')
type_shapes <- c('e-value' = 21, 'frequentist' = 24, 'Bayesian' = 22)
type_labels <- c('e-value' = 'E-value (sequential)',
                 'frequentist' = sprintf('Frequentist (one analysis at n = %d)', n_fixed),
                 'Bayesian' = sprintf('Bayesian (one analysis at n = %d)', n_fixed))

# Names in the figures and tables: the type of method, then what it borrows from.
model_labels <- c('no borrowing'   = 'E-value | No borrowing',
                  'power, equal'   = 'E-value | Power prior: tumour type + biomarker',
                  'power, column'  = 'E-value | Power prior: biomarker group',
                  'EX/NEX'         = 'E-value | EX/NEX: biomarker group',
                  'similarity'     = 'E-value | Similarity weights (JSD)',
                  'two-way EX/NEX' = 'E-value | Two-way EX/NEX',
                  'oracle'         = 'E-value | Oracle (true rate)',
                  'frequentist: binomial test' = 'Frequentist | Exact binomial test',
                  'Bayesian: no borrowing'     = sprintf('Bayesian | No borrowing, Beta(%g, %g)', bayes_a0, bayes_b0),
                  'Bayesian: EXNEX'            = 'Bayesian | EXNEX')

# Methods in the figures and tables: NULL = all methods in the results; or a selection,
# e.g. c('no borrowing', 'two-way EX/NEX', 'frequentist: binomial test', 'Bayesian: EXNEX').
models_to_plot <- NULL
if(!is.null(models_to_plot)){
  Results <- Results[Results$engine %in% models_to_plot, ]
}
models_in <- intersect(Models, levels(droplevels(Results$engine)))


################################################################################
# Pre-processing
################################################################################

# Interval in the figures and tables: mean +/- z_se standard errors (2: about 95%).
z_se <- 2

# Type of every method; thresholds of the Bayesian comparators (simulate.R)
Results$type <- comparator_type(as.character(Results$engine))
thr_file <- file.path(folder, 'thresholds.csv')
Thresholds <- if(file.exists(thr_file)) read.csv(thr_file) else NULL
note_methods <- function(recruitment){
  # Line for the figures: how the comparators decide
  txt <- sprintf('E-value methods: sequential, stop at E >= %g or n_max. Comparators: one analysis per basket at n = %d.',
                 1 / alpha, n_fixed)
  th <- Thresholds[Thresholds$recruitment == recruitment, ]
  if(!is.null(th) && nrow(th)){
    txt <- paste0(txt, '\nBayesian: reject if P(p > p0 | data) > gamma (',
                  paste(sprintf('%s %.4f', sub('Bayesian: ', '', th$model), th$threshold), collapse = ', '),
                  ifelse(all(th$calibrated), '; calibrated in the global null).', ').'))
  }
  return(txt)
}

# One row per trial: false rejections, missed active baskets, total sample size.
Trials <- summarise_trials(Results)

# Rejection rate per basket and its standard error (binomial, over the trials).
Baskets <- aggregate(reject ~ recruitment + scenario + engine + basket + null + p_true, Results, mean)
Baskets$trials <- aggregate(reject ~ recruitment + scenario + engine + basket + null + p_true, Results, length)$reject
Baskets$reject_se <- sqrt(Baskets$reject * (1 - Baskets$reject) / Baskets$trials)

# Mean and standard error of a per-trial quantity
mean_se <- function(x){
  x <- x[is.finite(x)]
  return(c(mean = mean(x), se = sd(x) / sqrt(length(x))))
}

# Per scenario and model: means and standard errors over the trials
summary_cell <- function(x){
  ti <- if(x$n_null[1] > 0) mean_se(x$false_rej / x$n_null) else c(NA, NA)
  fw <- if(x$n_null[1] > 0) mean_se(x$false_rej > 0) else c(NA, NA)
  pw <- if(x$n_active[1] > 0) mean_se(x$true_rej / x$n_active) else c(NA, NA)
  nn <- mean_se(x$N)
  return(data.frame(recruitment = x$recruitment[1], scenario = x$scenario[1], engine = x$engine[1],
                    trials = nrow(x),
                    typeI = ti[[1]], typeI_se = ti[[2]], FWER = fw[[1]], FWER_se = fw[[2]],
                    power = pw[[1]], power_se = pw[[2]], N = nn[[1]], N_se = nn[[2]]))
}
g <- interaction(Trials$recruitment, Trials$scenario, Trials$engine, drop = TRUE, lex.order = TRUE)
Summary <- do.call(rbind, lapply(split(Trials, g), summary_cell))
rownames(Summary) <- NULL
Summary$scenario <- factor(Summary$scenario, levels = names(Scenario))
Summary$engine <- factor(Summary$engine, levels = models_in)
Summary <- Summary[order(Summary$recruitment, Summary$scenario, Summary$engine), ]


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
    labs(x = 'basket (tumour type - biomarker group)', y = 'rejection rate', colour = 'method', shape = 'type',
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
# Figure: power against expected total sample size
################################################################################

figure_tradeoff <- function(recruitment){
  # recruitment = name in setting.R; one panel per scenario with active baskets
  pl <- Summary[Summary$recruitment == recruitment & !is.na(Summary$power), ]
  pl <- droplevels(pl)
  pl$type <- factor(comparator_type(as.character(pl$engine)), levels = names(type_shapes))
  p <- ggplot(pl, aes(N, power, colour = engine, fill = engine, shape = type)) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = model_colours, labels = model_labels) +
    scale_fill_manual(values = model_colours, guide = 'none') +
    scale_shape_manual(values = type_shapes, labels = type_labels, drop = TRUE) +
    guides(colour = guide_legend(ncol = 3, override.aes = list(shape = 16)),
           shape = guide_legend(override.aes = list(fill = 'grey40', colour = 'grey40'))) +
    facet_wrap(~ scenario, ncol = 3, scales = 'free_x') +
    labs(x = 'expected total sample size', y = 'mean power over active baskets', colour = 'method', shape = 'type',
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
  # Returns the table with numbers (for .csv) and writes nothing. Intervals of
  # percentages are cut at 0 and 100.
  x <- Summary[Summary$recruitment == recruitment, ]
  lo <- function(m, se, floor = -Inf){pmax(floor, m - z_se * se)}
  hi <- function(m, se, ceiling = Inf){pmin(ceiling, m + z_se * se)}
  out <- data.frame(scenario = x$scenario, type = comparator_type(as.character(x$engine)),
                    model = model_labels[as.character(x$engine)], trials = x$trials,
                    typeI_pct = 100 * x$typeI, typeI_lo = 100 * lo(x$typeI, x$typeI_se, 0), typeI_hi = 100 * hi(x$typeI, x$typeI_se, 1),
                    FWER_pct = 100 * x$FWER, FWER_lo = 100 * lo(x$FWER, x$FWER_se, 0), FWER_hi = 100 * hi(x$FWER, x$FWER_se, 1),
                    power_pct = 100 * x$power, power_lo = 100 * lo(x$power, x$power_se, 0), power_hi = 100 * hi(x$power, x$power_se, 1),
                    N = x$N, N_lo = lo(x$N, x$N_se), N_hi = hi(x$N, x$N_se))
  rownames(out) <- NULL
  return(out)
}

write_tex <- function(tab, file, recruitment){
  # tab = table_summary output; file = path of the .tex file
  # A longtable (breaks over pages); needs \\usepackage{booktabs, longtable}.
  cell <- function(m, l, h, d){
    ifelse(is.na(m), '--', sprintf(paste0('%.', d, 'f [%.', d, 'f, %.', d, 'f]'), m, l, h))
  }
  rows <- character(0)
  for(i in seq_len(nrow(tab))){
    first <- i == 1 || tab$scenario[i] != tab$scenario[i - 1]
    if(first && i > 1){
      rows <- c(rows, '\\midrule')
    }
    line <- paste(if(first) as.character(tab$scenario[i]) else '', tab$model[i],
                  cell(tab$typeI_pct[i], tab$typeI_lo[i], tab$typeI_hi[i], 2),
                  cell(tab$FWER_pct[i], tab$FWER_lo[i], tab$FWER_hi[i], 1),
                  cell(tab$power_pct[i], tab$power_lo[i], tab$power_hi[i], 1),
                  cell(tab$N[i], tab$N_lo[i], tab$N_hi[i], 0), sep = ' & ')
    rows <- c(rows, paste0(line, ' \\\\'))
  }
  writeLines(c(sprintf('%% %s recruitment, %s design: mean [mean - %g SE, mean + %g SE] over %d trials per cell',
                       recruitment, horizon, z_se, z_se, max(tab$trials)),
               '% Needs \\usepackage{booktabs, longtable}',
               '\\begin{longtable}{llllll}', '\\toprule',
               'Scenario & Model & Type I error per null basket (\\%) & FWER (\\%) & Power (\\%) & Total sample size \\\\',
               '\\midrule', '\\endhead', '\\bottomrule', '\\endfoot',
               rows, '\\end{longtable}'), file)
}


################################################################################
# Create all figures and tables
################################################################################

for(r in levels(droplevels(Results$recruitment))){
  ggsave(file.path(folder, 'Figures', paste0('fig_baskets_', r, '.pdf')), figure_baskets(r), width = 11, height = 15)
  ggsave(file.path(folder, 'Figures', paste0('fig_baskets_', r, '.png')), figure_baskets(r), width = 11, height = 15, dpi = 150)
  ggsave(file.path(folder, 'Figures', paste0('fig_tradeoff_', r, '.pdf')), figure_tradeoff(r), width = 11, height = 9)
  ggsave(file.path(folder, 'Figures', paste0('fig_tradeoff_', r, '.png')), figure_tradeoff(r), width = 11, height = 9, dpi = 150)
  tab <- table_summary(r)
  write.csv(tab, file.path(folder, 'Tables', paste0('table_', r, '.csv')), row.names = FALSE)
  write_tex(tab, file.path(folder, 'Tables', paste0('table_', r, '.tex')), r)
}
cat('\n Figures in', file.path(folder, 'Figures'), 'and tables in', file.path(folder, 'Tables'), '\n')
