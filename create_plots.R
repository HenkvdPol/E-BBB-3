################################################################################
# Figures of the simulation study
################################################################################

# Run from this folder after simulate.R:
#   Rscript create_plots.R open              (or fixed)
#   Rscript create_plots.R open 2000 2026    (R and start seed: only needed when the
#                                             cells are not yet combined and the folder
#                                             holds cells of more than one run)
# Reads Result/<horizon>/results.Rdata (made by simulate.R; otherwise the files of the
# separate cells are combined first) and saves the figures in Result/<horizon>/Figures/:
#   typeI_<recruitment>_<nn>-<scenario>   null baskets of scenario nn (type I error)
#   power_<recruitment>_<nn>-<scenario>   active baskets of scenario nn (power)
#   tradeoff_<recruitment>                power against the total sample size
# Each figure as .png and .pdf. A scenario without null baskets has no type I figure,
# and one without active baskets has no power figure.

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

# Null basket: p <= p0. Runs before 2026-11-30 marked basket (1,1) of the additive
# scenario (p = p0 up to rounding, 1e-17 above) as active; this corrects it.
Results$null <- Results$p_true <= p0 + 1e-12


################################################################################
# Necessary Libraries
################################################################################
library(ggplot2)
library(grid)


################################################################################
# Colour coding and names of the borrowing models
################################################################################

# Colours of the borrowing models (Okabe-Ito); black = reference, grey = benchmark.
model_colours <- c('no borrowing' = '#000000', 'power, equal' = '#E69F00', 'power, column' = '#56B4E9',
                   'EX/NEX' = '#009E73', 'similarity' = '#CC79A7', 'two-way EX/NEX' = '#D55E00',
                   'oracle' = '#999999')
model_shapes <- c('no borrowing' = 16, 'power, equal' = 17, 'power, column' = 15, 'EX/NEX' = 18,
                  'similarity' = 4, 'two-way EX/NEX' = 8, 'oracle' = 1)

# Names in the figures: what the prior of the e-value borrows from (setting.R).
model_labels <- c('no borrowing'   = 'No borrowing',
                  'power, equal'   = 'Power prior: tumour type + biomarker',
                  'power, column'  = 'Power prior: biomarker group',
                  'EX/NEX'         = 'EX/NEX: biomarker group',
                  'similarity'     = 'Similarity weights (JSD)',
                  'two-way EX/NEX' = 'Two-way EX/NEX',
                  'oracle'         = 'Oracle (true rate)')
models_in <- intersect(Models, levels(droplevels(Results$engine)))


################################################################################
# Pre-processing
################################################################################

# One row per trial: false rejections, missed active baskets, total sample size.
Trials <- summarise_trials(Results)

# Final e-value per trial and basket (log10 scale). A basket is rejected exactly when
# this reaches log10(1/alpha), as the e-process stops at rejection.
Results$log10E <- Results$logE / log(10)
threshold <- log10(1 / alpha)
y_limits <- c(-2, 3.6)   # axis of the box plots (cut); the boxes use all values

# File names: number and name of the scenario
scenario_file <- function(s){
  return(sprintf('%02d-%s', match(s, names(Scenario)), gsub('[^a-z0-9]+', '-', tolower(s))))
}

# Saving a figure of one or two panels (above each other) as .png and .pdf
save_figure <- function(plots, file, width, height, heights = c(2, 1)){
  # plots = list of one or two ggplots; file = path without extension
  for(type in c('png', 'pdf')){
    if(type == 'png'){
      png(paste0(file, '.png'), width = width, height = height, units = 'in', res = 150,
          type = if(capabilities('cairo')) 'cairo' else getOption('bitmapType'))
    }else{
      pdf(paste0(file, '.pdf'), width = width, height = height)
    }
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(length(plots), 1, heights = unit(heights[seq_along(plots)], 'null'))))
    for(i in seq_along(plots)){
      print(plots[[i]], vp = viewport(layout.pos.row = i, layout.pos.col = 1))
    }
    dev.off()
  }
}

theme_study <- theme_bw(base_size = 11) +
  theme(legend.position = 'top', panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), strip.background = element_rect(fill = 'grey95'),
        plot.title = element_text(face = 'bold'))


################################################################################
# Figure: final e-values per basket (box plots over the trials)
################################################################################

figure_evalues <- function(recruitment, scenario, null){
  # recruitment, scenario = names in setting.R; null = TRUE (type I error) or FALSE (power)
  d <- Results[Results$recruitment == recruitment & Results$scenario == scenario & Results$null == null, ]
  d <- droplevels(d)
  # Basket with its true response rate
  lab <- unique(d[, c('basket', 'p_true')])
  lab <- lab[order(lab$basket), ]
  d$basket_lab <- factor(d$basket, levels = lab$basket,
                         labels = sprintf('%s\np = %.2f', lab$basket, lab$p_true))
  d$model <- factor(d$engine, levels = models_in)

  # Rejection rate per basket and model (share above the dashed line), printed at the top
  rate <- aggregate(reject ~ basket_lab + model, d, mean)
  rate$label <- sprintf('%.1f', 100 * rate$reject)
  what <- if(null) 'false rejections' else 'rejections'

  p <- ggplot(d, aes(x = basket_lab, y = log10E, fill = model)) +
    geom_hline(yintercept = threshold, linetype = 'dashed', colour = 'grey30') +
    geom_boxplot(position = position_dodge(width = 0.85), width = 0.75, linewidth = 0.3,
                 outlier.size = 0.4, outlier.alpha = 0.35, outlier.stroke = 0) +
    geom_text(data = rate, aes(x = basket_lab, y = y_limits[2], label = label, group = model),
              position = position_dodge(width = 0.85), angle = 90, hjust = 1, size = 2.5,
              colour = 'grey20', inherit.aes = FALSE) +
    scale_fill_manual(values = model_colours, labels = model_labels, name = NULL, drop = TRUE) +
    coord_cartesian(ylim = y_limits) +
    guides(fill = guide_legend(nrow = 2)) +
    labs(x = NULL, y = 'final e-value (log10)',
         title = sprintf('%s: %s (%s recruitment, %s design)',
                         if(null) 'Type I error' else 'Power', scenario, recruitment, horizon),
         subtitle = sprintf(paste('%s baskets; box plots over %d trials. Dashed line: E = 1/alpha = %g;',
                                  'points above it are %s. Numbers at the top: %% of trials with a rejection.'),
                            if(null) 'Null (p <= p0)' else 'Active (p > p0)',
                            length(unique(d$trial)), 1 / alpha, what)) +
    theme_study
  return(list(plot = p, rate = rate))
}


################################################################################
# Table figure: number of false rejections (or missed active baskets) per trial
################################################################################

figure_counts <- function(recruitment, scenario, null){
  # recruitment, scenario = names in setting.R
  # null = TRUE: false rejections per trial; FALSE: active baskets not rejected per trial
  # A table (as a figure): % of trials with 0, 1, 2, 3 or more, the share with at least
  # one (FWER for null baskets) and the mean number per trial.
  tr <- Trials[Trials$recruitment == recruitment & Trials$scenario == scenario, ]
  k <- if(null) tr$false_rej else tr$missed
  model <- factor(tr$engine, levels = models_in)
  cat_k <- factor(pmin(k, 3), levels = 0:3, labels = c('0', '1', '2', '3 or more'))
  tab <- as.data.frame(prop.table(table(model = model, column = cat_k), 1))
  tab$value <- 100 * tab$Freq
  tab$label <- sprintf('%.1f%%', tab$value)
  any_k <- data.frame(model = levels(model), column = if(null) 'at least 1 (FWER)' else 'at least 1',
                      value = 100 * as.vector(tapply(k > 0, model, mean)))
  any_k$label <- sprintf('%.1f%%', any_k$value)
  mean_k <- data.frame(model = levels(model), column = 'mean number',
                       value = as.vector(tapply(k, model, mean)))
  mean_k$label <- sprintf('%.3f', mean_k$value)
  tab <- rbind(tab[, c('model', 'column', 'value', 'label')], any_k, mean_k)
  tab$column <- factor(tab$column, levels = unique(tab$column))
  tab$model <- factor(tab$model, levels = rev(models_in))
  # Shade relative to the largest value in the column
  tab$shade <- ave(tab$value, tab$column, FUN = function(v){if(max(v) > 0) v / max(v) else v})

  p <- ggplot(tab, aes(x = column, y = model)) +
    geom_tile(aes(alpha = shade), fill = '#3C5488', colour = 'white') +
    geom_text(aes(label = label), size = 3.2) +
    geom_point(aes(x = 0.35, colour = model), shape = 15, size = 3.5) +
    scale_alpha_continuous(range = c(0.03, 0.35), guide = 'none') +
    scale_colour_manual(values = model_colours, guide = 'none') +
    scale_y_discrete(labels = model_labels) +
    scale_x_discrete(position = 'top', expand = expansion(add = c(0.75, 0.5))) +
    labs(x = NULL, y = NULL,
         title = if(null) 'Number of false rejections per trial (% of trials)'
                 else 'Number of active baskets not rejected per trial (% of trials)') +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = 'bold'),
          axis.text.x.top = element_text(face = 'bold'))
  return(p)
}


################################################################################
# Figure: power against total sample size, per scenario
################################################################################

figure_tradeoff <- function(recruitment){
  # recruitment = name in setting.R
  tr <- Trials[Trials$recruitment == recruitment & Trials$n_active > 0, ]
  g <- interaction(tr$scenario, tr$engine, drop = TRUE, lex.order = TRUE)
  one <- function(x){
    pw <- sum(x$true_rej) / sum(x$n_active)
    q <- quantile(x$N, c(0.1, 0.25, 0.75, 0.9))
    data.frame(scenario = x$scenario[1], model = x$engine[1], power = pw,
               power_se = sqrt(pw * (1 - pw) / sum(x$n_active)),
               N_mean = mean(x$N), N10 = q[[1]], N25 = q[[2]], N75 = q[[3]], N90 = q[[4]])
  }
  s <- do.call(rbind, lapply(split(tr, g), one))
  s$model <- factor(s$model, levels = models_in)
  s$scenario <- factor(s$scenario, levels = names(Scenario))
  s <- droplevels(s)

  p <- ggplot(s, aes(y = power, colour = model, shape = model)) +
    geom_segment(aes(x = N10, xend = N90, yend = power), linewidth = 0.3, alpha = 0.6) +
    geom_segment(aes(x = N25, xend = N75, yend = power), linewidth = 1.3, alpha = 0.6) +
    geom_errorbar(aes(x = N_mean, ymin = power - 2 * power_se, ymax = power + 2 * power_se),
                  width = 0, linewidth = 0.4) +
    geom_point(aes(x = N_mean), size = 2.4, stroke = 0.8) +
    facet_wrap(~ scenario, ncol = 3, scales = 'free') +
    scale_colour_manual(values = model_colours, labels = model_labels, name = NULL) +
    scale_shape_manual(values = model_shapes, labels = model_labels, name = NULL) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    labs(x = 'total sample size of the trial', y = 'power (share of active baskets rejected)',
         title = sprintf('Power against sample size (%s recruitment, %s design)', recruitment, horizon),
         subtitle = paste('Point: mean sample size; thick bar: 25-75% and thin bar: 10-90% of the trials;',
                          'vertical bar: power +/- 2 SE. Axes differ per scenario.')) +
    theme_study +
    theme(panel.grid.major.x = element_line(colour = 'grey92'))
  return(p)
}


################################################################################
# Create all figures
################################################################################

for(r in levels(droplevels(Results$recruitment))){
  for(s in levels(droplevels(Results$scenario))){
    in_cell <- Results$recruitment == r & Results$scenario == s & Results$trial == 1 &
      Results$engine == models_in[1]
    if(any(Results$null[in_cell])){
      a <- figure_evalues(r, s, null = TRUE)
      save_figure(list(a$plot, figure_counts(r, s, null = TRUE)),
                  file.path(folder, 'Figures', paste0('typeI_', r, '_', scenario_file(s))), 12, 9.5, c(2.2, 1))
    }
    if(any(!Results$null[in_cell])){
      a <- figure_evalues(r, s, null = FALSE)
      save_figure(list(a$plot, figure_counts(r, s, null = FALSE)),
                  file.path(folder, 'Figures', paste0('power_', r, '_', scenario_file(s))), 12, 9.5, c(2.2, 1))
    }
  }
  save_figure(list(figure_tradeoff(r)), file.path(folder, 'Figures', paste0('tradeoff_', r)), 12, 10)
}
cat('\n Figures in', file.path(folder, 'Figures'), '\n')
