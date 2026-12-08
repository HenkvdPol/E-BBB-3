################################################################################
# How every method is computed, and checks against MCMC (2026-12-07)
################################################################################

# Run from the repository folder:
#   Rscript Additional_files/validation/method_computation_checks.R          all checks (about 25 min, 2 cores)
#   Rscript Additional_files/validation/method_computation_checks.R --quick  without D and E (about 10 min)
#   add --skip-A to reuse the saved section A (method_computation_fits.csv)
# Report: Additional_files/docs/method-computation-2026-12-07.md.
# Results in Additional_files/validation/results/:
#   method_computation_checks.csv   every check (PASS, FAIL or INFO)
#   method_computation_fits.csv     section A: model fits per analysis, data states, MCMC draws, seconds
#   method_computation_states.csv   sections B to D: posterior summaries per method, state and basket
#   method_computation_paths.csv    section E: block factors with JAGS at every analysis
#
# Sections:
#   A. Accounting: is every borrowing model refitted at every analysis, and how often does the
#      two-way model run its MCMC sampler? Run time per cell and extrapolation to R = 2000.
#   B. The conjugate EX/NEX of eBBB: the production posterior against the same model in JAGS,
#      and against the hierarchical EXNEX (it is a simplification).
#   C. The hierarchical one-way EXNEX ('EXNEX' per therapy and 'Bayesian: EXNEX'): numerical
#      integration over (mu, tau) against JAGS, with and without the truncation of the grid.
#   D. The two-way EX/NEX against JAGS with the current code (two data states).
#   E. MCMC at every analysis: the e-value paths of simulated trials recomputed with a new JAGS
#      fit at every analysis, against the production paths ('EXNEX' and 'two-way EX/NEX').

args <- commandArgs(TRUE)
quick <- '--quick' %in% args
source('setting.R')
source('additional_functions.R')
source('Additional_files/validation/reference_functions.R')
library(Matrix)
out_dir <- 'Additional_files/validation/results'
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

checks <- data.frame(section = character(), check = character(), expected = character(), value = character(),
                     status = character())
record <- function(section, check, ok, expected, value){
  status <- if(is.na(ok)) 'INFO' else if(isTRUE(ok)) 'PASS' else 'FAIL'
  checks[nrow(checks) + 1, ] <<- list(section, check, expected, value, status)
  cat(sprintf('  %-4s %s  [expected %s; got %s]\n', status, check, expected, value))
}
f <- function(x, d = 3){
  return(paste(signif(x, d), collapse = ', '))
}
grid <- theta_grid(p0)
pbar <- (p0 + p1) / 2
states_out <- list()


################################################################################
cat('\nA. Accounting: model fits at every required primary analysis\n')
################################################################################
# Every call of engine$posterior is recorded: one per required primary analysis (and the empty
# platform before the first block). It receives the DISTINCT platform data states of the
# trials (trials with identical data share one fit) and the (state, basket) pairs that need
# a posterior (undecided primary tests and tests decided now). Expansion-only looks need no fit.
count_engine <- function(engine){
  # Wraps engine$posterior; the log is in engine$log$rows
  log <- new.env()
  log$rows <- list()
  inner <- engine$posterior
  engine$posterior <- function(Y, N, need = NULL, seed = NULL){
    t0 <- proc.time()[['elapsed']]
    out <- inner(Y, N, need, seed)
    nd <- if(is.null(need)) matrix(TRUE, nrow(Y), ncol(Y)) else need
    log$rows[[length(log$rows) + 1]] <- c(states = nrow(Y), states_with_data = sum(rowSums(N) > 0 & rowSums(nd) > 0),
                                          pairs = sum(nd), seconds = proc.time()[['elapsed']] - t0)
    return(out)
  }
  engine$log <- log
  return(engine)
}

fit_rows <- list()
scen <- 'mixed active and null'
rec <- 'balanced'
models_A <- Models[comparator_type(Models) == 'e-value']
# --skip-A: reuse the saved accounting of an earlier run of this script (section A is slow)
fits_file <- file.path(out_dir, 'method_computation_fits.csv')
skip_A <- '--skip-A' %in% args && file.exists(fits_file)
for(le in if(skip_A) numeric(0) else c(5, 1)){
  for(m in models_A){
    for(R_A in c(20, 60)){
      look_every_saved <- look_every
      look_every <- le
      d <- make_design(Recruitment[[rec]], m, 'fixed')
      look_every <- look_every_saved
      p_true <- Scenario[[scen]]
      eng <- count_engine(make_engine(m, d$layout, p_true))
      t0 <- proc.time()[['elapsed']]
      r <- simulate_trials(p_true, d, eng, R_A, seed = 11, fit_seed = 12, trace = TRUE)
      secs <- proc.time()[['elapsed']] - t0
      lg <- do.call(rbind, eng$log$rows)
      tr <- attr(r, 'trace')
      previous_status <- matrix(0L, R_A, nrow(d$layout))
      required_looks <- 0L
      for(z in tr){
        need <- z$status == 0L | (previous_status == 0L & z$status != 0L)
        required_looks <- required_looks + as.integer(any(need))
        previous_status <- z$status
      }
      mcmc_draws <- if(m == 'two-way EX/NEX') sum(lg[, 'states_with_data']) * mcmc$chains * (mcmc$burn + mcmc$keep) else 0
      fit_rows[[length(fit_rows) + 1]] <- data.frame(model = m, look_every = le, R = R_A, analyses = length(tr),
                                                     fits = nrow(lg), states = sum(lg[, 'states']),
                                                     states_per_fit = mean(lg[, 'states']),
                                                     distinct_share = sum(lg[-1, 'states']) / (R_A * (nrow(lg) - 1)),
                                                     pairs = sum(lg[, 'pairs']), mcmc_runs = if(m == 'two-way EX/NEX') sum(lg[, 'states_with_data']) else 0,
                                                     mcmc_iterations_per_run = if(m == 'two-way EX/NEX') mcmc$chains * (mcmc$burn + mcmc$keep) else 0,
                                                     mcmc_draws = mcmc_draws, seconds_fits = sum(lg[, 'seconds']), seconds_cell = secs,
                                                     expected_fits = 1L + required_looks)
      cat(sprintf('  look_every %d, R %d, %-15s analyses %3d, fits %3d, states/fit %6.1f, seconds %6.1f\n',
                  le, R_A, m, length(tr), nrow(lg), mean(lg[, 'states']), secs))
    }
  }
}
fits <- if(skip_A) read.csv(fits_file) else do.call(rbind, fit_rows)
# Remove any derived timing columns before recomputing them below.
fits <- fits[, setdiff(names(fits), c('seconds_R60', 'minutes_R2000')), drop = FALSE]

# One initial empty-platform fit plus each look with an undecided test or a newly
# decided primary test. A pure expansion look does not require another posterior.
for(le in c(5, 1)){
  x <- fits[fits$look_every == le & fits$R == 60, ]
  if('expected_fits' %in% names(x)){
    record('A', sprintf('look_every = %d: engine calls match initial plus required primary fits', le),
           all(x$fits == x$expected_fits), 'fits = 1 + primary looks requiring a posterior',
           paste(sprintf('%s %d/%d', x$model, x$fits, x$expected_fits), collapse = '; '))
  }else{
    record('A', sprintf('look_every = %d: cached historical accounting lacks current-policy trace needs', le),
           NA, 'rerun section A to check current policy', 'historical file reused; no current fit-count assertion')
  }
}
tw <- fits[fits$model == 'two-way EX/NEX' & fits$R == 60, ]
record('A', 'two-way EX/NEX MCMC accounting at required primary analyses', NA,
       'number of MCMC runs and draws (R = 60)',
       paste(sprintf('look_every %d: %d analyses, %d runs of %d iterations, %.2g draws', tw$look_every, tw$analyses,
                     tw$mcmc_runs, tw$mcmc_iterations_per_run, tw$mcmc_draws), collapse = '; '))
record('A', 'distinct data states per fit / trials (identical trials share a fit)', NA, 'share at R = 60',
       paste(sprintf('look_every %d: %.2f', tw$look_every, tw$distinct_share), collapse = '; '))

# Run time per cell: a + b R from R = 20 and 60, extrapolated to R = 2000 (an upper bound
# for the share of distinct states, which falls slightly with R).
ext <- do.call(rbind, lapply(split(fits, list(fits$model, fits$look_every), drop = TRUE), function(x){
  b <- diff(x$seconds_cell) / diff(x$R)
  a <- x$seconds_cell[1] - b * x$R[1]
  data.frame(model = x$model[1], look_every = x$look_every[1], seconds_R60 = x$seconds_cell[2],
             minutes_R2000 = (a + b * 2000) / 60)
}))
fits <- merge(fits, ext, by = c('model', 'look_every'))
write.csv(fits, file.path(out_dir, 'method_computation_fits.csv'), row.names = FALSE)
for(le in c(5, 1)){
  x <- ext[ext$look_every == le, ]
  record('A', sprintf('extrapolated minutes per cell at R = 2000, look_every = %d (balanced, %s, 2 cores here)', le, scen),
         NA, 'per model', paste(sprintf('%s %.1f', x$model, x$minutes_R2000), collapse = '; '))
}


################################################################################
cat('\nB. Conjugate EX/NEX (eBBB): production against the same model in JAGS\n')
################################################################################
# One therapy (column) with 4 cancer types. In eBBB's EX/NEX, the EX prior of a basket is
# Beta(a0 + responses, b0 + non-responses) of the OTHER cohorts of the therapy at weight 1,
# the NEX prior Beta(a0, b0); P(EX) = p_ex is updated with the beta-binomial likelihood.
lay41 <- grid_layout(4, 1)
v <- function(...) c(...)
column_states <- list(
  'null (3/30 each)'                     = list(y = v(3, 3, 3, 3), n = v(30, 30, 30, 30)),
  'one active (9/30) among null'         = list(y = v(9, 3, 3, 3), n = v(30, 30, 30, 30)),
  'all active (9/30 each)'               = list(y = v(9, 9, 9, 9), n = v(30, 30, 30, 30)),
  'heterogeneous (0, 2, 6, 12 of 20)'    = list(y = v(0, 2, 6, 12), n = v(20, 20, 20, 20)),
  'early (0/3, 1/3, 0/2, empty)'         = list(y = v(0, 1, 0, 0), n = v(3, 3, 2, 0)),
  'new arm: empty next to 3 active'      = list(y = v(8, 9, 7, 0), n = v(30, 30, 30, 0)))
eng_conj <- make_engine('EX/NEX', lay41, rep(p0, 4))
eng_exnex <- make_engine('EXNEX', lay41, rep(p0, 4))
sum_rows <- function(state, method, s){
  s$state <- state
  s$method <- method
  s$basket <- seq_len(nrow(s))
  return(s)
}
# Production against an MCMC reference: the largest |difference|, and whether every difference
# is within 4 Monte Carlo standard errors of the reference (batch means) plus a small grid
# tolerance. Measures: P(p > p0), restricted mean, P(EX) and log factors of 2/5 and 5/5.
tol <- c(p_above = 0.002, rmean = 0.002, pex = 0.002, lf2 = 0.01, lf5 = 0.01)
compare <- function(prod, ref, se){
  prod$lf2 <- log(prod$f2)
  prod$lf5 <- log(prod$f5)
  ref$lf2 <- log(ref$f2)
  ref$lf5 <- log(ref$f5)
  out <- sapply(names(tol), function(m){
    d <- abs(prod[[m]] - ref[[m]])
    ok <- is.na(d) | d <= 4 * se[[m]] + tol[[m]]
    z <- (d / se[[m]])[se[[m]] > 1e-4]   # |diff| / SE where the reference has Monte Carlo error
    return(c(max_diff = max(d, na.rm = TRUE), within = all(ok), max_z = if(length(z)) max(z, na.rm = TRUE) else NA))
  })
  return(out)
}
report <- function(section, what, cmp){
  # cmp = list of compare() results (one per state)
  for(m in names(tol)){
    md <- max(sapply(cmp, function(x){x['max_diff', m]}))
    ok <- all(sapply(cmp, function(x){x['within', m] == 1}))
    mz <- suppressWarnings(max(sapply(cmp, function(x){x['max_z', m]}), na.rm = TRUE))
    record(section, sprintf('%s: %s = JAGS within 4 MC SE + %g', what, m, tol[[m]]), ok, 'all baskets and states',
           sprintf('largest |diff| %s (largest |diff|/SE %.1f)', f(md), mz))
  }
}
max_diff <- list()
cmp_B <- list()
for(st in names(column_states)){
  y <- column_states[[st]]$y
  n <- column_states[[st]]$n
  po <- eng_conj$posterior(matrix(y, 1), matrix(n, 1))
  prod <- summ_grid(matrix(po$logpost[1, , ], 4), po$pex[1, ], grid)
  # Same conjugate model in JAGS, basket by basket (draws in one matrix, one column per basket)
  dr <- lapply(1:4, function(k){
    aE <- a0 + sum(y[-k])
    bE <- b0 + sum(n[-k] - y[-k])
    return(conjugate_exnex_jags(y[k], n[k], aE, bE, a0, b0, p_ex, seed = k))
  })
  pd <- qlogis(pmin(pmax(sapply(dr, function(x){x$p}), 1e-12), 1 - 1e-12))
  dd <- sapply(dr, function(x){x$d})
  jg <- summ_draws(pd, dd, grid)
  jse <- summ_draws_se(pd, dd, grid)
  # The hierarchical EXNEX of the same column (production quadrature)
  pe <- eng_exnex$posterior(matrix(y, 1), matrix(n, 1))
  hier <- summ_grid(matrix(pe$logpost[1, , ], 4), pe$pex[1, ], grid)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'EX/NEX conjugate: production', prod)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'EX/NEX conjugate: JAGS', jg)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'EXNEX hierarchical: production', hier)
  cmp_B[[st]] <- compare(prod, jg, jse)
  max_diff[[st]] <- c(hier_rmean = max(abs(prod$rmean - hier$rmean)), hier_pabove = max(abs(prod$p_above - hier$p_above)),
                      hier_lf2 = max(abs(log(prod$f2 / hier$f2))))
}
report('B', 'conjugate EX/NEX (production)', cmp_B)
md <- do.call(rbind, max_diff)
record('B', 'conjugate EX/NEX differs from the hierarchical EXNEX (it is a simplification): largest |difference| of the restricted mean, per state',
       NA, 'per state', paste(sprintf('%s %.3f', rownames(md), md[, 'hier_rmean']), collapse = '; '))
record('B', 'same, largest |difference| of P(p > p0 | data), per state', NA, 'per state',
       paste(sprintf('%s %.3f', rownames(md), md[, 'hier_pabove']), collapse = '; '))


################################################################################
cat('\nC. Hierarchical one-way EXNEX: quadrature over (mu, tau) against JAGS\n')
################################################################################
mdC <- list()
cmp_C <- list()
for(st in names(column_states)){
  y <- column_states[[st]]$y
  n <- column_states[[st]]$n
  pe <- eng_exnex$posterior(matrix(y, 1), matrix(n, 1))
  prod <- summ_grid(matrix(pe$logpost[1, , ], 4), pe$pex[1, ], grid)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'EXNEX hierarchical: production', prod)
  dr <- oneway_jags(y, n, rep(1, 4), bayes_exnex, p0, grid, truncate = TRUE, n_iter = 25000, n_chains = 4)
  jt <- summ_draws(dr$theta, dr$d, grid)
  cmp_C[[st]] <- compare(prod, jt, summ_draws_se(dr$theta, dr$d, grid))
  du <- oneway_jags(y, n, rep(1, 4), bayes_exnex, p0, grid, truncate = FALSE, n_iter = 25000, n_chains = 4, seed = 7)
  ju <- summ_draws(du$theta, du$d, grid)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'EXNEX: JAGS, grid ranges', jt)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'EXNEX: JAGS, untruncated mu and tau', ju)
  mdC[[st]] <- c(u_rmean = max(abs(prod$rmean - ju$rmean)), u_pabove = max(abs(prod$p_above - ju$p_above)),
                 u_lf2 = max(abs(log(prod$f2 / ju$f2))))
}
report('C', 'EXNEX per therapy, quadrature over (mu, tau)', cmp_C)
mdC <- do.call(rbind, mdC)
record('C', 'truncation of mu to [-8, 4] and tau to [0, 4] (production grid) against the untruncated priors in JAGS',
       NA, 'largest |diff|: restricted mean; P(p > p0); log factor 2/5',
       paste(f(max(mdC[, 'u_rmean'])), f(max(mdC[, 'u_pabove'])), f(max(mdC[, 'u_lf2'])), sep = '; '))

# The comparator 'Bayesian: EXNEX' pools all 12 baskets in one EXNEX model
lay43 <- grid_layout(4, 3)
eng_all <- engine_oneway(grid, bayes_exnex$nex_p, n_max = 30, w_ex = bayes_exnex$p_ex,
                         hyper = oneway_hyper(p0, bayes_exnex$mu_sd, bayes_exnex$tau_scale))
y12 <- v(9, 3, 3, 9, 3, 3, 9, 3, 3, 9, 3, 3)
po <- eng_all$posterior(matrix(y12, 1), matrix(30L, 1, 12))
prod12 <- summ_grid(matrix(po$logpost[1, , ], 12), po$pex[1, ], grid)
dr <- oneway_jags(y12, rep(30, 12), rep(1, 12), bayes_exnex, p0, grid, n_iter = 25000, n_chains = 4)
j12 <- summ_draws(dr$theta, dr$d, grid)
states_out[[length(states_out) + 1]] <- sum_rows('12 baskets, biomarker 1 active (9/30)', 'Bayesian: EXNEX: production', prod12)
states_out[[length(states_out) + 1]] <- sum_rows('12 baskets, biomarker 1 active (9/30)', 'Bayesian: EXNEX: JAGS', j12)
report('C', "comparator 'Bayesian: EXNEX' (12 baskets, 9/30 or 3/30)", list(compare(prod12, j12, summ_draws_se(dr$theta, dr$d, grid))))


################################################################################
if(!quick){
cat('\nD. Two-way EX/NEX against JAGS (current code)\n')
################################################################################
eng_tw <- make_engine('two-way EX/NEX', lay43, rep(p0, 12))
prior_tw <- environment(eng_tw$posterior)$prior
tw_states <- list('biomarker 1 active (6/20)' = list(y = v(6, 2, 2, 6, 2, 2, 6, 2, 2, 6, 2, 2), n = rep(20, 12)),
                  'therapy 3 added: empty column' = list(y = v(6, 2, 0, 6, 2, 0, 6, 2, 0, 6, 2, 0),
                                                       n = v(20, 20, 0, 20, 20, 0, 20, 20, 0, 20, 20, 0)))
for(st in names(tw_states)){
  y <- tw_states[[st]]$y
  n <- tw_states[[st]]$n
  po <- eng_tw$posterior(matrix(y, 1), matrix(n, 1), seed = 3)
  prod <- summ_grid(matrix(po$logpost[1, , ], 12), po$pex[1, ], grid)
  dr <- twoway_jags(y, n, lay43, prior_tw, grid, n_iter = 25000, n_burn = 5000, n_chains = 4)
  jg <- summ_draws(dr$theta, dr$d, grid)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'two-way EX/NEX: production', prod)
  states_out[[length(states_out) + 1]] <- sum_rows(st, 'two-way EX/NEX: JAGS', jg)
  # The production sampler has Monte Carlo error itself (2 x 1000 draws): the earlier
  # validation (two-way-validation.md) found up to 0.01 in the restricted mean and 0.1-0.15
  # in log factors against JAGS. These are recorded as information.
  record('D', sprintf('two-way, %s: largest |diff| with JAGS (restricted mean; P(p > p0); P(EX); log factor 2/5)', st),
         max(abs(prod$rmean - jg$rmean)) < 0.015 && max(abs(log(prod$f2 / jg$f2))) < 0.15, '< 0.015; -; -; < 0.15',
         paste(f(max(abs(prod$rmean - jg$rmean))), f(max(abs(prod$p_above - jg$p_above))), f(max(abs(prod$pex - jg$pex))),
               f(max(abs(log(prod$f2 / jg$f2)))), sep = '; '))
}


################################################################################
cat('\nE. MCMC at every analysis: e-value paths with a new JAGS fit at every analysis\n')
################################################################################
# Two simulated trials of the balanced platform (therapy 3 added at t_add), scenario
# 'mixed active and null'. At every analysis, the production prior of the next block is
# replaced by JAGS draws given the same data, restricted to (p0, 1] (framework.tex, eq. mc),
# and the block factor of the same block is recomputed. Same data path: the comparison is
# per block on production-generated histories. It is not a full counterfactual JAGS policy.
# Expansion outcomes may be past donors, but are never new factors for a decided primary test.
d <- make_design(Recruitment$balanced, 'EXNEX', 'fixed')
p_true <- Scenario[['mixed active and null']]
path_rows <- list()
for(m in c('EXNEX', 'two-way EX/NEX')){
  eng <- make_engine(m, d$layout, p_true)
  r <- simulate_trials(p_true, d, eng, 2, seed = 21, fit_seed = 22, trace = TRUE)
  tr <- attr(r, 'trace')
  for(s in 1:2){
    y_prev <- rep(0L, 12)
    n_prev <- rep(0L, 12)
    lE_prev <- rep(0, 12)
    lEf_prev <- rep(0, 12)
    status_prev <- rep(0L, 12)
    fit_y_prev <- y_prev; fit_n_prev <- n_prev
    for(a in seq_along(tr)){
      yk <- tr[[a]]$y[s, ]
      nk <- tr[[a]]$n[s, ]
      dn <- nk - n_prev
      upd <- dn > 0 & status_prev == 0L
      if(any(upd)){
        dr <- if(m == 'EXNEX'){
          oneway_jags(fit_y_prev, fit_n_prev, d$layout$col, bayes_exnex, p0, grid, n_iter = 5000, n_chains = 2, seed = 100 * s + a)
        }else{
          twoway_jags(fit_y_prev, fit_n_prev, d$layout, environment(eng$posterior)$prior, grid, n_iter = 5000, n_burn = 2000,
                      n_chains = 2, seed = 100 * s + a)
        }
        pdraw <- plogis(dr$theta)
        for(k in which(upd)){
          path_rows[[length(path_rows) + 1]] <- data.frame(
            model = m, trial = s, analysis = a, time = tr[[a]]$time, basket = d$layout$basket[k], p_true = p_true[k],
            n_before = n_prev[k], dn = dn[k], dy = yk[k] - y_prev[k],
            logf_production = tr[[a]]$logE[s, k] - lE_prev[k],
            logf_jags = draws_log_factor(pdraw[, k], yk[k] - y_prev[k], dn[k], p0),
            logff_production = tr[[a]]$logEf[s, k] - lEf_prev[k],
            logff_jags = draws_log_factor(pdraw[, k], yk[k] - y_prev[k], dn[k], p0, 'futility', p1))
        }
      }
      y_prev <- yk
      n_prev <- nk
      lE_prev <- tr[[a]]$logE[s, ]
      lEf_prev <- tr[[a]]$logEf[s, ]
      status_prev <- tr[[a]]$status[s, ]
      fit_y_prev <- tr[[a]]$y_borrow[s, ]
      fit_n_prev <- tr[[a]]$n_borrow[s, ]
    }
  }
  cat(sprintf('  %s: %d blocks recomputed with JAGS\n', m, sum(vapply(path_rows, function(x){x$model == m}, TRUE))))
}
paths <- do.call(rbind, path_rows)
paths <- within(paths, {
  logE_production <- ave(logf_production, model, trial, basket, FUN = cumsum)
  logE_jags <- ave(logf_jags, model, trial, basket, FUN = cumsum)
  logEf_production <- ave(logff_production, model, trial, basket, FUN = cumsum)
  logEf_jags <- ave(logff_jags, model, trial, basket, FUN = cumsum)
})
write.csv(paths, file.path(out_dir, 'method_computation_paths.csv'), row.names = FALSE)
for(m in unique(paths$model)){
  x <- paths[paths$model == m, ]
  record('E', sprintf('%s: JAGS at every analysis, blocks recomputed', m), NA, 'blocks; analyses',
         sprintf('%d blocks; %d analyses', nrow(x), length(unique(paste(x$trial, x$analysis)))))
  de <- abs(x$logf_production - x$logf_jags)
  df <- abs(x$logff_production - x$logff_jags)
  # Both sides have Monte Carlo error (JAGS: 2 x 5000 draws per analysis; the two-way
  # production sampler: 2 x 1000), so the check is on the 95th percentile.
  record('E', sprintf('%s: block log factor, production vs JAGS: |difference| median, 95th percentile, max (efficacy; futility)', m),
         quantile(de, 0.95) < 0.05 && quantile(df, 0.95) < 0.05, '95th percentile < 0.05',
         paste(f(c(median(de), quantile(de, 0.95), max(de))), f(c(median(df), quantile(df, 0.95), max(df))), sep = '; '))
  fin <- x[!duplicated(paste(x$trial, x$basket), fromLast = TRUE), ]
  record('E', sprintf('%s: final log E per basket, production vs JAGS: largest |difference|', m),
         max(abs(fin$logE_production - fin$logE_jags)) < 0.3, '< 0.3', f(max(abs(fin$logE_production - fin$logE_jags))))
  first_action <- function(z, side){
    z <- z[order(z$time), ]
    eff <- z[[paste0('logE_', side)]] >= log(1 / alpha)
    fut <- z[[paste0('logEf_', side)]] >= log(1 / beta)
    hit <- which(eff | fut)
    if(!length(hit)) return(c(action = 'unresolved_on_saved_path', time = NA_character_))
    i <- hit[1]
    c(action = if(eff[i]) 'efficacy' else 'futility', time = as.character(z$time[i]))
  }
  paths_by_cohort <- split(x, interaction(x$trial, x$basket, drop = TRUE))
  same_first <- vapply(paths_by_cohort, function(z) {
    identical(first_action(z, 'production'), first_action(z, 'jags'))
  }, TRUE)
  record('E', sprintf('%s: first efficacy/futility action and time on saved paths', m), NA,
         'diagnostic; unresolved JAGS histories require continuation for a policy comparison',
         sprintf('%d of %d agree', sum(same_first), length(same_first)))
  same <- (fin$logE_production >= log(1 / alpha)) == (fin$logE_jags >= log(1 / alpha))
  record('E', sprintf('%s: E >= 1/alpha at the end of the saved data path: same terminal efficacy label', m), NA,
         'terminal efficacy labels only; not first-action/time agreement',
         sprintf('%d of %d%s', sum(same), length(same),
                 if(any(!same)) paste0('; log E production vs JAGS where different: ',
                                       paste(sprintf('%.3f vs %.3f', fin$logE_production[!same], fin$logE_jags[!same]),
                                             collapse = ', ')) else ''))
}
}

states_df <- do.call(rbind, states_out)
write.csv(states_df, file.path(out_dir, 'method_computation_states.csv'), row.names = FALSE)
write.csv(checks, file.path(out_dir, 'method_computation_checks.csv'), row.names = FALSE)
tab <- table(factor(checks$status, c('PASS', 'FAIL', 'INFO')))
cat(sprintf('\n%d PASS, %d FAIL, %d INFO\n', tab[['PASS']], tab[['FAIL']], tab[['INFO']]))
writeLines(capture.output(sessionInfo()), file.path(out_dir, 'method_computation_session.txt'))
if(tab[['FAIL']] > 0) quit(status = 1)
