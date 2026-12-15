################################################################################
# Does the simulation implement the platform-trial definition?
# Updated for scheduled windows and genuine post-rejection expansion.
# Historical CSV counts do not certify this version until it is executed.
################################################################################

# Run from the repository folder:
#   Rscript Additional_files/validation/platform_definition_checks.R          all checks (about 20 min, 1 core)
#   Rscript Additional_files/validation/platform_definition_checks.R --quick  without the two-way model (about 5 min)
# Report: Additional_files/docs/platform-definition.md.
# Results in Additional_files/validation/results/:
#   platform_definition_checks.csv   every check (PASS, FAIL or INFO), by part of the definition
#   platform_exact_oc.csv            exact operating characteristics of one cohort without borrowing
#
# The definition (researcher, 2026-12-07), split into its parts D1-D9:
#   D1 Basket trials evaluate a single targeted therapy across multiple cancer types that
#      share the same molecular alteration,
#   D2 whereas umbrella trials test different targeted therapies within a single cancer type
#      by assigning patients to treatment arms based on distinct molecular subtypes.
#   D3 Platform trials extend these concepts through an adaptive framework
#   D4 that can simultaneously evaluate multiple therapies administered on different biomarkers
#   D5 and dynamically add,
#   D6 modify,
#   D7 or discontinue treatment arms as evidence emerges
#   D8 and typically also introduces a statistical model that allows expanding cohorts with
#      response whereas cohorts without effect can be closed early.
#   D9 framework.tex is kept: one hypothesis test per basket (cohort), type I error <= alpha
#      per cohort, also for arms added later and with futility stopping.
# Plus S: the Simon two-stage comparator (checked only when the sample size is sufficient).

args <- commandArgs(TRUE)
quick <- '--quick' %in% args
source('setting.R')
source('additional_functions.R')
source('Additional_files/validation/open_ended_functions.R')
library(Matrix)
out_dir <- 'Additional_files/validation/results'
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

checks <- data.frame(part = character(), check = character(), expected = character(), value = character(),
                     status = character())
record <- function(part, check, ok, expected, value){
  status <- if(is.na(ok)) 'INFO' else if(isTRUE(ok)) 'PASS' else 'FAIL'
  checks[nrow(checks) + 1, ] <<- list(part, check, expected, value, status)
  cat(sprintf('  %-4s %s %s  [expected %s; got %s]\n', status, part, check, expected, value))
}
f <- function(x, d = 3){
  return(paste(signif(x, d), collapse = ', '))
}
grid <- theta_grid(p0)


################################################################################
cat('\nD1, D2: the grid is a set of basket trials (columns) and umbrella trials (rows)\n')
################################################################################
for(rec in names(Recruitment)){
  d <- make_design(Recruitment[[rec]], 'no borrowing', 'fixed')
  lay <- d$layout
  per_col <- table(lay$col)
  per_row <- table(lay$row)
  record('D1', sprintf('%s: every therapy (column) is given to >= 2 cancer types with its biomarker', rec),
         all(per_col >= 2), '>= 2 cohorts per column', paste(per_col, collapse = ', '))
  record('D2', sprintf('%s: every cancer type (row) has >= 2 therapies, one per molecular subtype', rec),
         all(per_row >= 2), '>= 2 cohorts per row', paste(per_row, collapse = ', '))
  record('D2', sprintf('%s: a cohort is one (cancer type, biomarker) pair, so the arm is known before the outcome', rec),
         !anyDuplicated(paste(lay$row, lay$col)), 'unique (row, column) pairs', as.character(nrow(lay)))
}


################################################################################
cat('\nD3-D8: a simulated platform (balanced, mixed active and null)\n')
################################################################################
scen <- 'mixed active and null'
p_true <- Scenario[[scen]]
d <- complete_design(make_design(Recruitment$balanced, 'no borrowing', 'fixed'))
added <- d$entry > 0
models_P <- c('no borrowing', 'EXNEX', if(!quick) 'two-way EX/NEX')
R_P <- 40
runs <- list()
for(m in models_P){
  eng <- make_engine(m, d$layout, p_true)
  runs[[m]] <- simulate_trials(p_true, d, eng, R_P, seed = 31, fit_seed = 32, trace = TRUE)
}
r <- runs[['no borrowing']]
tr <- attr(r, 'trace')
times <- vapply(tr, function(a){a$time}, 0)
n_at <- function(tr, a){tr[[a]]$n}

# D3: adaptive framework: interim analyses every look_every time units, decisions at many of them
record('D3', 'interim analyses every look_every time units', all(abs(diff(times) - look_every) < 1e-9),
       sprintf('spacing %g', look_every), f(unique(round(diff(times), 9))))
dec_times <- sort(unique(r$time[r$reject | r$stopped]))
record('D3', 'primary efficacy/futility decisions occur at several interim analyses', length(dec_times) > 1,
       '> 1 distinct decision time', as.character(length(dec_times)))

# D4: several therapies recruit at the same time
recruiting_therapies <- vapply(seq_along(tr)[-1], function(a){
  grew <- n_at(tr, a) > n_at(tr, a - 1)
  return(length(unique(d$layout$col[colSums(grew) > 0])))
}, 0)
record('D4', 'several therapies (columns) recruit in the same interval', max(recruiting_therapies) >= 3,
       '3 therapies at once (after t_add)', as.character(max(recruiting_therapies)))

# D5: group and individual openings restrict actual accrual. Each cohort's first
# block uses a prior frozen at the preceding analysis, checked independently in
# test_calendar_platform.R; prior variability alone is not a predictability proof.
entry_ok <- all(vapply(seq_along(tr), function(a) {
  before <- which(d$entry >= times[a])
  !length(before) || all(n_at(tr, a)[, before, drop = FALSE] == 0)
}, TRUE))
record('D5', 'every scheduled cohort has zero recruitment before its own effective opening',
       entry_ok, 'n = 0 before or at entry', '')
record('D5', 'the added cohorts recruit after their applicable group/individual opening',
       all(n_at(tr, length(tr))[, added, drop = FALSE] > 0), 'n > 0 eventually', '')
for(m in models_P){
  a_add <- which(abs(times - t_add) < 1e-9)
  pm <- attr(runs[[m]], 'trace')[[a_add]]$prior_mean[, added, drop = FALSE]
  record('D5', sprintf('%s: prior-mean variability across trials at group opening', m), NA,
         'descriptive only; frozen-prior test is in calendar_platform', f(max(apply(pm, 2, sd))))
}

# D6: modification means actual accelerated enrollment after rejection, not a
# changing posterior or merely progressing beyond Simon's first-stage sample size.
simon <- simon_design(p0, p1, alpha, beta, type = simon_type)
d_mod <- list(layout = grid_layout(1, 1), n_max = 8, rate = 1, entry = 0,
              look_every = 3, alpha = alpha, futility = 'evalue', p1 = p1, beta = beta,
              expansion = list(enabled = TRUE, additional_n = 3L, rate_multiplier = 2, borrow = TRUE))
x_mod <- array(FALSE, c(1, 1, 11)); x_mod[1, 1, 1:3] <- TRUE
r_mod <- simulate_trials(p1, d_mod, engine_ebbb(grid, d_mod$layout, 'no borrowing'), 1,
                         X = x_mod, trace = TRUE)
record('D6', 'post-rejection expansion restarts at the decision and recruits the additional quota at 2x',
       r_mod$reject && r_mod$n_decision == 3 && r_mod$time == 3 &&
         r_mod$n_expansion == 3 && r_mod$n == 6 && abs(r_mod$time_close - 4.5) < 1e-9,
       'primary n=3 at t=3; total n=6; close t=4.5',
       sprintf('n_primary=%g, t_primary=%g, n_total=%g, t_close=%g',
               r_mod$n_decision, r_mod$time, r_mod$n, r_mod$time_close))
record('D6', 'adverse expansion outcomes preserve both the efficacy decision and frozen factors',
       r_mod$reject && r_mod$y == 3 &&
         r_mod$logE == attr(r_mod, 'trace')[[1]]$logE[1, 1] &&
         r_mod$logEf == attr(r_mod, 'trace')[[1]]$logEf[1, 1],
       'decision and E/Ef frozen despite three further failures', '')

# D7: actual recruitment closure is distinct from the original efficacy decision.
closed_ok <- TRUE
if(length(tr) > 1L) for(a in 2:length(tr)){
  closed <- matrix(r$time_close <= times[a - 1] + 1e-9, R_P, ncol(n_at(tr, a)))
  closed_ok <- closed_ok && all(n_at(tr, a)[closed] == n_at(tr, a - 1)[closed])
}
record('D7', 'a physically closed cohort enrolls no further patients', closed_ok,
       'n constant after time_close', '')
record('D7', 'primary futility does not trigger post-rejection expansion',
       all(r$n_expansion[r$stopped] == 0), 'zero expansion after futility', '')
record('D7', 'scheduled closures are recorded separately from futility',
       all(!r$stopped[r$decision_reason == 'scheduled_close']) &&
         all(r$closure_reason[r$closed_scheduled] == 'scheduled_close'),
       'administrative reason retained', '')

# D8: expansion is actual additional enrollment after the first rejection.
# Small-run outcome fractions are diagnostics, not fixed claims about operating characteristics.
for(m in models_P){
  x <- runs[[m]]
  ix <- match(x$basket, d$layout$basket)
  record('D8', sprintf('%s: actual expansion follows efficacy and accounts for total recruitment', m),
         all(x$expanded == (x$n_expansion > 0)) && all(!x$expanded | x$reject) &&
           all(x$n == x$n_decision + x$n_expansion) &&
           all(x$n_expansion <= d$expansion$additional_n[ix]),
         'expanded iff positive post-rejection n; exact count identity; quota respected', '')
  record('D8', sprintf('%s: primary futility rate in null / active cohorts', m), NA,
         'descriptive', f(c(mean(x$stopped[x$null]), mean(x$stopped[!x$null]))))
  record('D8', sprintf('%s: actual post-rejection expansion rate in null / active cohorts', m), NA,
         'descriptive', f(c(mean(x$expanded[x$null]), mean(x$expanded[!x$null]))))
  record('D8', sprintf('%s: mean primary / expansion / total sample size', m), NA,
         'separate recruitment phases', f(c(mean(x$n_decision), mean(x$n_expansion), mean(x$n))))
}


################################################################################
cat('\nD9: one test per cohort, type I error <= alpha (exact)\n')
################################################################################
# (a) Exact operating characteristics of one cohort without borrowing (dynamic programme;
# coherent no-borrowing Bayes updates telescope; expansion is disabled): analyses after every patient (look_every = 1 at rate <= 1).
start_priors <- function(model){
  eng <- make_engine(model, grid_layout(1, 1), p0)
  lp <- matrix(eng$posterior(matrix(0L, 1, 1), matrix(0L, 1, 1))$logpost[1, 1, ], 1)
  fs <- futility_side(eng$grid, p1)
  return(list(grid = eng$grid, w0 = restrict(lp, eng$grid), fut = fs, w0f = restrict_below(lp, fs)))
}
dp <- function(p, looks, reject_fun, fut_fun = NULL){
  # Exact probabilities of rejection, futility stop and still open, and E[n], for rules that
  # depend on (n, y) only.
  prob <- 1
  n <- 0
  rej <- 0
  fut_p <- 0
  EN <- 0
  for(nk in looks){
    b <- nk - n
    st <- dbinom(0:b, b, p)
    new <- numeric(length(prob) + b)
    for(j in 0:b){
      new[j + seq_along(prob)] <- new[j + seq_along(prob)] + prob * st[j + 1]
    }
    prob <- new
    n <- nk
    y <- seq_along(prob) - 1
    h <- reject_fun(y, n)
    rej <- rej + sum(prob[h])
    EN <- EN + n * sum(prob[h])
    prob[h] <- 0
    if(!is.null(fut_fun)){
      h <- fut_fun(y, n)
      fut_p <- fut_p + sum(prob[h])
      EN <- EN + n * sum(prob[h])
      prob[h] <- 0
    }
  }
  return(c(reject = rej, futility = fut_p, open = sum(prob), EN = EN + n * sum(prob)))
}
sp <- start_priors('no borrowing')
eff <- function(y, n){mixture_logE(sp$w0, sp$grid, y, n) >= log(1 / alpha)}
fut <- function(y, n){mixture_logE(sp$w0f, sp$fut, y, n) >= log(1 / beta)}
oc <- list()
for(p in c(p0, 0.2, p1)){
  oc[[length(oc) + 1]] <- data.frame(design = 'e-value, n_max = 30, no futility (eBBB rule)', p = p,
                                     t(dp(p, 1:n_max, eff)))
  oc[[length(oc) + 1]] <- data.frame(design = 'e-value, n_max = 30, e-value futility', p = p,
                                     t(dp(p, 1:n_max, eff, fut)))
  oc[[length(oc) + 1]] <- data.frame(design = 'e-value, open-ended (n_cap = 150), e-value futility', p = p,
                                     t(dp(p, 1:n_cap, eff, fut)))
  so <- simon_oc(simon$n1, simon$r1, simon$n, simon$r, p)
  oc[[length(oc) + 1]] <- data.frame(design = sprintf('Simon %s (%d/%d, %d/%d)', simon_type, simon$r1, simon$n1, simon$r, simon$n),
                                     p = p, reject = so$reject, futility = so$pet, open = 0, EN = so$EN)
  cb <- binomial_critical(n_fixed, p0, alpha)
  oc[[length(oc) + 1]] <- data.frame(design = sprintf('exact binomial test, n = %d (reject from %d)', n_fixed, cb), p = p,
                                     reject = pbinom(cb - 1, n_fixed, p, lower.tail = FALSE), futility = 0, open = 0, EN = n_fixed)
}
oc <- do.call(rbind, oc)
write.csv(oc, file.path(out_dir, 'platform_exact_oc.csv'), row.names = FALSE)
print(oc, digits = 3, row.names = FALSE)
t1 <- oc[abs(oc$p - p0) < 1e-12, ]
record('D9', 'exact type I error <= alpha for every design (no borrowing, analyses after every patient)',
       all(t1$reject <= alpha), '<= 0.05', paste(sprintf('%s %.4f', t1$design, t1$reject), collapse = '; '))
record('D9', 'futility stopping lowers the type I error of the e-value (optional stopping)',
       t1$reject[2] <= t1$reject[1], 'with <= without', f(t1$reject[2:1], 4))
pw <- oc[abs(oc$p - p1) < 1e-12, ]
record('D9', 'P(futility stop | p1) <= beta for the e-value futility rule', all(pw$futility[2:3] <= beta),
       '<= 0.2', f(pw$futility[2:3]))
record('D9', 'exact power at p1 (fixed with futility; fixed without; open; Simon; binomial)', NA, 'info',
       f(pw$reject[c(2, 1, 3, 4, 5)]))

# (b) An added arm next to extreme neighbours: exact enumeration through simulate_trials.
# Therapy column with two cancer types. The neighbour (T2) opens at 0 and responds always or
# never; the null cohort (T1) is the added arm: it opens at t = 4, analyses after every
# patient, e-value futility, n_max = 10 (2^10 = 1024 outcome sequences; 8 for the two-way
# model). framework.tex places no restriction on the other cohorts.
lay21 <- grid_layout(2, 1)
models_E <- c('no borrowing', 'power, column', 'EX/NEX', 'EXNEX', 'similarity', if(!quick) 'two-way EX/NEX')
for(m in models_E){
  nm <- if(m == 'two-way EX/NEX') 8 else 10
  seqs <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), nm)))
  wt <- apply(seqs, 1, function(s){prod(ifelse(s, p0, 1 - p0))})
  d21 <- list(layout = lay21, n_max = nm, rate = c(1, 1), entry = c(4, 0), look_every = 1, alpha = alpha,
              futility = 'evalue', p1 = p1, beta = beta)
  for(other in c('responds always', 'never responds')){
    X <- array(FALSE, c(nrow(seqs), 2, nm))
    X[, 1, ] <- seqs
    X[, 2, ] <- other == 'responds always'
    eng <- make_engine(m, lay21, c(p0, if(other == 'responds always') 0.99 else 0.01))
    res <- simulate_trials(c(p0, 0.5), d21, eng, nrow(seqs), X = X, fit_seed = 41)
    rej <- res$reject[res$basket == 'T1-B1']
    record('D9', sprintf('added null arm (opens at t = 4), neighbour %s: %s', other, m), sum(wt * rej) <= alpha,
           '<= 0.05 (exact)', f(sum(wt * rej), 4))
  }
}


################################################################################
cat('\nS: Simon two-stage comparator\n')
################################################################################
record('S', 'optimal design for p0 = 0.1, p1 = 0.3, alpha = 0.05, beta = 0.2 (Simon 1989: 1/10, 5/29, EN0 15.0)',
       simon$r1 == 1 && simon$n1 == 10 && simon$r == 5 && simon$n == 29 && abs(simon$EN0 - 15.0) < 0.05,
       '1/10, 5/29', sprintf('%d/%d, %d/%d, EN0 %.2f', simon$r1, simon$n1, simon$r, simon$n, simon$EN0))
# Classical Simon OC is checked without administrative closures or expansion.
# Calendar behavior is checked separately in test_calendar_platform/test_simon.
d_un <- complete_design(make_design(Recruitment$unbalanced, 'frequentist: Simon two-stage', 'fixed'))
d_un$events <- NULL
d_un$close_time <- Inf
d_un$expansion$enabled <- FALSE
d_un <- complete_design(d_un)
p_un <- Scenario[['mixed active and null']][!is.na(Recruitment$unbalanced$rate)]
rs <- simulate_simon(p_un, d_un, 20000, simon, p0, seed = 5)
for(p in unique(p_un)){
  x <- rs[abs(rs$p_true - p) < 1e-12, ]
  ex <- simon_oc(simon$n1, simon$r1, simon$n, simon$r, p)
  z <- (mean(x$reject) - ex$reject) / sqrt(ex$reject * (1 - ex$reject) / nrow(x))
  record('S', sprintf('simulated rejection rate = exact at p = %g', p), abs(z) < 4, '|z| < 4',
         sprintf('%.4f vs %.4f (z = %.1f)', mean(x$reject), ex$reject, z))
}
record('S', 'Simon decides only at n1 or n patients of the cohort', all(rs$n %in% c(simon$n1, simon$n)),
       'n in {n1, n}', paste(sort(unique(rs$n)), collapse = ', '))
rate_s <- d_un$rate[match(rs$basket, d_un$layout$basket)]
t_first <- ceiling((rs$entry + simon$n1 / rate_s) / look_every - 1e-9) * look_every
t_exp <- ifelse(rs$stopped, t_first, t_first + (simon$n - simon$n1) / rate_s)
record('S', 'the decision is at the first analysis when the cohort has enough patients (look_every = 1)',
       all(abs(rs$time - ceiling(t_exp / look_every - 1e-9) * look_every) < 1e-9), 'equal', '')
same_patients <- simulate_comparator(p_un, d_un, 'frequentist: binomial test', 50, simon$n, p0, alpha, seed = 5)
rs50 <- simulate_simon(p_un, d_un, 50, simon, p0, seed = 5)
record('S', 'Simon sees the same patients as the other methods (same seed: responses among the first n)',
       all(rs50$y[!rs50$stopped] == same_patients$y[!rs50$stopped]), 'equal', '')

write.csv(checks, file.path(out_dir, 'platform_definition_checks.csv'), row.names = FALSE)
tab <- table(factor(checks$status, c('PASS', 'FAIL', 'INFO')))
cat(sprintf('\n%d PASS, %d FAIL, %d INFO\n', tab[['PASS']], tab[['FAIL']], tab[['INFO']]))
if(tab[['FAIL']] > 0) quit(status = 1)
