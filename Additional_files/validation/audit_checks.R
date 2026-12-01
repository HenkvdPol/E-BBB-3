################################################################################
# Audit checks (2026-12-01): hand-computable examples, exact checks, extreme cases
################################################################################

# Run from the repository folder:
#   Rscript Additional_files/validation/audit_checks.R                 all checks (about 10 min)
#   Rscript Additional_files/validation/audit_checks.R --quick         without the slow ones (about 3 min)
#   Rscript Additional_files/validation/audit_checks.R results.Rdata   also compare with a completed run
# Report: Additional_files/docs/audit-2026-12-01.md.
# Results: Additional_files/validation/results/audit_checks.csv.
#
# Sections:
#   A. e-values that can be computed by hand (closed forms) against the code
#   B. comparators by hand
#   C. exact operating characteristics (dynamic programme) for priors that telescope
#   D. validity with extreme borrowing: exact enumeration through simulate_trials
#   E. negative controls: broken methods that the same checks must catch
#   F. extreme data: rates 1 and 0, a single basket, a heterogeneous column
#   G. the Bayesian EXNEX comparator outside the global null (no guarantee)
#   H. (optional) a completed run against the exact values of C
# Every line is PASS, FAIL or INFO. INFO lines show behaviour that is expected but
# not guaranteed. The exit status is 1 if anything FAILs.

args <- commandArgs(TRUE)
quick <- '--quick' %in% args
run_file <- setdiff(args, '--quick')
source('setting.R')
source('additional_functions.R')
source('Additional_files/validation/open_ended_functions.R')
library(Matrix)

out <- data.frame(section = character(), check = character(), expected = character(), value = character(),
                  status = character())
record <- function(section, check, ok, expected, value){
  status <- if(is.na(ok)) 'INFO' else if(isTRUE(ok)) 'PASS' else 'FAIL'
  out[nrow(out) + 1, ] <<- list(section, check, expected, value, status)
  cat(sprintf('  %-4s %s  [expected %s; got %s]\n', status, check, expected, value))
}
f <- function(x, d = 4){
  return(paste(signif(x, d), collapse = ', '))
}
grid <- theta_grid(p0)
fut <- futility_side(grid, p1)

# Starting priors of an engine for one basket on an empty platform
start_priors <- function(model, p_true = p0){
  eng <- make_engine(model, grid_layout(1, 1), p_true)
  lp <- matrix(eng$posterior(matrix(0L, 1, 1), matrix(0L, 1, 1))$logpost[1, 1, ], 1)
  fs <- futility_side(eng$grid, p1)
  return(list(grid = eng$grid, w0 = restrict(lp, eng$grid), fut = fs, w0f = restrict_below(lp, fs)))
}
# Cumulative patients at the analyses of simulate_trials (planned_n with look_every)
schedule <- function(rate, n_end){
  t <- seq(look_every, n_end / rate + look_every, by = look_every)
  n <- pmin(n_end, floor(rate * t + 1e-9))
  return(unique(n[n > 0]))
}
# Exact dynamic programme over (n, y) for decision rules that depend on (n, y) only
dp <- function(p, looks, reject_fun, fut_fun = NULL){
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
sp_nb <- start_priors('no borrowing')
eff_nb <- function(y, n){mixture_logE(sp_nb$w0, sp_nb$grid, y, n) >= log(1 / alpha)}
fut_nb <- function(y, n){mixture_logE(sp_nb$w0f, sp_nb$fut, y, n) >= log(1 / beta)}


################################################################################
cat('\nA. E-values by hand (no borrowing starts from a uniform prior on (p0, 1])\n')
################################################################################
# Closed forms with the uniform prior: E(y, n) = int_p0^1 (p/p0)^y ((1-p)/(1-p0))^(n-y) dp / (1-p0)
E_unif <- function(y, n){
  return(beta(y + 1, n - y + 1) * pbeta(p0, y + 1, n - y + 1, lower.tail = FALSE) /
           (p0^y * (1 - p0)^(n - y) * (1 - p0)))
}
Ef_unif <- function(y, n){
  return(beta(y + 1, n - y + 1) * pbeta(p1, y + 1, n - y + 1) / (p1^y * (1 - p1)^(n - y) * p1))
}
code_E <- function(y, n){exp(log_factor(sp_nb$w0[rep(1, length(y)), , drop = FALSE], y, n, sp_nb$grid))}
code_Ef <- function(y, n){exp(log_factor(sp_nb$w0f[rep(1, length(y)), , drop = FALSE], y, n, sp_nb$fut))}
hand <- list(list(1, 1, 5.5, 'first patient responds: (1 - 0.1^2) / (2 * 0.1 * 0.9) = 5.5'),
             list(0, 1, 0.5, 'first patient does not respond: 0.9 / 2 / 0.9 = 0.5'),
             list(0, 5, 1 / 6, 'no response in 5: 1 / (n + 1) = 1/6'),
             list(2, 5, 2.5, '2 of 5 respond'),
             list(3, 5, 22.83333, '3 of 5 respond: above 20, reject'),
             list(5, 5, 18518.5, '5 of 5: (1 - 0.1^6) / (6 * 0.1^5 * 0.9)'),
             list(9, 30, 22.8815, '9 of 30 respond: just above 20'))
for(h in hand){
  e <- code_E(h[[1]], h[[2]])
  record('A', sprintf('E(%d of %d) = %s (%s)', h[[1]], h[[2]], signif(h[[3]], 6), h[[4]]),
         abs(e / h[[3]] - 1) < 1e-3 && abs(E_unif(h[[1]], h[[2]]) / h[[3]] - 1) < 1e-5,
         paste(signif(h[[3]], 6), '(within 0.1%; grid prior)'), f(e, 7))
}
for(h in list(list(0, 5, (1 - 0.7^6) / (6 * 0.7^5 * 0.3), '0 of 5: below 5, continue'),
              list(0, 10, (1 - 0.7^11) / (11 * 0.7^10 * 0.3), '0 of 10: above 5, stop for futility'),
              list(5, 5, 1 / 6, '5 of 5: 1 / (n + 1)'))){
  e <- code_Ef(h[[1]], h[[2]])
  record('A', sprintf('futility E^f(%d of %d) = %s (%s)', h[[1]], h[[2]], signif(h[[3]], 5), h[[4]]),
         abs(e / h[[3]] - 1) < 2e-3, paste(signif(h[[3]], 5), '(within 0.2%)'), f(e, 6))
}
bound_closed <- sapply(seq(5, 30, 5), function(n){min(which(E_unif(0:n, n) >= 20)) - 1})
bound_code <- sapply(seq(5, 30, 5), function(n){min(which(code_E(0:n, rep(n, n + 1)) >= 20)) - 1})
record('A', 'rejection boundary at n = 5, 10, ..., 30 (fewest responses with E >= 20)',
       identical(bound_closed, bound_code) && identical(bound_code, c(3, 5, 6, 7, 8, 9)), '3, 5, 6, 7, 8, 9',
       paste(bound_code, collapse = ', '))
record('A', 'oracle point mass at p1 = 0.3: a response multiplies E by 3, a non-response by 7/9',
       isTRUE(all.equal(exp(log_factor(matrix(1, 2, 1), c(1, 0), c(1, 1), list(l1 = log(3), l0 = log(7 / 9)))), c(3, 7 / 9))),
       '3, 0.7778', f(exp(log_factor(matrix(1, 2, 1), c(1, 0), c(1, 1), list(l1 = log(3), l0 = log(7 / 9))))))
record('A', 'oracle: 3 responses in a row give E = 27 (reject); 3 of 5 in one block give 27 (7/9)^2 = 16.3 (not yet)',
       isTRUE(all.equal(exp(log_factor(matrix(1, 2, 1), c(3, 3), c(3, 5), list(l1 = log(3), l0 = log(7 / 9)))), c(27, 27 * 49 / 81))),
       '27, 16.33', f(exp(log_factor(matrix(1, 2, 1), c(3, 3), c(3, 5), list(l1 = log(3), l0 = log(7 / 9))))))
# Telescoping: the simulator's product of block factors equals the single mixture E(n, y)
set.seed(4)
d1 <- list(layout = grid_layout(1, 1), n_max = 60, rate = 1, entry = 0, look_every = 5, alpha = 1e-9, futility = 'none')
tel <- simulate_trials(0.2, d1, make_engine('no borrowing', grid_layout(1, 1), 0.2), 200, seed = 9)
diff_tel <- max(abs(tel$logE - mixture_logE(sp_nb$w0, sp_nb$grid, tel$y, tel$n)))
# Not exact: beta_cells puts the Beta tail mass beyond the grid into the end cells, so the
# prior of the next block is not exactly the Bayes update of the previous one. This changes
# the bet slightly (each prior is still valid); exact telescoping holds for engine_none.
record('A', 'telescoping: product of 12 block factors = one mixture likelihood ratio (no borrowing, 200 paths)',
       diff_tel < 1e-3, '< 1e-3 on the log scale (end-cell tail mass)', f(diff_tel, 2))


################################################################################
cat('\nB. Comparators by hand (one analysis at n = 30)\n')
################################################################################
record('B', 'binomial test: P(Y >= 7 | 30, 0.1) <= 0.05 < P(Y >= 6 | 30, 0.1), so reject from 7 of 30',
       binomial_critical(30, p0, alpha) == 7, '7 (sizes 0.0258 and 0.0732)',
       sprintf('%d (sizes %.4f and %.4f)', binomial_critical(30, p0, alpha), pbinom(6, 30, p0, lower.tail = FALSE),
               pbinom(5, 30, p0, lower.tail = FALSE)))
record('B', 'binomial test power at p1: P(Y >= 7 | 30, 0.3)', abs(pbinom(6, 30, p1, lower.tail = FALSE) - 0.8405) < 1e-4,
       '0.8405', f(pbinom(6, 30, p1, lower.tail = FALSE)))
g <- calibrate_beta(30, p0, alpha)
record('B', 'Bayesian no borrowing: gamma = P(p > 0.1 | 6 of 30, Beta(1, 1)); rejects from 7 of 30 exactly',
       abs(g - pbeta(p0, 7, 25, lower.tail = FALSE)) < 1e-15 && pbeta(p0, 8, 24, lower.tail = FALSE) > g,
       '0.969437 (= the binomial test)', f(g, 7))


################################################################################
cat('\nC. Exact operating characteristics (dynamic programme; priors that telescope)\n')
################################################################################
ex <- NULL
for(m in c('no borrowing', 'oracle')){
  for(rate in c(1, 0.5, 0.25)){
    for(p in c(0.05, 0.1, 0.2, 0.3, 0.45, 0.6)){
      sp <- if(m == 'oracle') start_priors('oracle', p) else sp_nb
      ef <- function(y, n){mixture_logE(sp$w0, sp$grid, y, n) >= log(1 / alpha)}
      ff <- function(y, n){mixture_logE(sp$w0f, sp$fut, y, n) >= log(1 / beta)}
      o <- dp(p, schedule(rate, n_cap), ef, ff)
      x <- dp(p, schedule(rate, n_max), ef)
      ex <- rbind(ex, data.frame(engine = m, rate = rate, p = p, open_reject = o[['reject']], open_futility = o[['futility']],
                                 open_at_cap = o[['open']], open_EN = o[['EN']], fixed_reject = x[['reject']], fixed_EN = x[['EN']]))
    }
  }
}
dir.create('Additional_files/validation/results', showWarnings = FALSE)
write.csv(ex, 'Additional_files/validation/results/audit_exact.csv', row.names = FALSE)
nul <- ex[ex$p <= p0, ]
act <- ex[ex$p >= p1, ]
record('C', 'per-basket type I <= alpha (no borrowing, oracle; every rate; open and fixed design)',
       max(nul$open_reject, nul$fixed_reject) <= alpha, '<= 0.05', f(max(nul$open_reject, nul$fixed_reject)))
record('C', 'P(futility stop) <= beta for p >= p1 (open design)', max(act$open_futility) <= beta, '<= 0.20',
       f(max(act$open_futility)))
nb <- ex[ex$engine == 'no borrowing' & ex$p == p0, ]
record('C', 'no borrowing at p0, open design: type I for rates 1, 0.5, 0.25 (smaller blocks: more looks)', NA,
       'below 0.05', f(nb$open_reject))
record('C', 'no borrowing at p0, fixed design (n_max = 30): type I for rates 1, 0.5, 0.25', NA, 'below 0.05',
       f(nb$fixed_reject))
pw <- ex[ex$engine == 'no borrowing' & ex$p == p1, ]
record('C', 'no borrowing at p1: power open design | fixed design (rates 1, 0.5, 0.25)', NA,
       'open >= 1 - beta - P(open at cap)', paste(f(pw$open_reject, 3), '|', f(pw$fixed_reject, 3)))
# FWER by hand: independent baskets (no borrowing, oracle) in the global null: 1 - prod(1 - a_k)
a_of <- function(m, rate){ex$open_reject[ex$engine == m & ex$rate == rate & ex$p == p0]}
rates_unb <- Recruitment$unbalanced$rate[!is.na(Recruitment$unbalanced$rate)]
fwer <- c(no_bal = 1 - (1 - a_of('no borrowing', 1))^12,
          no_unb = 1 - prod(1 - sapply(rates_unb, function(r){a_of('no borrowing', r)})),
          or_bal = 1 - (1 - a_of('oracle', 1))^12,
          or_unb = 1 - prod(1 - sapply(rates_unb, function(r){a_of('oracle', r)})))
record('C', 'FWER in the global null by hand, 1 - prod(1 - a_k): no borrowing balanced, unbalanced; oracle balanced, unbalanced',
       NA, 'deck (R = 2000): 16.2%, 19.9%, 23.1%, 21.7%', paste0(round(100 * fwer, 1), '%', collapse = ', '))


################################################################################
cat('\nD. Validity with extreme borrowing: exact enumeration through simulate_trials\n')
################################################################################
# Two baskets in one biomarker column (rows T1, T2). Basket T1-B1 is null (p0); every one of
# its 6^6 = 46656 block sequences (blocks of 5, n_max = 30) is a trial, weighted by its
# probability. The neighbour T2-B1 responds always or never: the null hypothesis of
# framework.tex places no restriction on the other baskets.
sequences <- function(k, b){as.matrix(expand.grid(rep(list(0:b), k)))}
fill <- function(Yb, b){
  X <- array(FALSE, c(nrow(Yb), ncol(Yb) * b))
  for(j in seq_len(ncol(Yb))){
    for(i in seq_len(b)){
      X[, (j - 1) * b + i] <- Yb[, j] >= i
    }
  }
  return(X)
}
lay21 <- grid_layout(2, 1)
d21 <- list(layout = lay21, n_max = 30, rate = 1, entry = 0, look_every = 5, alpha = alpha, futility = 'none')
Yb <- sequences(6, 5)
wt <- apply(Yb, 1, function(y){prod(dbinom(y, 5, p0))})
models_D <- c('no borrowing', 'power, equal', 'power, column', 'EX/NEX', 'similarity', 'two-way EX/NEX')
if(quick){
  models_D <- setdiff(models_D, 'two-way EX/NEX')
}
plug_in <- list(name = 'plug-in', grid = grid, posterior = function(Y, N, need = NULL, seed = NULL){
  # Adversarial but predictable bet: all mass on the grid cell nearest to the basket's own
  # estimate (y + 1) / (n + 2), or on the cell nearest to 0.5 when that estimate is <= p0.
  lp <- array(-Inf, c(nrow(Y), ncol(Y), length(grid$p)))
  for(k in seq_len(ncol(Y))){
    est <- (Y[, k] + 1) / (N[, k] + 2)
    est[est <= p0] <- 0.5
    cell <- vapply(est, function(e){which.min(abs(grid$p - e) + 1e6 * !grid$above)}, 1L)
    lp[cbind(seq_len(nrow(Y)), k, cell)] <- 0
  }
  return(list(logpost = lp, pex = matrix(NA_real_, nrow(Y), ncol(Y))))
})
ref_rej <- list()
for(other in c('all respond', 'none respond')){
  X <- array(FALSE, c(nrow(Yb), 2, 30))
  X[, 1, ] <- fill(Yb, 5)
  X[, 2, ] <- other == 'all respond'
  for(m in c(models_D, 'plug-in')){
    eng <- if(m == 'plug-in') plug_in else make_engine(m, lay21, c(p0, if(other == 'all respond') 1 else 0))
    r <- simulate_trials(c(p0, 0.5), d21, eng, nrow(Yb), X = X, fit_seed = 99)
    rej <- r$reject[r$basket == 'T1-B1']
    ref_rej[[paste(other, m)]] <- rej
    record('D', sprintf('null basket, neighbour %s: %s', other, m), sum(wt * rej) <= alpha, '<= 0.05 (exact)',
           f(sum(wt * rej)))
  }
}
record('D', 'enumeration through the simulator = dynamic programme (no borrowing, n_max = 30, blocks of 5)',
       abs(sum(wt * ref_rej[['all respond no borrowing']]) - dp(p0, seq(5, 30, 5), eff_nb)[['reject']]) < 1e-12,
       'equal', paste(f(sum(wt * ref_rej[['all respond no borrowing']]), 6), 'and', f(dp(p0, seq(5, 30, 5), eff_nb)[['reject']], 6)))
if('two-way EX/NEX' %in% models_D){
  record('D', 'two-way: identical type I for both neighbours because the integer rejection boundary is the same', NA,
         'same rejections',
         as.character(identical(ref_rej[['all respond two-way EX/NEX']], ref_rej[['none respond two-way EX/NEX']])))
}


################################################################################
cat('\nE. Negative controls: methods that break a condition must fail the same check\n')
################################################################################
# E1. Hindsight bet: the prior is chosen after seeing the block (point mass at the block MLE).
mle_factor <- function(y, b){ifelse(y / b > p0, (y / b / p0)^y * ((1 - y / b) / (1 - p0))^(b - y), 1)}
logE_h <- t(apply(log(matrix(mle_factor(Yb, 5), nrow(Yb))), 1, cumsum))
t1 <- sum(wt * (apply(logE_h, 1, max) >= log(1 / alpha)))
record('E', 'hindsight bet (prior chosen after its block) must exceed alpha: exact type I', t1 > alpha, '> 0.05',
       f(t1))
# E1b. Mild leak: the restricted posterior INCLUDING the block. Inflates, but stays below alpha here.
cum <- t(apply(Yb, 1, cumsum))
logE_l <- matrix(0, nrow(Yb), 6)
for(k in 1:6){
  u <- unique(cum[, k])
  W <- restrict(beta_cells(grid, 1 + u, 1 + 5 * k - u), grid)
  logE_l[, k] <- (if(k == 1) 0 else logE_l[, k - 1]) +
    log_factor(W[match(cum[, k], u), , drop = FALSE], Yb[, k], rep(5, nrow(Yb)), grid)
}
record('E', 'mild leak (posterior including its own block): inflated against the frozen prior, yet below alpha', NA,
       sprintf('> %.4f (frozen)', dp(p0, seq(5, 30, 5), eff_nb)[['reject']]), f(sum(wt * (apply(logE_l, 1, max) >= log(1 / alpha)))))
# E2. Prior not restricted to (p0, 1]: invalid for null rates below p0 (efficacy only, 150 patients).
lp0 <- beta_cells(grid, 1, 1)
w_all <- exp(lp0 - max(lp0))
w_all <- w_all / sum(w_all)
side_all <- list(l1 = log(grid$p / p0), l0 = log((1 - grid$p) / (1 - p0)))
eff_all <- function(y, n){mixture_logE(w_all, side_all, y, n) >= log(1 / alpha)}
for(p in c(0.02, 0.05)){
  bad <- dp(p, seq(5, 150, 5), eff_all)[['reject']]
  good <- dp(p, seq(5, 150, 5), eff_nb)[['reject']]
  record('E', sprintf('UNRESTRICTED prior, true p = %.2f (a null rate), up to 150 patients: type I must exceed alpha', p),
         bad > alpha, sprintf('> 0.05 (restricted prior: %s)', f(good, 3)), f(bad))
}
record('E', 'unrestricted prior at exactly p = p0 stays valid (a martingale there); the failure is below p0', NA,
       '<= 0.05', f(dp(p0, seq(5, 150, 5), eff_all)[['reject']]))
# E3. Posterior-probability rule at every analysis (no calibration for repeated looks).
post_rule <- function(y, n){pbeta(p0, 1 + y, 1 + n - y, lower.tail = FALSE) > 0.95}
for(lk in list(list(seq(5, 30, 5), 'n_max = 30'), list(seq(5, 150, 5), 'up to 150'))){
  record('E', sprintf('posterior rule P(p > p0 | data) > 0.95 at every analysis, %s: type I must exceed alpha', lk[[2]]),
         dp(p0, lk[[1]], post_rule)[['reject']] > alpha,
         sprintf('> 0.05 (e-value: %s)', f(dp(p0, lk[[1]], eff_nb)[['reject']], 3)), f(dp(p0, lk[[1]], post_rule)[['reject']]))
}


################################################################################
cat('\nF. Extreme data\n')
################################################################################
models_F <- Models[comparator_type(Models) == 'e-value']
if(quick){
  models_F <- setdiff(models_F, 'two-way EX/NEX')
}
for(p in c(1, 0)){
  for(m in models_F){
    d <- make_design(Recruitment$balanced, m, 'open')
    r <- simulate_trials(rep(p, 12), d, make_engine(m, d$layout, rep(p, 12)), 1, seed = 1)
    if(p == 1){
      record('F', sprintf('every patient responds, %s: all 12 baskets rejected at the first analysis (n = 5)', m),
             all(r$reject) && all(r$n == 5), '12 rejected at n = 5', sprintf('%d rejected, n = %s', sum(r$reject), f(range(r$n))))
    }else{
      record('F', sprintf('no patient responds, %s: none rejected, all stopped for futility', m),
             !any(r$reject) && all(r$stopped), '0 rejected, 12 futility',
             sprintf('%d rejected, %d futility at n = %s', sum(r$reject), sum(r$stopped), f(range(r$n))))
    }
  }
}
lay11 <- grid_layout(1, 1)
d11 <- list(layout = lay11, n_max = 30, rate = 1, entry = 0, look_every = 5, alpha = alpha, futility = 'none')
ref <- simulate_trials(0.2, d11, make_engine('no borrowing', lay11, 0.2), 300, seed = 5)
for(m in c('power, equal', 'power, column', 'EX/NEX', 'similarity')){
  r <- simulate_trials(0.2, d11, make_engine(m, lay11, 0.2), 300, seed = 5)
  record('F', sprintf('single basket (no neighbours): %s = no borrowing', m), max(abs(r$logE - ref$logE)) < 1e-12,
         'identical e-values', sprintf('largest difference %s', f(max(abs(r$logE - ref$logE)), 2)))
}
if(!quick){
  r <- simulate_trials(0.2, d11, make_engine('two-way EX/NEX', lay11, 0.2), 300, seed = 5)
  record('F', 'single basket: two-way EX/NEX differs from no borrowing (its starting prior is logit-normal, not uniform)',
         NA, 'different bet', sprintf('largest |log E difference| %s; decisions differ in %d of 300', f(max(abs(r$logE - ref$logE)), 3),
                                      sum(r$reject != ref$reject)))
}
# Heterogeneous column, open design: an active basket (p1) and three neighbours that respond
# 90% of the time. A prior that keeps pooling bets near 0.75, where log E drifts down for p1.
lay41 <- grid_layout(4, 1)
d41 <- list(layout = lay41, n_max = Inf, n_cap = n_cap, rate = 1, entry = 0, look_every = 5, alpha = alpha,
            futility = 'evalue', p1 = p1, beta = beta)
Rh <- if(quick) 100 else 300
set.seed(11)
X <- array(FALSE, c(Rh, 4, n_cap))
X[, 1, ] <- runif(Rh * n_cap) < p1
for(k in 2:4){
  X[, k, ] <- rep(rep(c(rep(TRUE, 9), FALSE), length.out = n_cap), each = Rh)
}
drift <- function(q){p1 * log(q / p0) + (1 - p1) * log((1 - q) / (1 - p0))}
record('F', 'drift of log E per patient at true p = p1 for a bet q = 0.3, 0.6, 0.75', NA, 'positive only near p1',
       f(drift(c(0.3, 0.6, 0.75)), 3))
for(m in c('no borrowing', 'power, equal', 'power, column', 'EX/NEX', 'similarity', if(!quick) 'two-way EX/NEX')){
  r <- simulate_trials(c(p1, 0.9, 0.9, 0.9), d41, make_engine(m, lay41, c(p1, 0.9, 0.9, 0.9)), Rh, X = X, fit_seed = 3)
  b <- r[r$basket == 'T1-B1', ]
  record('F', sprintf('active basket among 90%% neighbours (open design, %d trials): %s', Rh, m), NA,
         'open at cap only for priors that keep pooling',
         sprintf('reject %.3f, futility %.3f, open at %d %.3f, E[N] %.1f', mean(b$reject), mean(b$stopped), n_cap, mean(b$open), mean(b$n)))
}


################################################################################
cat('\nG. The Bayesian EXNEX comparator outside the global null (no guarantee there)\n')
################################################################################
if(!quick){
  dg <- make_design(Recruitment$balanced, 'Bayesian: EXNEX', 'fixed')
  cmp <- make_comparator('Bayesian: EXNEX', dg$layout, 2026)
  Rg <- 4000
  for(pa in c(p0, p1, 0.5)){
    pt <- c(p0, rep(pa, 11))
    r <- simulate_comparator(pt, dg, 'Bayesian: EXNEX', Rg, n_fixed, p0, alpha, seed = 7, threshold = cmp$threshold,
                             post = cmp$post)
    t1 <- mean(r$reject[r$basket == 'T1-B1'])
    record('G', sprintf('EXNEX (gamma %.4f): null basket among 11 baskets at p = %.2f, %d trials', cmp$threshold, pa, Rg),
           NA, if(pa == p0) 'about 0.05 (calibrated here)' else 'may exceed 0.05',
           sprintf('%.4f (SE %.4f)', t1, sqrt(t1 * (1 - t1) / Rg)))
  }
}


################################################################################
# H. A completed run against the exact values of C (optional)
################################################################################
if(length(run_file)){
  cat('\nH. Completed run against the exact values\n')
  e <- new.env()
  load(run_file[1], envir = e)
  d <- e$Results
  d$rate <- mapply(function(rec, r, c){Recruitment[[rec]]$rate[(r - 1) * L + c]}, as.character(d$recruitment), d$row, d$col)
  d$pr <- round(d$p_true, 4)
  horizon <- d$horizon[1]
  for(m in c('no borrowing', 'oracle')){
    x <- d[d$engine == m & d$pr %in% ex$p, ]
    a <- aggregate(cbind(sim = x$reject, n = x$n), by = list(rate = x$rate, p = x$pr), mean)
    a$count <- aggregate(x$reject, by = list(rate = x$rate, p = x$pr), length)$x
    col <- if(horizon == 'open') 'open_reject' else 'fixed_reject'
    a$exact <- ex[[col]][ex$engine == m][match(paste(a$rate, a$p), paste(ex$rate, ex$p)[ex$engine == m])]
    z <- (a$sim - a$exact) / sqrt(pmax(a$exact * (1 - a$exact), 1e-12) / a$count)
    record('H', sprintf('%s: simulated rejection rates against exact values (%d rate x p groups)', m, nrow(a)),
           max(abs(z)) < qnorm(1 - 0.0025 / nrow(a)), '|z| below the Bonferroni 0.5% bound',
           sprintf('largest |z| %.2f', max(abs(z))))
  }
}

write.csv(out, 'Additional_files/validation/results/audit_checks.csv', row.names = FALSE)
cat(sprintf('\n%d PASS, %d FAIL, %d INFO\n', sum(out$status == 'PASS'), sum(out$status == 'FAIL'), sum(out$status == 'INFO')))
if(any(out$status == 'FAIL')){
  quit(status = 1)
}
