## Calendar windows, Simon pauses and post-rejection expansion for comparators.
## Run from the repository root:
##   Rscript Additional_files/tests/run_tests.R calendar_comparators
## Base R only; the harness sources additional_functions.R and provides check().

local({
  p0 <- 0.1; p1 <- 0.3; alpha <- 0.05; beta <- 0.2
  simon <- list(n1 = 10L, r1 = 1L, n = 29L, r = 5L)
  lay <- grid_layout(1, 2)
  d <- list(layout = lay, n_max = 30, rate = c(1, 1), entry = c(0.25, 0.25),
            look_every = 5, alpha = alpha, futility = "evalue", p1 = p1, beta = beta)

  ## Exact stage-one pause: a continuing cohort restarts its accrual clock at t=15.
  s <- simulate_simon(c(0, 1), d, 2, simon, p0, seed = 4)
  z <- s[s$col == 1, ]; a <- s[s$col == 2, ]
  check("Simon calendar: first-stage futility uses exactly 10 patients at t=15",
        nrow(z) == 2 && all(z$n == 10 & z$y == 0 & z$stopped & !z$reject & z$time == 15))
  check("Simon calendar: continuing cohort pauses and reaches its final analysis at t=35",
        nrow(a) == 2 && all(a$n == 29 & a$y == 29 & a$reject & a$time == 35 & a$time_close == 35))
  fast <- d; fast$rate <- c(3, 3); fast$entry <- c(0, 0)
  sf <- simulate_simon(c(0, 1), fast, 2, simon, p0, seed = 4)
  check("Simon calendar: high-rate pause cannot recruit stage 2 during stage-1 waiting time",
        all(sf$time[sf$col == 1] == 5) && all(sf$time[sf$col == 2] == 15))

  ## A deadline can truncate either stage, even when every enrolled patient responds.
  shut <- d; shut$close_time <- c(6.25, 32)
  sc <- simulate_simon(c(1, 1), shut, 2, simon, p0, seed = 4)
  check("Simon calendar: incomplete quotas never reject despite all responses",
        all(!sc$reject & !sc$stopped & sc$closed_scheduled) &&
          all(sc$n[sc$col == 1] == 6 & sc$time[sc$col == 1] == 10) &&
          all(sc$n[sc$col == 2] == 27 & sc$time[sc$col == 2] == 35) &&
          all(sc$time_close == rep(c(6.25, 32), each = 2)) &&
          all(sc$decision_reason == "scheduled_close"))
  exact <- d; exact$close_time <- c(34, 34)
  se <- simulate_simon(c(1, 1), exact, 2, simon, p0, seed = 4)
  check("Simon calendar: final-quota arrival exactly at closing time is included",
        all(se$n_decision == 29 & se$reject & se$time == 35 & se$time_close == 34))
  tiny <- d; tiny$close_time <- c(0.5, 0.5)
  sn <- simulate_simon(c(1, 1), tiny, 2, simon, p0, seed = 4)
  check("Simon calendar: closing before the first arrival produces an empty nonrejection",
        all(sn$n == 0 & sn$y == 0 & !sn$reject & !sn$stopped & sn$time == 5) &&
          all(sn$ci_lo == 0 & sn$ci_hi == 1))
  cap <- d; cap$n_max <- 12
  sm <- simulate_simon(c(1, 1), cap, 2, simon, p0, seed = 4)
  check("Simon calendar: a testing cap smaller than the final quota is administrative",
        all(sm$n_decision == 12 & !sm$reject & sm$decision_reason == "sample_cap"))

  ## Expansion changes total resources, not the original test or posterior summaries.
  expanded <- d
  expanded$expansion <- list(enabled = TRUE, additional_n = 4, rate_multiplier = 2, borrow = TRUE)
  sx <- simulate_simon(c(0, 1), expanded, 2, simon, p0, seed = 4)
  frozen <- c("reject", "stopped", "n_decision", "y_decision", "time", "post_mean", "ci_lo", "ci_hi")
  check("Simon expansion: original decisions and descriptive summaries are immutable",
        identical(sx[, frozen], s[, frozen]))
  check("Simon expansion: only the rejected cohort recruits four more patients at double rate",
        all(sx$n_expansion[sx$col == 1] == 0 & !sx$expanded[sx$col == 1]) &&
          all(sx$n[sx$col == 2] == 33 & sx$y[sx$col == 2] == 33 &
                sx$n_expansion[sx$col == 2] == 4 & sx$time_close[sx$col == 2] == 37 &
                sx$closure_reason[sx$col == 2] == "expansion_complete"))
  limited <- expanded; limited$close_time <- c(36.25, 35)
  sl <- simulate_simon(c(1, 1), limited, 2, simon, p0, seed = 4)
  check("Simon expansion: closing window truncates extra recruitment without changing rejection",
        all(sl$reject & sl$expansion_triggered & sl$closed_scheduled) &&
          all(sl$n_expansion[sl$col == 1] == 2 & sl$n[sl$col == 1] == 31) &&
          all(sl$n_expansion[sl$col == 2] == 0 & !sl$expanded[sl$col == 2]) &&
          all(sl$time_close == rep(c(36.25, 35), each = 2)))

  ## Fixed comparators also wait for their own full quota and the next analysis look.
  fq <- simulate_comparator(c(1, 1), expanded, "frequentist: binomial test", 2, 10, p0, alpha, seed = 4)
  check("fixed comparator: quota at 10.25 is assessed at 15, with expansion finishing at 17",
        all(fq$n_decision == 10 & fq$time == 15 & fq$reject & fq$n == 14 & fq$time_close == 17))
  partial <- expanded; partial$close_time <- c(8.25, 10.25)
  fp <- simulate_comparator(c(1, 1), partial, "frequentist: binomial test", 2, 10, p0, alpha, seed = 4)
  check("fixed comparator: incomplete high-response cohort cannot reject; exact-quota cohort can",
        all(fp$n_decision[fp$col == 1] == 8 & !fp$reject[fp$col == 1] & fp$time[fp$col == 1] == 10) &&
          all(fp$n_decision[fp$col == 2] == 10 & fp$reject[fp$col == 2] & fp$time[fp$col == 2] == 15) &&
          all(fp$n_expansion == 0 & fp$closed_scheduled))
  beta_post <- function(Y, N) bayes_summaries(Y, N, p0, "beta")
  bp <- simulate_comparator(c(1, 1), partial, "Bayesian: no borrowing", 2, 10, p0, alpha,
                            seed = 4, threshold = 0.5, post = beta_post)
  check("Bayesian comparator: a high posterior probability does not waive the sample quota",
        all(bp$p_above > 0.5) && all(!bp$reject[bp$col == 1]) && all(bp$reject[bp$col == 2]))

  ## A custom posterior records the exact information set used at each decision.
  staggered <- d; staggered$entry <- c(0, 20); staggered$close_time <- c(5.5, Inf)
  staggered$look_every <- 1
  seen <- list()
  recorder <- function(Y, N) {
    seen[[length(seen) + 1L]] <<- list(y = Y, n = N)
    out <- beta_post(Y, N)
    out$p_above[,] <- 0.999
    out
  }
  bx <- simulate_comparator(c(1, 1), staggered, "Bayesian: EXNEX", 2, 10, p0, alpha,
                            seed = 4, threshold = 0.5, post = recorder)
  check("pooled Bayesian comparator: early closure posterior excludes the unopened cohort",
        length(seen) == 2 && all(seen[[1]]$n[, 1] == 5 & seen[[1]]$y[, 1] == 5) &&
          all(seen[[1]]$n[, 2] == 0 & seen[[1]]$y[, 2] == 0))
  check("pooled Bayesian comparator: eligible cohort uses the common final snapshot",
        length(seen) == 2 && all(seen[[2]]$n[, 1] == 5 & seen[[2]]$n[, 2] == 10) &&
          all(!bx$reject[bx$col == 1] & bx$time[bx$col == 1] == 6) &&
          all(bx$reject[bx$col == 2] & bx$time[bx$col == 2] == 30))
  all_full <- staggered; all_full$close_time <- c(Inf, Inf)
  bf <- simulate_comparator(c(1, 1), all_full, "Bayesian: EXNEX", 2, 10, p0, alpha,
                            seed = 4, threshold = 0.5, post = beta_post)
  check("pooled Bayesian comparator: full-quota legacy schedule retains common final time",
        all(bf$n_decision == 10 & bf$time == 30))

  ## All methods consume the same enrolled-patient prefixes, including expansion.
  dp <- expanded; dp$entry <- c(0, 10); dp$look_every <- 1
  pp <- c(0.1, 1); S <- 8L; K <- nrow(lay)
  for(sd in c(7L, 19L)) {
    set.seed(sd)
    X <- array(runif(S * K * 34) < rep(pp, each = S), c(S, K, 34))
    prefix <- function(r, count) vapply(seq_len(nrow(r)), function(i) {
      sum(X[r$trial[i], match(r$basket[i], lay$basket), seq_len(count[i])])
    }, numeric(1))
    runs <- list(
      Simon = simulate_simon(pp, dp, S, simon, p0, seed = sd),
      binomial = simulate_comparator(pp, dp, "frequentist: binomial test", S, 30, p0, alpha, seed = sd),
      Bayesian = simulate_comparator(pp, dp, "Bayesian: no borrowing", S, 30, p0, alpha, seed = sd,
                                      threshold = calibrate_beta(30, p0, alpha), post = beta_post),
      evalue = simulate_trials(pp, dp, engine_ebbb(theta_grid(p0), lay, "no borrowing"), S, seed = sd))
    for(nm in names(runs)) {
      r <- runs[[nm]]
      check(sprintf("%s: primary and expanded totals match common patient prefixes, seed %d", nm, sd),
            nrow(r) == S * K && all(r$y == prefix(r, r$n)) &&
              all(r$y_decision == prefix(r, r$n_decision)) &&
              all(r$n_expansion == r$n - r$n_decision))
    }
  }

  ## Heterogeneous scheduled counts require calibration per eligible basket.
  nc <- c(5, 10, 10); eligible <- nc == 10; ncal <- 200L; seed_cal <- 31L
  synthetic_post <- function(Y, N) {
    # A deterministic borrowing statistic with different finite-sample distributions.
    shared <- rowSums(Y) / pmax(1, rowSums(N))
    0.8 * (Y + 1) / (N + 2) + 0.2 * matrix(shared, nrow(Y), ncol(Y))
  }
  gamma <- calibrate_threshold(synthetic_post, 3, nc, p0, alpha, n_cal = ncal,
                               seed = seed_cal, eligible = eligible, per_basket = TRUE)
  set.seed(seed_cal)
  yc <- matrix(rbinom(ncal * 3, rep(nc, each = ncal), p0), ncal, 3)
  pc <- synthetic_post(yc, matrix(nc, ncal, 3, byrow = TRUE))
  check("scheduled calibration: each eligible basket's empirical false-positive rate is at most alpha",
        all(colMeans(pc[, eligible, drop = FALSE] > gamma) <= alpha + 1e-12))
  wanted <- max(vapply(which(eligible), function(k) sort(pc[, k], decreasing = TRUE)[floor(alpha * ncal) + 1L], numeric(1)))
  check("scheduled calibration: common cutoff is maximum of the per-eligible-basket cutoffs",
        abs(gamma - wanted) < 1e-14)
  no_fit <- calibrate_threshold(function(Y, N) stop("posterior should not run"), 2, c(0, 5), p0, alpha,
                                eligible = c(FALSE, FALSE), per_basket = TRUE)
  check("scheduled calibration: no eligible baskets need no fit and cannot reject", no_fit == 1)

  ## Exercise factory metadata using small real quadrature calibrations.
  cfg <- new.env(parent = environment(make_comparator))
  cfg$p0 <- p0; cfg$p1 <- p1; cfg$alpha <- alpha; cfg$n_fixed <- 10
  cfg$bayes_threshold <- "calibrate"; cfg$n_calibration <- 40L
  cfg$bayes_a0 <- 1; cfg$bayes_b0 <- 1
  cfg$bayes_exnex <- list(p_ex = 0.5, mu_sd = 2, tau_scale = 1, nex_p = 0.2)
  factory <- make_comparator; environment(factory) <- cfg
  cpart <- factory("Bayesian: EXNEX", lay, 9L, design = staggered)
  check("comparator factory: actual schedule counts and heterogeneous calibration are recorded",
        identical(as.numeric(cpart$actual_n), c(5, 10)) &&
          identical(cpart$eligible, c(FALSE, TRUE)) &&
          identical(cpart$calibration, "scheduled_global_null_mc_max_basket"))
  cfull <- factory("Bayesian: EXNEX", lay, 9L, design = all_full)
  cold <- factory("Bayesian: EXNEX", lay, 9L)
  check("comparator factory: full quotas preserve the old calibration exactly",
        identical(cfull$threshold, cold$threshold) && identical(cfull$calibration, "global_null_mc"))
  cfg$bayes_threshold <- 0.97
  cfixed <- factory("Bayesian: EXNEX", lay, 9L, design = staggered)
  check("comparator factory: explicitly supplied threshold stays fixed for a scheduled design",
        identical(cfixed$threshold, 0.97) && !cfixed$calibrated && identical(cfixed$calibration, "fixed"))
})
