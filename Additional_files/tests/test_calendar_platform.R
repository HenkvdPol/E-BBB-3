################################################################################
# Platform calendar and expansion contracts (2026-12-08).
# Direct designs default to expansion disabled; every expanded fixture opts in.
# Expected counts below enumerate physical patient arrival times independently
# of the production calendar calculation. Run with the ordinary base-R harness:
#   Rscript Additional_files/tests/run_tests.R calendar_platform
################################################################################

cp_p0 <- 0.1; cp_p1 <- 0.3
cp_grid <- theta_grid(cp_p0)
cp_one <- grid_layout(1, 1)
cp_engine <- engine_ebbb(cp_grid, cp_one, "no borrowing")
cp_base <- list(layout = cp_one, n_max = 8, rate = 1, entry = 0,
                look_every = 1, alpha = 0.05, futility = "evalue", p1 = cp_p1, beta = 0.2)
cp_at <- function(out, time) {
  tr <- attr(out, "trace")
  i <- which(vapply(tr, function(z) abs(z$time - time) < 1e-10, TRUE))
  stopifnot(length(i) == 1L)
  tr[[i]]
}

## 1. Efficacy is a primary decision, not an enrollment closure when expanding.
## A uniform prior restricted above .1 has E(2/2)=(1-.1^3)/(3*.9*.1^2)=37.
cp_x <- array(FALSE, c(1, 1, 28)); cp_x[1, 1, 1:2] <- TRUE
cp_expand <- cp_base
cp_expand$expansion <- list(enabled = TRUE, additional_n = 20L,
                            rate_multiplier = 2, borrow = TRUE)
cp_r <- simulate_trials(cp_p1, cp_expand, cp_engine, 1, X = cp_x, trace = TRUE)
check("calendar: first efficacy decision is retained while adverse expansion outcomes accrue",
      cp_r$reject && !cp_r$stopped && cp_r$n_decision == 2 && cp_r$y_decision == 2 && cp_r$time == 2)
check("calendar: expansion adds its quota at twice the baseline recruitment rate",
      cp_r$n == 22 && cp_r$y == 2 && cp_r$n_expansion == 20 &&
        cp_r$expanded && cp_r$expansion_triggered && abs(cp_r$time_close - 12) < 1e-10)
cp_first <- cp_at(cp_r, 2)
check("calendar: both primary e-processes freeze at the first efficacy decision",
      abs(cp_r$logE - cp_first$logE[1, 1]) < 1e-12 &&
        abs(cp_r$logEf - cp_first$logEf[1, 1]) < 1e-12)
check("calendar: expansion continues after every primary test has concluded",
      max(vapply(attr(cp_r, "trace"), function(z) z$time, 0)) >= cp_r$time_close && cp_r$n > cp_r$n_decision)

## The expansion clock starts at the decision look, including a fractional end.
cp_sparse <- cp_base; cp_sparse$look_every <- 3
cp_sparse$expansion <- list(enabled = TRUE, additional_n = 3L, rate_multiplier = 2, borrow = TRUE)
cp_x3 <- array(FALSE, c(1, 1, 11)); cp_x3[1, 1, 1:3] <- TRUE
cp_r3 <- simulate_trials(cp_p1, cp_sparse, cp_engine, 1, X = cp_x3)
check("calendar: expansion starts at the actual analysis and has no retrospective catch-up",
      cp_r3$time == 3 && cp_r3$n_decision == 3 && cp_r3$n == 6 &&
        abs(cp_r3$time_close - 4.5) < 1e-10)

## Scheduled closure wins over the requested expansion quota.
cp_cut <- cp_expand
cp_cut$events <- platform_event(time = 3, action = "close", basket = 1, cohort = 1)
cp_rc <- simulate_trials(cp_p1, cp_cut, cp_engine, 1, X = cp_x)
check("calendar: scheduled closure overrides expansion without reversing rejection",
      cp_rc$reject && cp_rc$closed_scheduled && cp_rc$n_decision == 2 &&
        cp_rc$n_expansion == 2 && cp_rc$n == 4 && cp_rc$time_close == 3)

cp_no_window <- cp_expand
cp_no_window$events <- platform_event(time = 2, action = "close", basket = 1)
cp_rw <- simulate_trials(cp_p1, cp_no_window, cp_engine, 1, X = cp_x)
check("calendar: an efficacy trigger at closure need not produce actual expansion",
      cp_rw$reject && cp_rw$expansion_triggered && !cp_rw$expanded &&
        cp_rw$n_expansion == 0 && cp_rw$n == 2 && cp_rw$time_close == 2 && cp_rw$closed_scheduled)
cp_zero <- cp_expand; cp_zero$expansion$additional_n <- 0L
cp_rz <- simulate_trials(cp_p1, cp_zero, cp_engine, 1, X = cp_x)
check("calendar: a zero additional quota keeps the primary decision and closes immediately",
      cp_rz$reject && cp_rz$n == 2 && cp_rz$n_expansion == 0 &&
        !cp_rz$expanded && !cp_rz$expansion_triggered && cp_rz$time_close == cp_rz$time)

## 2. Direct default and an explicit off switch preserve the old stopping path.
cp_x8 <- cp_x[, , 1:8, drop = FALSE]
cp_off <- cp_base
cp_off$expansion <- list(enabled = FALSE, additional_n = 20L, rate_multiplier = 2, borrow = TRUE)
cp_default <- simulate_trials(cp_p1, cp_base, cp_engine, 1, X = cp_x8)
cp_disabled <- simulate_trials(cp_p1, cp_off, cp_engine, 1, X = cp_x8)
cp_cols <- c("trial", "basket", "n", "y", "time", "reject", "stopped", "logE", "logEf")
check("calendar: omitted expansion and explicitly disabled expansion give identical primary paths",
      identical(cp_default[, cp_cols], cp_disabled[, cp_cols]) &&
        cp_default$n == 2 && cp_default$n_expansion == 0 && !cp_default$expanded)

## 3. All four event types in one predeclared 3-by-2 platform.
cp_lay <- grid_layout(3, 2)
cp_events <- rbind(
  platform_event(time = 2, action = "open", basket = 2),
  platform_event(time = 6, action = "close", basket = 1),
  platform_event(time = 4, action = "close", basket = 1, cohort = 2),
  platform_event(time = 3.5, action = "open", basket = 2, cohort = 3))
check("calendar: event helper records group and cohort scopes explicitly",
      identical(as.character(cp_events$action), c("open", "close", "close", "open")) &&
        identical(as.integer(cp_events$col), c(2L, 1L, 1L, 2L)) &&
        all(is.na(cp_events$row[1:2])) && all(cp_events$row[3:4] == c(2, 3)))
cp_design <- list(layout = cp_lay, n_max = 8, rate = 1, entry = 0,
                  look_every = 2, alpha = 1e-50, futility = "none", events = cp_events)
cp_complete <- complete_design(cp_design)
cp_entry <- c(0, 2, 0, 2, 0, 3.5)
cp_close <- c(6, Inf, 4, Inf, 6, Inf)
check("calendar: group and individual openings combine as the latest restriction",
      all(cp_complete$entry == cp_entry))
check("calendar: group and individual closures combine as the earliest restriction",
      all(cp_complete$close_time == cp_close))

cp_initial <- cp_design
cp_initial$entry <- c(0, 2.5, 0, 0, 0, 0)
cp_initial$close_time <- c(5, Inf, Inf, Inf, Inf, Inf)
cp_restricted <- complete_design(cp_initial)
check("calendar: explicit baseline windows are not weakened by calendar events",
      cp_restricted$entry[2] == 2.5 && cp_restricted$close_time[1] == 5)

## Two trials, common complete outcome arrays, two different deterministic bets.
cp_X <- array(FALSE, c(2, 6, 8))
for (s in 1:2) for (k in 1:6) cp_X[s, k, ] <- ((1:8 + 2 * k + s) %% 4) == 0
cp_runs <- list()
for (m in c("none", "power")) {
  eng <- if(m == "none") engine_ebbb(cp_grid, cp_lay, "no borrowing") else
    engine_ebbb(cp_grid, cp_lay, "power", w_col = 1)
  res <- simulate_trials(rep(cp_p0, 6), cp_design, eng, 2, X = cp_X, trace = TRUE)
  cp_runs[[m]] <- res
  expected_n <- vapply(1:6, function(k) sum(cp_entry[k] + (1:8) <= cp_close[k]), 0L)
  expected_y <- vapply(seq_len(nrow(res)), function(i) {
    k <- match(res$basket[i], cp_lay$basket)
    sum(cp_X[res$trial[i], k, seq_len(expected_n[k])])
  }, 0L)
  trace_ok <- all(vapply(attr(res, "trace"), function(z) {
    counts <- vapply(1:6, function(k) {
      arrivals <- cp_entry[k] + (1:8)
      sum(arrivals <= min(z$time, cp_close[k]) + 1e-10)
    }, 0L)
    all(z$n == matrix(counts, 2, 6, byrow = TRUE))
  }, TRUE))
  check(paste("calendar: all four schedules obey literal arrival times at every look -", m), trace_ok)
  check(paste("calendar: only eligible common patient prefixes enter the final counts -", m),
        all(res$n == rep(expected_n, each = 2)) && all(res$y == expected_y))
  check(paste("calendar: individual closure leaves the other cohort on its group schedule -", m),
        all(res$n[res$basket == "T2-B1"] == 4) && all(res$n[res$basket == "T1-B1"] == 6))
  check(paste("calendar: scheduled closure is recorded separately from futility -", m),
        all(res$closed_scheduled[res$col == 1]) && !any(res$stopped))
}
check("calendar: shared patient arrays remain identical across borrowing methods",
      identical(cp_runs$none[, c("trial", "basket", "n", "y")],
                cp_runs$power[, c("trial", "basket", "n", "y")]))

## Boundary convention: the outcome arriving exactly at close is retained;
## recruitment ends at 1, and its accrued data are analyzed at the next look, 2.
cp_boundary <- list(layout = cp_one, n_max = 8, rate = 2.5, entry = 0.2,
                    look_every = 2, alpha = 1e-50, futility = "none",
                    events = platform_event(1, "close", basket = 1))
cp_bx <- array(TRUE, c(1, 1, 8))
cp_br <- simulate_trials(cp_p0, cp_boundary, cp_engine, 1, X = cp_bx)
check("calendar: closure includes a boundary arrival and defers analysis to the next look",
      cp_br$n == 2 && cp_br$y == 2 && cp_br$time == 2 &&
        cp_br$time_close == 1 && cp_br$closed_scheduled)

## 4. The first prior of a newly opened cohort uses past data only.
cp_pair <- grid_layout(2, 1)
cp_pd <- list(layout = cp_pair, n_max = 8, rate = c(1, 1.3), entry = 0,
              look_every = 1, alpha = 1e-50, futility = "none",
              events = platform_event(2.25, "open", basket = 1, cohort = 2))
cp_pe <- engine_ebbb(cp_grid, cp_pair, "power", w_col = 1)
cp_pa <- array(FALSE, c(1, 2, 8))
cp_pa[1, 1, ] <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE)
cp_pa[1, 2, ] <- c(FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE)
cp_pb <- cp_pa; cp_pb[1, 2, 1:2] <- TRUE
cp_ra <- simulate_trials(c(cp_p1, cp_p0), cp_pd, cp_pe, 1, X = cp_pa, trace = TRUE)
cp_rb <- simulate_trials(c(cp_p1, cp_p0), cp_pd, cp_pe, 1, X = cp_pb, trace = TRUE)
cp_past <- cp_at(cp_ra, 3); cp_now <- cp_at(cp_ra, 4); cp_changed <- cp_at(cp_rb, 4)
cp_post <- cp_pe$posterior(cp_past$y, cp_past$n)
cp_weights <- restrict(matrix(cp_post$logpost[1, 2, ], 1), cp_grid)
check("calendar: a delayed cohort has no patients before its first eligible arrival",
      cp_past$n[1, 2] == 0 && cp_now$n[1, 2] == 2)
check("calendar: the added cohort's first prior is the preceding-history posterior",
      abs(cp_now$prior_mean[1, 2] - as.vector(cp_weights %*% cp_grid$support)) < 1e-12)
check("calendar: changing an entire first block cannot change that block's frozen prior",
      abs(cp_now$prior_mean[1, 2] - cp_changed$prior_mean[1, 2]) < 1e-12)
check("calendar: the added cohort's first factor uses only its new block and frozen prior",
      abs(cp_now$logE[1, 2] - log_factor(cp_weights, cp_now$y[1, 2], cp_now$n[1, 2], cp_grid)) < 1e-12)

## 5. Expansion outcomes can enter another cohort's NEXT prior, never the
## current frozen prior. The switch excludes those outcomes from future fits.
cp_bd <- list(layout = cp_pair, n_max = 8, rate = 1, entry = 0,
              look_every = 1, alpha = 0.05, futility = "none",
              expansion = list(enabled = TRUE, additional_n = 4L, rate_multiplier = 2, borrow = TRUE))
cp_ba <- array(FALSE, c(1, 2, 12)); cp_ba[1, 1, 1:2] <- TRUE
cp_bb <- cp_ba; cp_bb[1, 1, 3:12] <- TRUE
for (borrow in c(FALSE, TRUE)) {
  bd <- cp_bd; bd$expansion$borrow <- borrow
  aa <- simulate_trials(c(cp_p1, cp_p0), bd, cp_pe, 1, X = cp_ba, trace = TRUE)
  bb <- simulate_trials(c(cp_p1, cp_p0), bd, cp_pe, 1, X = cp_bb, trace = TRUE)
  a3 <- cp_at(aa, 3); b3 <- cp_at(bb, 3)
  a4 <- cp_at(aa, 4); b4 <- cp_at(bb, 4)
  check(paste("calendar: expansion outcomes cannot alter another cohort's same-block prior; borrow =", borrow),
        abs(a3$prior_mean[1, 2] - b3$prior_mean[1, 2]) < 1e-12)
  difference <- abs(a4$prior_mean[1, 2] - b4$prior_mean[1, 2])
  check(paste("calendar: expansion borrowing switch controls the next prior; borrow =", borrow),
        if(borrow) difference > 1e-8 else difference < 1e-12,
        sprintf("next-prior mean difference %.6g", difference))
}

## 6. Malformed designs must fail before simulation, not silently recycle.
for (rate in list(0, -1, NA_real_, Inf, c(1, 2))) {
  bad <- cp_design; bad$rate <- rate
  check_error(paste("calendar: rejects invalid rates", paste(rate, collapse = ",")), complete_design(bad))
}
for (value in c(0, 1, NA_real_)) {
  bad <- cp_design; bad$alpha <- value
  check_error(paste("calendar: rejects invalid alpha", value), complete_design(bad))
}
bad <- cp_design; bad$look_every <- 0
check_error("calendar: rejects zero look spacing", complete_design(bad))
bad <- cp_design; bad$events <- platform_event(1, "open", basket = 99)
check_error("calendar: rejects an event targeting an undeclared therapy group", complete_design(bad))
bad <- cp_design; bad$events <- rbind(platform_event(5, "open", basket = 1), platform_event(4, "close", basket = 1))
check_error("calendar: rejects closure before effective opening instead of reopening the cohort", complete_design(bad))
bad <- cp_expand; bad$expansion$additional_n <- 2.5
check_error("calendar: rejects a fractional additional-patient quota", complete_design(bad))
bad <- cp_expand; bad$expansion$rate_multiplier <- 0
check_error("calendar: rejects a nonpositive expansion rate multiplier", complete_design(bad))
