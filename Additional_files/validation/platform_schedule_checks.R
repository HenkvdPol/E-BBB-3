################################################################################
# Independent calendar and post-rejection expansion checks.
# Run from the repository root; --quick omits two-way MCMC, not calendar fixtures.
# This is a small operational integration check, not a production or calibration run.
################################################################################
root <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  normalizePath(file.path(if(length(f)) dirname(normalizePath(f[1])) else "Additional_files/validation", "..", ".."))
})
source(file.path(root, "setting.R"))
source(file.path(root, "additional_functions.R"))
library(Matrix)
quick <- "--quick" %in% commandArgs(TRUE)
checks <- data.frame(section = character(), check = character(), status = character(), info = character())
section <- "deterministic fixtures"
record <- function(test, status, info = "") {
  checks[nrow(checks) + 1L, ] <<- list(section, test, status, info)
  cat(sprintf("%-4s %s [%s]\n", status, test, info))
}
check <- function(test, ok, info = "") record(test, if(isTRUE(ok)) "PASS" else "FAIL", info)
check_error <- function(test, expr) record(test, if(inherits(try(expr, silent = TRUE), "try-error")) "PASS" else "FAIL", "error expected")
skip <- function(test, reason) record(test, "SKIP", reason)
run_guarded <- function(label, code) {
  out <- try(force(code), silent = TRUE)
  if(inherits(out, "try-error")) record(label, "FAIL", conditionMessage(attr(out, "condition")))
  invisible(out)
}
run_guarded("independent calendar fixtures complete", {
  sys.source(file.path(root, "Additional_files/tests/test_calendar_platform.R"), envir = new.env())
})

section <- "study preflight"
for(h in c("fixed", "open")) run_guarded(paste("preflight", h), {
  pf <- validate_simulation_design(Recruitment, Scenario, Models, h)
  check(paste(h, "preflight covers every method and recruitment design"),
        nrow(pf) > 0 && setequal(unique(pf$model), Models) &&
          setequal(unique(pf$recruitment), names(Recruitment)))
  check(paste(h, "preflight compiles valid positive windows and capacities"),
        all(pf$entry < pf$close_time & pf$rate > 0 & pf$n_sim >= pf$n_test))
  record(paste(h, "intentional administrative-window diagnostics"), "INFO",
         paste(names(table(pf$status)), as.integer(table(pf$status)), collapse = "; "))
})

section <- "all-method integrated schedule sanity"
S_check <- 4L
seed_check <- 812873L
simon_check <- simon_design(p0, p1, alpha, beta, type = simon_type)
methods_check <- if(quick) setdiff(Models, "two-way EX/NEX") else Models
if(quick) skip("two-way EX/NEX integrated path", "--quick: production MCMC path omitted")
# Operational sanity deliberately does not estimate a Bayesian calibration cutoff.
# This temporary setting is local to this standalone R process, never written to setting.R.
threshold_study <- bayes_threshold
bayes_threshold <- 0.95
record("Bayesian comparator threshold for operational checks", "INFO",
       "fixed 0.95; these checks do not claim calibrated type I error")
for(rec_name in names(Recruitment)) {
  rec <- Recruitment[[rec_name]]
  p_check <- Scenario[["mixed active and null"]][!is.na(rec$rate)]
  for(model in methods_check) run_guarded(paste(rec_name, model, "integration completes"), {
    d <- complete_design(make_design(rec, model, "fixed"))
    K <- nrow(d$layout)
    set.seed(seed_check)
    common_X <- array(runif(S_check * K * max(d$n_sim)) < rep(p_check, each = S_check),
                      c(S_check, K, max(d$n_sim)))
    if(model == "frequentist: Simon two-stage") {
      z <- simulate_simon(p_check, d, S_check, simon_check, p0, seed = seed_check)
    } else if(comparator_type(model) %in% c("frequentist", "Bayesian")) {
      comp <- if(comparator_type(model) == "Bayesian") make_comparator(model, d$layout, seed_check + 77L, design = d) else list()
      z <- simulate_comparator(p_check, d, model, S_check, n_fixed, p0, alpha, seed = seed_check,
                               threshold = comp$threshold, post = comp$post)
    } else {
      eng <- make_engine(model, d$layout, p_check)
      z <- simulate_trials(p_check, d, eng, S_check, seed = seed_check,
                           fit_seed = seed_check + 10^6, X = common_X, trace = TRUE)
    }
    k <- match(z$basket, d$layout$basket)
    y_prefix <- function(nn) vapply(seq_len(nrow(z)), function(i) {
      sum(common_X[z$trial[i], k[i], seq_len(nn[i])])
    }, 0L)
    label <- paste(rec_name, model, sep = " / ")
    check(paste(label, "all original cohorts and trials recorded"),
          nrow(z) == S_check * K && !anyDuplicated(paste(z$trial, z$basket)))
    check(paste(label, "common patient prefixes give primary and total responses"),
          all(z$y == y_prefix(z$n)) && all(z$y_decision == y_prefix(z$n_decision)))
    check(paste(label, "primary, expansion and total sample counts agree"),
          all(z$n == z$n_decision + z$n_expansion) &&
            all(z$n_decision <= d$n_test[k] & z$n_decision >= 0) &&
            all(z$n_expansion >= 0 & z$n_expansion <= d$expansion$additional_n[k]) &&
            all(z$expanded == (z$n_expansion > 0)) && all(!z$expanded | z$reject))
    check(paste(label, "no primary patient arrives before entry or after closure"),
          all(z$n_decision <= floor(d$rate[k] * pmax(0, pmin(z$time, d$close_time[k]) - d$entry[k]) + 1e-8)))
    check(paste(label, "expansion uses only the postdecision accelerated window"),
          all(z$n_expansion <= floor(d$rate[k] * d$expansion$rate_multiplier[k] *
            pmax(0, pmin(z$time_close, d$close_time[k]) - z$time) + 1e-8)))
    check(paste(label, "recruitment closes within the effective window"),
          all(is.finite(z$time_close)) && all(z$time_close <= d$close_time[k] + 1e-8) &&
            all(z$time_close >= d$entry[k]) && all(z$time >= d$entry[k]))
    check(paste(label, "administrative closure is not relabeled futility"),
          all(!z$stopped[z$decision_reason == "scheduled_close"]) &&
            all(z$closure_reason[z$closed_scheduled] == "scheduled_close"))
    if(!is.null(attr(z, "trace"))) {
      trace <- attr(z, "trace")
      check(paste(label, "no preentry recruitment at any recorded analysis"),
            all(vapply(trace, function(a) {
              before <- which(d$entry >= a$time)
              !length(before) || all(a$n[, before, drop = FALSE] == 0)
            }, TRUE)))
      closed_stays_closed <- TRUE
      if(length(trace) > 1L) for(i in 2:length(trace)) {
        closed <- matrix(z$time_close <= trace[[i - 1L]]$time + 1e-9, S_check, K)
        closed_stays_closed <- closed_stays_closed && all(trace[[i]]$n[closed] == trace[[i - 1L]]$n[closed])
      }
      check(paste(label, "no recruitment after physical closure"), closed_stays_closed)
    }
    record(paste(label, "observed operational counts"), "INFO",
           sprintf("%d primary rejections; %d actual expansions; %d scheduled closures", sum(z$reject), sum(z$expanded), sum(z$closed_scheduled)))
  })
}
bayes_threshold <- threshold_study
out_dir <- file.path(root, "Additional_files/validation/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(checks, file.path(out_dir, "platform_schedule_checks.csv"), row.names = FALSE)
tab <- table(factor(checks$status, c("PASS", "FAIL", "SKIP", "INFO")))
cat(sprintf("\n%d PASS, %d FAIL, %d SKIP, %d INFO\n", tab[["PASS"]], tab[["FAIL"]], tab[["SKIP"]], tab[["INFO"]]))
if(tab[["FAIL"]] > 0) quit(status = 1)
