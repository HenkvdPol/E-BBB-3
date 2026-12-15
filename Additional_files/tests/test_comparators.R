## The comparators (not e-values): exact binomial test and the Bayesian tests at a fixed sample size.
p0 <- 0.1; p1 <- 0.3; alpha <- 0.05; n <- 30

## Exact binomial test
cc <- binomial_critical(n, p0, alpha)
check("binomial test: critical value 7 of 30 at p0 = 0.10, alpha = 0.05", cc == 7, cc)
check("binomial test: size <= alpha and the next value would exceed it",
      pbinom(cc - 1, n, p0, lower.tail = FALSE) <= alpha && pbinom(cc - 2, n, p0, lower.tail = FALSE) > alpha)

## Bayesian no borrowing, calibrated exactly: same decisions as the binomial test
g <- calibrate_beta(n, p0, alpha)
pa <- bayes_summaries(matrix(0:30, 1), matrix(30, 1, 31), p0, "beta")$p_above
check("Bayesian no borrowing (calibrated): rejects from the same number of responses as the binomial test",
      identical(as.vector(pa > g), 0:30 >= cc), sprintf("gamma = %.4f", g))
check("Bayesian calibration retains full precision: six responses do not reject, seven do",
      abs(g - 0.9694368793642931) < 1e-14 && !(pa[7] > g) && pa[8] > g)
check("rounding gamma to four decimals changes the six-response decision",
      pa[7] > round(g, 4) && !(pa[7] > g))
check("Bayesian no borrowing with gamma = 0.95 rejects from 6 responses (type I 7.3%)",
      min(which(pa > 0.95)) - 1 == 6)

## Same patients as the e-value methods: the first n_fix patients of simulate_trials
lay <- grid_layout(2, 2); grid <- theta_grid(p0)
design <- list(layout = lay, n_max = 30, rate = c(1, 1, 0.5, 1), entry = c(0, 0, 0, 10), look_every = 5,
               alpha = 1e-12, futility = "none")     # alpha tiny: every basket reaches 30 patients
st <- simulate_trials(c(0.1, 0.3, 0.2, 0.45), design, engine_ebbb(grid, lay, "no borrowing"), n_sim = 8, seed = 21)
fq <- simulate_comparator(c(0.1, 0.3, 0.2, 0.45), design, "frequentist: binomial test", 8, 30, p0, 0.05, seed = 21)
check("comparators see the same patients as the e-value methods (same seed)", identical(st$y, fq$y) && all(fq$n == 30))
check("comparator output has the columns of simulate_trials", identical(sort(names(fq)), sort(names(st))))
check("frequentist decisions: reject when y >= 7", identical(fq$reject, fq$y >= 7))
check("frequentist decision time: entry + 30 / rate per basket",
      all(fq$time == rep(c(30, 30, 60, 40), each = 8)))

## Identical no-borrowing decisions, patient counts and times in both horizon settings
beta_post <- function(Y, N) bayes_summaries(Y, N, p0, "beta")
for (h in c("fixed", "open")) {
  d_comp <- design
  d_comp$n_max <- if (h == "fixed") 30 else Inf
  d_comp$n_cap <- 150
  fq_h <- simulate_comparator(c(0.1, 0.3, 0.2, 0.45), d_comp, "frequentist: binomial test",
                             8, 30, p0, alpha, seed = 21)
  bn_h <- simulate_comparator(c(0.1, 0.3, 0.2, 0.45), d_comp, "Bayesian: no borrowing",
                             8, 30, p0, alpha, seed = 21, threshold = g, post = beta_post)
  check(sprintf("%s: calibrated Bayesian no borrowing matches binomial outcomes, decisions, n and own-basket time", h),
        identical(bn_h[, c("y", "reject", "n", "time")], fq_h[, c("y", "reject", "n", "time")]) &&
          all(bn_h$time == rep(c(30, 30, 60, 40), each = 8)))
}

## Bayesian EXNEX: posterior from the one-way EXNEX engine, one analysis at the end
eng <- engine_oneway(grid, 0.2, n_max = 30)
post <- function(Y, N) bayes_summaries(Y, N, p0, "exnex", engine = eng, chunk = 3)
ex <- simulate_comparator(c(0.1, 0.3, 0.2, 0.45), design, "Bayesian: EXNEX", 8, 30, p0, 0.05, seed = 21,
                          threshold = 0.97, post = post)
Y <- matrix(ex$y, 8); N <- matrix(30, 8, 4)
po <- eng$posterior(Y, N); pr <- exp(po$logpost[3, 2, ] - max(po$logpost[3, 2, ])); pr <- pr / sum(pr)
check("Bayesian EXNEX: P(p > p0 | data) from the engine's posterior (chunks give the same result)",
      abs(matrix(ex$p_above, 8)[3, 2] - sum(pr[grid$above])) < 1e-12)
check("Bayesian EXNEX: rejects when P(p > p0 | data) > gamma, all at the last basket's 30th patient",
      identical(ex$reject, ex$p_above > 0.97) && all(ex$time == 60))

## Calibration under the global null
set.seed(5)
gam <- calibrate_threshold(function(Y, N) post(Y, N)$p_above, K = 4, n = 30, p0 = p0, alpha = 0.05, n_cal = 400, seed = 9)
set.seed(9); Yc <- matrix(rbinom(400 * 4, 30, p0), 400, 4)
rate <- mean(post(Yc, matrix(30, 400, 4))$p_above > gam)
check("calibration: the share of null baskets rejected in the calibration trials is at most alpha",
      rate <= 0.05, sprintf("gamma = %.4f, rate = %.4f", gam, rate))
check("comparator_type", identical(comparator_type(c("two-way EX/NEX", "frequentist: binomial test", "Bayesian: EXNEX")),
                                   c("e-value", "frequentist", "Bayesian")))

## The settings: every comparator runs on the unbalanced 4 x 3 layout
stt <- new.env(); sys.source(file.path(root, "setting.R"), envir = stt)
check("setting.R: Bayesian thresholds default to automatic calibration", identical(stt$bayes_threshold, "calibrate"))
stt$n_calibration <- 200
mc <- make_comparator; environment(mc) <- stt; md <- make_design; environment(md) <- stt
rec <- stt$Recruitment$unbalanced; inn <- !is.na(rec$rate)
d <- md(rec, "Bayesian: EXNEX", "fixed")
dc <- complete_design(d)
expected_n <- comparator_available(dc$entry, dc$close_time, dc$rate, pmin(stt$n_fixed, dc$n_test))
for (m in setdiff(stt$Models[comparator_type(stt$Models) != "e-value"], "frequentist: Simon two-stage")) {
  cp <- if (comparator_type(m) == "Bayesian") mc(m, d$layout, 1, design = d) else list(threshold = NULL, post = NULL)
  r <- simulate_comparator(stt$Scenario[["strong heterogeneity"]][inn], d, m, 3, stt$n_fixed, stt$p0, stt$alpha,
                           seed = 2, threshold = cp$threshold, post = cp$post)
  check(sprintf("setting.R: '%s' respects scheduled decision counts and expansion on the 11-cohort layout", m),
        nrow(r) == 33 && all(r$n_decision == rep(expected_n, each = 3)) &&
          all(r$n == r$n_decision + r$n_expansion) &&
          all(r$n_expansion >= 0 & r$n_expansion <= rep(dc$expansion$additional_n, each = 3)) &&
          all(!r$reject[r$n_decision < stt$n_fixed]) && !anyNA(r$reject))
}

## All comparators of a run (simulate.R): the same thresholds in a separate process
stt$make_comparator <- mc; stt$make_design <- md
mcs <- make_comparators; environment(mcs) <- stt
inside <- mcs(stt$Recruitment, stt$Models, "open", 17, separate_process = FALSE)
check("make_comparators: one Bayesian threshold per recruitment design and Bayesian comparator",
      nrow(inside$thresholds) == 2 * sum(comparator_type(stt$Models) == "Bayesian") &&
        all(c("balanced", "unbalanced") %in% names(inside$comparators)))
if (.Platform$OS.type == "unix") {
  apart <- mcs(stt$Recruitment, stt$Models, "open", 17, separate_process = TRUE)
  y <- matrix(c(9, 2, 4, 1), 2, 11); n <- matrix(30, 2, 11)
  check("make_comparators: a separate (forked) process gives identical thresholds and posteriors",
        identical(apart$thresholds, inside$thresholds) &&
          identical(apart$comparators$unbalanced[["Bayesian: EXNEX"]]$post(y, n),
                    inside$comparators$unbalanced[["Bayesian: EXNEX"]]$post(y, n)))
} else {
  skip("make_comparators: separate process", "forking needs Unix")
}
