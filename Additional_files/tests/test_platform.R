## Platform features (2026-12-07): Simon's two-stage comparator, EXNEX per therapy, arms added
## during the trial, e-value futility in the fixed design, and the new summaries.
p0 <- 0.1; p1 <- 0.3; alpha <- 0.05; beta <- 0.2; grid <- theta_grid(p0)

## 1. Simon's designs against Simon (1989), Table 1 (optimal and minimax)
o <- simon_design(0.10, 0.30, 0.05, 0.20)
check("Simon optimal, p0 = 0.1, p1 = 0.3, alpha 0.05, beta 0.2: 1/10, 5/29, EN0 15.0, PET0 0.74",
      o$r1 == 1 && o$n1 == 10 && o$r == 5 && o$n == 29 && abs(o$EN0 - 15.0) < 0.05 && abs(o$PET0 - 0.74) < 0.005,
      sprintf("%d/%d %d/%d EN0 %.2f PET0 %.3f", o$r1, o$n1, o$r, o$n, o$EN0, o$PET0))
m <- simon_design(0.10, 0.30, 0.05, 0.20, type = "minimax")
check("Simon minimax, same hypotheses: 1/15, 5/25", m$r1 == 1 && m$n1 == 15 && m$r == 5 && m$n == 25,
      sprintf("%d/%d %d/%d", m$r1, m$n1, m$r, m$n))
o2 <- simon_design(0.05, 0.25, 0.05, 0.20)
check("Simon optimal, p0 = 0.05, p1 = 0.25: 0/9, 2/17", o2$r1 == 0 && o2$n1 == 9 && o2$r == 2 && o2$n == 17,
      sprintf("%d/%d %d/%d", o2$r1, o2$n1, o2$r, o2$n))
check("Simon optimal design: type I <= alpha and power >= 1 - beta", o$typeI <= 0.05 && o$power >= 0.8, fmt(c(o$typeI, o$power), 4))

## 2. simon_oc against brute-force enumeration of (X1, X2)
brute <- function(n1, r1, n, r, p){
  x1 <- 0:n1; x2 <- 0:(n - n1)
  pr <- outer(dbinom(x1, n1, p), dbinom(x2, n - n1, p))
  rej <- outer(x1, x2, function(a, b){a > r1 & a + b > r})
  sum(pr[rej])
}
oc <- simon_oc(10, 1, 29, 5, c(0.1, 0.3))
check("simon_oc: rejection probability = brute-force enumeration",
      max(abs(oc$reject - c(brute(10, 1, 29, 5, 0.1), brute(10, 1, 29, 5, 0.3)))) < 1e-12, fmt(oc$reject, 4))
check("simon_oc: EN(p0) = n1 + (1 - PET) (n - n1)", abs(oc$EN[1] - o$EN0) < 1e-12, fmt(oc$EN[1]))

## 3. Simulated Simon cohorts: decisions at n1 or n only, decision times, same patients
lay <- grid_layout(2, 2)
design <- complete_design(list(layout = lay, n_max = 30, rate = c(1, 0.5, 1, 0.25), entry = c(0, 0, 20, 20), look_every = 1,
                               alpha = alpha, futility = "evalue", p1 = p1, beta = beta))
rs <- simulate_simon(c(0.1, 0.3, 0.1, 0.3), design, 400, o, p0, seed = 4)
check("simulate_simon: every cohort ends with n1 or n patients", all(rs$n %in% c(o$n1, o$n)))
check("simulate_simon: stage-1 stop iff <= r1 responses in the first n1", all(rs$stopped == (rs$n == o$n1)) &&
        all(rs$y[rs$stopped] <= o$r1) && all(!rs$reject[rs$stopped]))
check("simulate_simon: reject iff > r responses out of n", all(rs$reject == (!rs$stopped & rs$y > o$r)))
te <- rs$entry + ifelse(rs$stopped, o$n1, o$n) / design$rate[match(rs$basket, lay$basket)]
check("simulate_simon: decision at the analysis when the cohort reaches n1 or n patients (look_every = 1)",
      all(abs(rs$time - ceiling(te - 1e-9)) < 1e-9))
bt <- simulate_comparator(c(0.1, 0.3, 0.1, 0.3), design, "frequentist: binomial test", 400, o$n, p0, alpha, seed = 4)
check("simulate_simon: same patients as the other methods (responses among the first n)",
      all(rs$y[!rs$stopped] == bt$y[!rs$stopped]))
check_error("simulate_comparator refuses the Simon design (use simulate_simon)",
            simulate_comparator(rep(0.1, 4), design, "frequentist: Simon two-stage", 2, 29, p0, alpha))

## 4. EXNEX per therapy: groups are independent, and agree with the engine on the group alone
one <- engine_oneway(grid, 0.2, n_max = 30, w_ex = 0.5, hyper = oneway_hyper(p0, 10, 1))
byg <- engine_by_group(one, lay$col)
Y <- matrix(c(3, 9, 1, 6), 1); N <- matrix(c(20, 20, 10, 25), 1)
pg <- byg$posterior(Y, N)
p_col1 <- one$posterior(Y[, lay$col == 1, drop = FALSE], N[, lay$col == 1, drop = FALSE])
check("engine_by_group: posterior of a column = the engine fitted to that column alone",
      max(abs(pg$logpost[1, lay$col == 1, ] - p_col1$logpost[1, , ])) < 1e-10)
Y2 <- Y; Y2[lay$col == 2] <- c(0, 0)
pg2 <- byg$posterior(Y2, N)
check("engine_by_group: data of another therapy do not change the posterior",
      max(abs(pg2$logpost[1, lay$col == 1, ] - pg$logpost[1, lay$col == 1, ])) < 1e-12)
nd <- matrix(c(TRUE, FALSE, FALSE, FALSE), 1)
pn <- byg$posterior(Y, N, need = nd)
check("engine_by_group: only the needed baskets get a posterior", !anyNA(pn$logpost[1, 1, ]) && all(is.na(pn$logpost[1, 2:4, ])))

## 5. The settings of the platform
st <- new.env(); sys.source(file.path(root, "setting.R"), envir = st)
md <- make_design; environment(md) <- st
db <- md(st$Recruitment$balanced, "no borrowing", "fixed")
check("setting.R: analyses every look_every = 1 time unit", db$look_every == 1, fmt(db$look_every))
check("setting.R: fixed design with e-value futility (cohorts without effect are closed early)",
      db$futility == "evalue" && db$beta == st$beta && db$p1 == st$p1)
check("setting.R: therapy 3 (column 3) is added at t_add > 0 in both recruitment designs",
      st$t_add > 0 && all(vapply(st$Recruitment, function(r){
        e <- matrix(r$entry, 4, 3, byrow = TRUE); all(is.na(e[, 3]) | e[, 3] == st$t_add) && all(e[, 1:2] == 0)}, TRUE)))
check("setting.R: Simon two-stage and EXNEX are methods of the study",
      all(c("frequentist: Simon two-stage", "EXNEX") %in% st$Models))
st$futility_rule <- "bad"
check_error("make_design refuses an unknown futility_rule", md(st$Recruitment$balanced, "no borrowing", "fixed"))

## 6. An added arm: no patients before its entry, and its first prior borrows (two-way)
d2 <- list(layout = lay, n_max = 10, rate = 1, entry = c(0, 0, 6, 6), look_every = 1, alpha = alpha,
           futility = "evalue", p1 = p1, beta = beta)
e1 <- engine_ebbb(grid, lay, "power", w_row = 0, w_col = 1)
r <- simulate_trials(c(0.3, 0.3, 0.3, 0.3), d2, e1, 20, seed = 8, trace = TRUE)
tr <- attr(r, "trace")
tt <- vapply(tr, function(a){a$time}, 0)
check("added arm: no patients before its entry time", all(vapply(which(tt <= 6), function(a){all(tr[[a]]$n[, 3:4] == 0)}, TRUE)))
a6 <- which(tt == 6)
check("added arm (a new cancer type for both therapies): its prior at entry borrows the data of its therapy",
      sd(tr[[a6]]$prior_mean[, 3]) > 0, fmt(sd(tr[[a6]]$prior_mean[, 3])))

## 7. Exact type I error of an added null arm next to a neighbour that always responds
seqs <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), 8)))
wt <- apply(seqs, 1, function(s){prod(ifelse(s, p0, 1 - p0))})
l21 <- grid_layout(2, 1)
X <- array(FALSE, c(nrow(seqs), 2, 8)); X[, 1, ] <- seqs; X[, 2, ] <- TRUE
d21 <- list(layout = l21, n_max = 8, rate = 1, entry = c(3, 0), look_every = 1, alpha = alpha, futility = "evalue", p1 = p1, beta = beta)
for (mm in c("power", "EXNEX")) {
  eng <- if (mm == "power") engine_ebbb(grid, l21, "power", w_col = 1) else engine_by_group(one, l21$col)
  res <- simulate_trials(c(p0, 0.9), d21, eng, nrow(seqs), X = X, fit_seed = 3)
  t1 <- sum(wt * res$reject[res$basket == "T1-B1"])
  check(sprintf("exact type I error of an added null arm next to an always-responding neighbour <= alpha (%s)", mm),
        t1 <= alpha, fmt(t1, 4))
}

## 8. Summaries: type II error, sample size per null and active cohort, expansion
dd <- data.frame(recruitment = "b", scenario = "s", engine = "m", trial = rep(1:2, 2), basket = rep(c("A", "B"), each = 2),
                 row = 1, col = rep(1:2, each = 2), p_true = rep(c(0.1, 0.3), each = 2), null = rep(c(TRUE, FALSE), each = 2),
                 reject = c(FALSE, TRUE, TRUE, FALSE), stopped = c(TRUE, FALSE, FALSE, TRUE), open = FALSE,
                 n = c(5, 30, 20, 12), time = 1, post_mean = 0.2, cover = TRUE, pex = NA, prior_mean = NA, logE = 0, rhat = NA)
dd$n_decision <- c(5, 10, 12, 12)
dd$n_expansion <- dd$n - dd$n_decision
dd$expanded <- dd$n_expansion > 0
dd$expansion_triggered <- dd$expanded
dd$time_close <- dd$time
dd$closed_scheduled <- FALSE
sp <- summarise_platform(dd, n_stage1 = 10)
check("summarise_platform: type II = 1 - power; per-cohort total N; expansion after rejection",
      abs(sp$typeII_basket_mean - 0.5) < 1e-12 && sp$n_null_mean == 17.5 && sp$n_active_mean == 16 &&
        sp$expanded_null == 0.5 && sp$expanded_active == 0.5 && sp$futility_null == 0.5, "")
st2 <- summarise_trials(dd)
check("summarise_trials: patients in null and in active cohorts", all(st2$N_null == c(5, 30)) && all(st2$N_active == c(20, 12)))
