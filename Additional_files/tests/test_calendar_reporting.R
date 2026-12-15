## Primary decisions, expansion and total recruitment must remain separate.
## Hand fixture: four platform trials, two correlated null cohorts and one active.
d <- data.frame(
  recruitment = "balanced", scenario = "calendar fixture", engine = "no borrowing",
  trial = rep(1:4, 3), basket = rep(c("A", "B", "C"), each = 4),
  row = 1, col = rep(1:3, each = 4), entry = 0,
  p_true = rep(c(0.1, 0.1, 0.3), each = 4),
  null = rep(c(TRUE, TRUE, FALSE), each = 4),
  reject = as.logical(c(0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 0, 1)),
  stopped = FALSE, open = FALSE,
  n_decision = c(5, 10, 15, 20, 10, 20, 30, 40, 12, 20, 25, 30),
  n_expansion = c(0, 6, 8, 0, 0, 0, 9, 10, 0, 7, 0, 11),
  post_mean = 0.2, cover = TRUE, pex = NA_real_, prior_mean = NA_real_,
  logE = 0, rhat = NA_real_
)
d$n <- d$n_decision + d$n_expansion
d$time <- d$n_decision
d$time_close <- d$time + d$n_expansion / 2
d$expanded <- TRUE  # A stale/precomputed flag must not override actual expansion N.
d$expansion_triggered <- d$reject
d$closed_scheduled <- seq_len(nrow(d)) %in% c(4, 8, 9, 11)
near <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-12))

tr <- summarise_trials(d)
pl <- summarise_platform(d, n_stage1 = 10)
ba <- summarise_baskets(d, n_stage1 = 10)
check("calendar reporting: total N decomposes into primary and expansion patients",
      all(tr$N == tr$N_decision + tr$N_expansion) &&
        near(pl$N_decision_mean, 59.25) && near(pl$N_expansion_mean, 12.75) && near(pl$N_mean, 72))
check("calendar reporting: sample size by null/active status uses every trial",
      near(pl$n_decision_null_mean, 18.75) && near(pl$n_expansion_null_mean, 4.125) &&
        near(pl$n_null_mean, 22.875) && near(pl$n_decision_active_mean, 21.75) &&
        near(pl$n_expansion_active_mean, 4.5) && near(pl$n_active_mean, 26.25))
check("calendar reporting: errors remain tied to the primary decisions",
      near(pl$typeI_basket_mean, 0.5) && near(pl$power_basket_mean, 0.75) &&
        near(pl$typeII_basket_mean, 0.25) && near(pl$FWER, 0.75))
check("calendar reporting: primary error SE accounts for correlated cohorts",
      near(pl$typeI_basket_mean_se, sqrt(1 / 24)) && near(pl$power_basket_mean_se, 0.25))
check("calendar reporting: expansion trigger differs from actual recruitment",
      near(pl$expansion_triggered_active, 0.75) && near(pl$expanded_active, 0.5) &&
        near(pl$expanded_null, 0.5))
check("calendar reporting: phase-specific sample-size SE is over platform trials",
      near(pl$n_decision_null_mean_se, sqrt(23.4375)) &&
        near(pl$n_expansion_active_mean_se, sqrt(89 / 12)))
check("calendar reporting: duration includes post-decision recruitment",
      all(tr$duration >= tr$decision_duration) && any(tr$duration > tr$decision_duration) &&
        pl$duration > pl$decision_duration)
check("calendar reporting: cohort means also decompose into the three phases",
      all(abs(ba$n_mean - ba$n_decision_mean - ba$n_expansion_mean) < 1e-12) &&
        near(ba$expanded[ba$basket == "C"], 0.5))

## Historical records have no expansion phase. An old N > n1 flag is not one.
legacy <- d
legacy[, c("n_decision", "n_expansion", "time_close", "expansion_triggered", "closed_scheduled")] <- NULL
legacy$expanded <- legacy$n > 10
old <- reporting_columns(legacy, n_stage1 = 10)
old_summary <- summarise_platform(legacy, n_stage1 = 10)
check("calendar reporting: historical continuation is never relabeled expansion",
      all(is.na(old$expanded)) && all(is.na(old$n_expansion)) &&
        all(old$continued_past_stage1 == (legacy$n > 10)) &&
        is.na(old_summary$expanded_null) && is.na(old_summary$expanded_active))
check("calendar reporting: historical decision and total N remain unchanged",
      all(old$n_decision == legacy$n) && all(old$time_close == legacy$time))

## Load the pure plotting-summary functions without executing top-level plotting.
pe <- new.env(parent = environment())
exprs <- parse(file.path(root, "create_plots.R"))
for(nm in c("mean_se", "summary_cell", "table_summary", "table_samplesize", "note_methods", "write_tex")){
  found <- vapply(exprs, function(e){
    is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]]) &&
      identical(as.character(e[[2]]), nm)
  }, logical(1))
  stopifnot(sum(found) == 1L)
  eval(exprs[[which(found)]], envir = pe)
}
sm <- pe$summary_cell(tr)
pe$Summary <- sm
pe$z_se <- 2
pe$model_labels <- c("no borrowing" = "E-value | No borrowing")
pe$horizon <- "fixed"
tab <- pe$table_summary("balanced")
required <- c("n_null", "n_active", "n_decision_null", "n_decision_active",
              "n_expansion_null", "n_expansion_active", "n_decision_null_lo", "n_expansion_active_hi")
check("calendar reporting: main table contains all sample-size phases and no FWER",
      all(required %in% names(tab)) && !any(grepl("FWER", names(tab), fixed = TRUE)))
check("calendar reporting: plot summaries agree with platform CSV quantities",
      near(sm$typeI, pl$typeI_basket_mean) && near(sm$typeI_se, pl$typeI_basket_mean_se) &&
        near(sm$power, pl$power_basket_mean) && near(sm$FWER, pl$FWER) &&
        near(sm$n_decision_null, pl$n_decision_null_mean) &&
        near(sm$n_expansion_active, pl$n_expansion_active_mean) &&
        near(sm$n_active, pl$n_active_mean))
check("calendar reporting: table intervals use the correct phase SE",
      near(tab$n_decision_null_lo, 18.75 - 2 * sqrt(23.4375)) &&
        near(tab$n_expansion_active_hi, 4.5 + 2 * sqrt(89 / 12)) &&
        near(tab$typeII_lo, 100 - tab$power_hi))

pe$Baskets <- ba
pe$Baskets$n <- ba$n_mean
pe$Baskets$n_decision <- ba$n_decision_mean
pe$Baskets$n_expansion <- ba$n_expansion_mean
pe$models_in <- "no borrowing"
bt <- pe$table_samplesize("balanced")
check("calendar reporting: cohort export has primary, expansion and total counts",
      all(c("n_decision", "n_expansion", "n", "time_mean", "time_close_mean",
            "expansion_triggered", "closed_scheduled") %in% names(bt)) &&
        all(abs(bt$n - bt$n_decision - bt$n_expansion) < 1e-12))

tex_file <- tempfile(fileext = ".tex")
pe$write_tex(tab, tex_file, "balanced")
tex <- paste(readLines(tex_file), collapse = "\n")
check("calendar reporting: main TeX includes every phase and excludes FWER",
      grepl("Primary", tex, fixed = TRUE) && grepl("Expansion", tex, fixed = TRUE) &&
        grepl("Total", tex, fixed = TRUE) && !grepl("FWER", tex, fixed = TRUE))
unlink(tex_file)

pe$legacy_settings_unknown <- TRUE
old_note <- pe$note_methods("balanced")
check("calendar reporting: unknown legacy settings do not invent stopping rules",
      grepl("unavailable", old_note, fixed = TRUE) &&
        !grepl("futility E", old_note, fixed = TRUE) && !grepl("Analyses every", old_note, fixed = TRUE))
pe$legacy_settings_unknown <- FALSE
pe$alpha <- 0.05; pe$beta <- 0.2; pe$p1 <- 0.3; pe$n_max <- 30; pe$n_cap <- 150
pe$look_every <- 1; pe$futility_rule <- "evalue"; pe$Thresholds <- NULL
pe$Platform <- list(events = data.frame(),
                    expansion = list(enabled = TRUE, additional_n = 20, rate_multiplier = 2))
note <- pe$note_methods("balanced")
check("calendar reporting: captions describe expansion and only present methods",
      grepl("20 additional patients", note, fixed = TRUE) &&
        !grepl("Simon:", note, fixed = TRUE))

reverse_summary <- pe$summary_cell(summarise_trials(d[rev(seq_len(nrow(d))), ]))
fields <- c("typeI", "power", "typeII", "n_null", "n_active", "n_decision_null",
            "n_decision_active", "n_expansion_null", "n_expansion_active", "FWER")
check("calendar reporting: statistics are invariant to result row order",
      all(vapply(fields, function(nm) near(sm[[nm]], reverse_summary[[nm]]), logical(1))))

for(all_null in c(TRUE, FALSE)){
  x <- d
  x$null <- all_null
  q <- pe$summary_cell(summarise_trials(x))
  if(all_null){
    check("calendar reporting: all-null scenarios have undefined active metrics",
          is.na(q$power) && is.na(q$typeII) && is.na(q$n_decision_active) && is.na(q$n_expansion_active))
  }else{
    check("calendar reporting: all-active scenarios have undefined null metrics",
          is.na(q$typeI) && is.na(q$FWER) && is.na(q$n_decision_null) && is.na(q$n_expansion_null))
  }
}
