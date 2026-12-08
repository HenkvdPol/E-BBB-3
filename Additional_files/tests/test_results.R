## Saving and combining the results (combine_results, summarise_trials) and create_plots.R.
p0 <- 0.1; p1 <- 0.3; grid <- theta_grid(p0)

## Two small cells written as simulate.R does (data frame 'Result' per file)
tmp <- tempfile("results_test_"); dir.create(file.path(tmp, "Result", "test", "cells"), recursive = TRUE)
lay <- grid_layout(2, 2)
design <- complete_design(list(layout = lay, n_max = 10, rate = rep(1, 4), entry = rep(0, 4), look_every = 5,
                               alpha = 0.05, futility = "none"))
cells <- expand.grid(scenario = c("null", "mixed"), engine = c("no borrowing", "power, equal"), stringsAsFactors = FALSE)
p_sc <- list(null = rep(p0, 4), mixed = c(p1, p0, p1, p0))
files <- character(0)
for (i in seq_len(nrow(cells))) {
  eng <- if (cells$engine[i] == "no borrowing") engine_ebbb(grid, lay, "no borrowing") else engine_ebbb(grid, lay, "power", w_row = 0.5, w_col = 0.5)
  Result <- simulate_trials(p_sc[[cells$scenario[i]]], design, eng, n_sim = 6, seed = 10 + match(cells$scenario[i], names(p_sc)))
  Result$recruitment <- "balanced"; Result$scenario <- cells$scenario[i]; Result$engine <- cells$engine[i]
  Result$horizon <- "test"; Result$Simulation <- i; Result$seconds <- 0
  files[i] <- file.path(tmp, "Result", "test", "cells", sprintf("sim-6-1-%d.Rdata", i))
  save(Result, file = files[i])
}

d <- combine_results(files, c("null", "mixed"), c("no borrowing", "power, equal"))
check("combine_results: all rows of all cells", nrow(d) == 4 * 6 * 4)
check("combine_results: text columns are factors in the order of the settings",
      is.factor(d$scenario) && identical(levels(d$scenario), c("null", "mixed")) &&
      identical(levels(d$engine), c("no borrowing", "power, equal")) && is.factor(d$basket))

tr <- summarise_trials(d)
check("summarise_trials: one row per cell and trial", nrow(tr) == 4 * 6)
pl <- summarise_platform(d)
m <- merge(aggregate(cbind(fwer = false_rej > 0, N = N) ~ recruitment + scenario + engine, tr, mean), pl,
           by = c("recruitment", "scenario", "engine"))
check("summarise_trials agrees with summarise_platform (FWER, mean sample size)",
      isTRUE(all.equal(m$fwer, m$FWER)) && isTRUE(all.equal(m$N, m$N_mean)))
check("summarise_platform: per-basket type I error with factor baskets (only the null baskets)",
      all(!is.na(pl$typeI_basket_max[pl$scenario == "mixed"])))
check("summarise_trials: rejections + missed = active baskets",
      all(tr$true_rej + tr$missed == tr$n_active) && all(tr$n_null + tr$n_active == 4))
x <- d[d$scenario == "mixed" & d$engine == "power, equal" & d$trial == 3, ]
y <- tr[tr$scenario == "mixed" & tr$engine == "power, equal" & tr$trial == 3, ]
check("summarise_trials: counts of one trial by hand",
      y$false_rej == sum(x$reject & x$null) && y$true_rej == sum(x$reject & !x$null) && y$N == sum(x$n) &&
      y$duration == max(x$time))

## create_plots.R end to end on the two cells (needs ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  for (f in c("setting.R", "additional_functions.R", "create_plots.R")) file.copy(file.path(root, f), tmp)
  # settings of the small test: scenario and model names of the two cells
  cat("\nScenario <- list('null' = rep(p0, 4), 'mixed' = c(p1, p0, p1, p0))\nModels <- c('no borrowing', 'power, equal')\n",
      file = file.path(tmp, "setting.R"), append = TRUE)
  owd <- setwd(tmp); status <- system2(file.path(R.home("bin"), "Rscript"), c("create_plots.R", "test"), stdout = FALSE, stderr = FALSE); setwd(owd)
  figs <- list.files(file.path(tmp, "Result", "test", "Figures"))
  tabs <- list.files(file.path(tmp, "Result", "test", "Tables"))
  check("create_plots.R: main, basket, sample-size and trade-off figures (.png and .pdf) and the tables (.csv and .tex)",
        status == 0 && all(c("fig_main_balanced.png", "fig_main_balanced.pdf", "fig_baskets_balanced.png",
                             "fig_baskets_balanced.pdf", "fig_samplesize_balanced.png", "fig_samplesize_balanced.pdf",
                             "fig_tradeoff_balanced.png", "fig_tradeoff_balanced.pdf") %in% figs) &&
          all(c("table_balanced.csv", "table_balanced.tex", "samplesize_balanced.csv", "statistics_balanced.csv") %in% tabs),
        paste(length(figs), "figures,", length(tabs), "tables"))
  if (file.exists(file.path(tmp, "Result", "test", "Tables", "table_balanced.csv"))) {
    tb <- read.csv(file.path(tmp, "Result", "test", "Tables", "table_balanced.csv"))
    x <- tr[tr$scenario == "mixed" & tr$engine == "power, equal", ]
    row <- tb[tb$scenario == "mixed" & tb$model == "E-value | Power prior: cancer type + therapy", ]
    pw <- x$true_rej / x$n_active
    check("table: mean power and its interval (mean +/- 2 SE over the trials)",
          isTRUE(all.equal(row$power_pct, 100 * mean(pw))) &&
            isTRUE(all.equal(row$power_hi, min(100, 100 * (mean(pw) + 2 * sd(pw) / sqrt(length(pw)))))) &&
            row$type == "e-value" &&
            isTRUE(all.equal(row$typeII_pct, 100 - row$power_pct)) &&
            isTRUE(all.equal(row$n_active, mean(x$N_active / x$n_active))) &&
            isTRUE(all.equal(row$n_null, mean(x$N_null / x$n_null))))
    check("table: no power for a scenario without active baskets", all(is.na(tb$power_pct[tb$scenario == "null"])))
    stt <- read.csv(file.path(tmp, "Result", "test", "Tables", "statistics_balanced.csv"))
    check("main table without FWER; the FWER is kept in statistics_<recruitment>.csv",
          !any(grepl("FWER", names(tb))) && "FWER" %in% names(stt) && !any(grepl("FWER", readLines(file.path(tmp, "Result", "test", "Tables", "table_balanced.tex")))))
  }
  check("create_plots.R: reading legacy cells does not create or replace a combined result",
        !file.exists(file.path(tmp, "Result", "test", "results.Rdata")))

  # A requested legacy R/seed must win over an unrelated combined file.
  # Keep a deliberately different combined result and verify both selection and preservation.
  Results <- d
  Results$n <- 999L
  combined <- file.path(tmp, "Result", "test", "results.Rdata")
  save(Results, file = combined)
  original_md5 <- unname(tools::md5sum(combined))
  owd <- setwd(tmp)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("create_plots.R", "test", "6", "1"), stdout = FALSE, stderr = FALSE)
  setwd(owd)
  tb <- read.csv(file.path(tmp, "Result", "test", "Tables", "statistics_balanced.csv"))
  expected_N <- aggregate(N ~ scenario + engine, tr, mean)
  row <- tb[tb$scenario == "mixed" & tb$model == "E-value | Power prior: cancer type + therapy", ]
  expected <- expected_N$N[expected_N$scenario == "mixed" & expected_N$engine == "power, equal"]
  check("legacy plot R/seed selectors use matching cells even when a combined result exists",
        status == 0 && isTRUE(all.equal(row$N, expected)))
  check("explicit legacy cell selection preserves the existing combined result",
        identical(unname(tools::md5sum(combined)), original_md5))

  owd <- setwd(tmp)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("create_plots.R", "test", "6", "999"), stdout = FALSE, stderr = FALSE)
  setwd(owd)
  check("legacy plot R/seed selectors fail when matching cells are absent",
        status != 0 && identical(unname(tools::md5sum(combined)), original_md5))
} else {
  skip("create_plots.R end to end", "ggplot2 not installed")
}
unlink(tmp, recursive = TRUE)
