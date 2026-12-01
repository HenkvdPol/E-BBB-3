## Slide version of the trade-off figure for presentation.tex: mean power over active baskets
## against expected total sample size, one panel per scenario, larger text than fig_tradeoff.
## Run from the repository folder:
##   Rscript Additional_files/presentation/figures/make_tradeoff_slide.R <results.Rdata> [recruitment]
## e.g. Result/open/<run_id>/results.Rdata balanced  ->  Additional_files/presentation/figures/tradeoff_<recruitment>.pdf
args <- commandArgs(TRUE)
if (length(args) < 1) stop("give the path of results.Rdata")
rec <- if (length(args) >= 2) args[2] else "balanced"
source("setting.R"); source("additional_functions.R"); library(ggplot2)
e <- new.env(); load(args[1], envir = e); Results <- e$Results
Results$null <- Results$p_true <= p0 + 1e-12          # corrected null classification (additive T1-B1)
tr <- summarise_trials(Results[Results$recruitment == rec, ])
tr <- tr[tr$n_active > 0, ]
s <- aggregate(cbind(power = true_rej / n_active, N = N) ~ scenario + engine, tr, mean)
lab <- c("no borrowing" = "No borrowing", "power, equal" = "Power: tumour + biomarker", "power, column" = "Power: biomarker",
         "EX/NEX" = "EX/NEX: biomarker", "similarity" = "Similarity (JSD)", "two-way EX/NEX" = "Two-way EX/NEX",
         "oracle" = "Oracle (true rate)", "frequentist: binomial test" = "Frequentist: binomial test",
         "Bayesian: no borrowing" = "Bayesian: no borrowing", "Bayesian: EXNEX" = "Bayesian: EXNEX")
col <- c("no borrowing" = "#000000", "power, equal" = "#E69F00", "power, column" = "#56B4E9", "EX/NEX" = "#009E73",
         "similarity" = "#CC79A7", "two-way EX/NEX" = "#D55E00", "oracle" = "#999999", "frequentist: binomial test" = "#0072B2",
         "Bayesian: no borrowing" = "#882255", "Bayesian: EXNEX" = "#332288")
s$engine <- factor(s$engine, levels = intersect(Models, unique(as.character(s$engine))))
s$scenario <- factor(s$scenario, levels = names(Scenario))
p <- ggplot(s, aes(N, 100 * power, colour = engine)) +
  geom_point(size = 1.4) +
  scale_colour_manual(values = col, labels = lab, name = NULL) +
  facet_wrap(~ droplevels(scenario), ncol = 5, scales = "free", labeller = label_wrap_gen(24)) +
  labs(x = "expected total sample size", y = "power (%)") +
  guides(colour = guide_legend(nrow = 2)) +
  theme_bw(base_size = 7) +
  theme(legend.position = "top", legend.text = element_text(size = 6.5), strip.text = element_text(size = 6),
        panel.grid.minor = element_blank(), axis.text = element_text(size = 5), legend.key.size = unit(0.3, "cm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 4, 2, 2))
# Sized for the slide (13.6 x 6.2 cm), so the text appears at its point size
ggsave(sprintf("Additional_files/presentation/figures/tradeoff_%s.pdf", rec), p, width = 13.6, height = 6.2, units = "cm")
