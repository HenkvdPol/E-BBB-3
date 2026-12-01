## Figure of the eleven scenarios for presentation.tex (true response rate per basket on the 4 x 3 grid)
## Run from the repository folder: Rscript Additional_files/presentation/figures/make_scenarios.R
source("setting.R")
library(ggplot2)
d <- do.call(rbind, lapply(names(Scenario), function(s) data.frame(scenario = s, row = rep(1:4, each = 3), col = rep(1:3, 4), p = Scenario[[s]])))
d$scenario <- factor(d$scenario, levels = names(Scenario), labels = sprintf("%d. %s", seq_along(Scenario), names(Scenario)))
d$active <- d$p > p0 + 1e-12
p <- ggplot(d, aes(col, row)) +
  geom_tile(aes(fill = p), colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", p), colour = p > 0.32), size = 1.45, fontface = ifelse(d$active, "bold", "plain")) +
  scale_fill_gradient(low = "#EAF2F3", high = "#0F4C5C", limits = c(0, 0.6), name = "true response rate") +
  scale_colour_manual(values = c("FALSE" = "#1F2A37", "TRUE" = "white"), guide = "none") +
  scale_y_reverse(breaks = 1:4, labels = paste0("T", 1:4)) +
  scale_x_continuous(breaks = 1:3, labels = paste0("B", 1:3)) +
  facet_wrap(~ scenario, ncol = 6, labeller = label_wrap_gen(12)) +
  coord_equal() + labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 6, hjust = 0, vjust = 0, margin = margin(b = 2)),
        strip.clip = "off", panel.spacing.x = unit(0.35, "cm"), panel.spacing.y = unit(0.2, "cm"),
        legend.position = "bottom", legend.key.width = unit(1.0, "cm"), legend.key.height = unit(0.25, "cm"), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(2, 2, 2, 2), axis.text = element_text(size = 5, colour = "grey40"))
# Sized for the slide (12.2 x 6.6 cm), so the text appears at its point size
ggsave("Additional_files/presentation/figures/scenarios.pdf", p, width = 12.2, height = 6.6, units = "cm", bg = "white")
