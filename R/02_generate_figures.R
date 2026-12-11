# ==============================================================================
# 02_generate_figures.R
# 300-dpi figures: risk-category distribution, metabolic indices by category,
# index-risk scatterplots and risk by albuminuria category.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
dir.create(file.path("output", "figures"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_t2dm_cardiometabolic_n387.csv"))
dat$SCORE2D_category <- factor(dat$SCORE2D_category, levels = c("Low", "Moderate", "High", "Very high"))
risk_cols <- c(Low = "#009E73", Moderate = "#F0E442", High = "#E69F00", `Very high` = "#D55E00")
theme_set(theme_classic(base_size = 12))

# ---- Figure 1: risk category distribution ------------------------------------
f1_data <- dat %>% count(SCORE2D_category) %>% mutate(pct = n / sum(n))
f1 <- ggplot(f1_data, aes(SCORE2D_category, pct, fill = SCORE2D_category)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%d (%.1f%%)", n, 100 * pct)), vjust = -0.4, size = 3.8) +
  scale_fill_manual(values = risk_cols, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Estimated 10-year cardiovascular risk category", y = "Participants (%)")
ggsave(file.path("output", "figures", "Figure1_risk_category_distribution.png"), f1, width = 7, height = 5, dpi = 300)

# ---- Figure 2: metabolic indices by risk category ----------------------------
long <- dat %>%
  select(SCORE2D_category, AIP, TyG = TyG_index, `TyG-BMI` = TyG_BMI, CMI) %>%
  pivot_longer(-SCORE2D_category, names_to = "Index", values_to = "Value") %>%
  mutate(Index = factor(Index, levels = c("AIP", "TyG", "TyG-BMI", "CMI")))
f2 <- ggplot(long, aes(SCORE2D_category, Value, fill = SCORE2D_category)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.4) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.35) +
  facet_wrap(~Index, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = risk_cols, guide = "none") +
  labs(x = "Risk category", y = "Index value") +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path("output", "figures", "Figure2_indices_by_risk_category.png"), f2, width = 9, height = 7, dpi = 300)

# ---- Figure 3: scatterplots of indices against continuous risk ----------------
scatter_panel <- function(v, lab) {
  rho <- cor(dat[[v]], dat$SCORE2_Diabetes_percent, method = "spearman")
  ggplot(dat, aes(.data[[v]], SCORE2_Diabetes_percent)) +
    geom_point(size = 1, alpha = 0.45, colour = "#0072B2") +
    geom_smooth(method = "loess", formula = y ~ x, colour = "black", linewidth = 0.7, se = TRUE) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, label = sprintf("rho = %.2f", rho)) +
    labs(x = lab, y = "10-year risk (%)")
}
f3 <- (scatter_panel("AIP", "AIP") + scatter_panel("TyG_index", "TyG index")) /
  (scatter_panel("TyG_BMI", "TyG-BMI") + scatter_panel("CMI", "CMI")) +
  plot_annotation(tag_levels = "A")
ggsave(file.path("output", "figures", "Figure3_index_risk_correlations.png"), f3, width = 9, height = 8, dpi = 300)

# ---- Figure 4: risk by albuminuria category ----------------------------------
f4 <- ggplot(dat, aes(Albuminuria_category, SCORE2_Diabetes_percent, fill = Albuminuria_category)) +
  geom_boxplot(width = 0.5, outlier.shape = 21, outlier.fill = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#CC79A7"), guide = "none") +
  labs(x = "Albuminuria category", y = "Estimated 10-year risk (%)")
ggsave(file.path("output", "figures", "Figure4_risk_by_albuminuria.png"), f4, width = 6, height = 5, dpi = 300)

message("Figures written to output/figures")
