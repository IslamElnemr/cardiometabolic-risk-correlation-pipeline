# ==============================================================================
# 01_statistical_analysis.R
# Tables 1-8: baseline description, comparisons across cardiovascular risk
# categories, Dunn post hoc tests, Spearman correlations with Benjamini-Hochberg
# adjustment, albuminuria comparison, sex-stratified bootstrap correlations and
# a sensitivity analysis excluding severe renal target-organ damage.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(boot)
})
source(file.path("R", "utils_stats.R"))
dir.create(file.path("output", "tables"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_t2dm_cardiometabolic_n387.csv"))
dat$SCORE2D_category <- factor(dat$SCORE2D_category, levels = c("Low", "Moderate", "High", "Very high"))
dat$Sex <- factor(dat$Sex, levels = c("Female", "Male"))
dat$Smoking_status <- factor(dat$Smoking_status, levels = c("Never", "Former", "Current"))

risk <- "SCORE2_Diabetes_percent"
indices <- c(AIP = "AIP", TyG = "TyG_index", `TyG-BMI` = "TyG_BMI", CMI = "CMI")

continuous_vars <- c(
  "Age (years)" = "Age_years", "Height (cm)" = "Height_cm", "Weight (kg)" = "Weight_kg",
  "BMI (kg/m2)" = "BMI_kg_m2", "Waist (cm)" = "Waist_cm", "WHtR" = "WHtR",
  "SBP (mmHg)" = "SBP_mmHg", "DBP (mmHg)" = "DBP_mmHg",
  "Diabetes duration (years)" = "T2DM_duration_years", "HbA1c (%)" = "HbA1c_percent",
  "FPG (mg/dL)" = "FPG_mg_dL", "Total cholesterol (mg/dL)" = "Total_cholesterol_mg_dL",
  "Triglycerides (mg/dL)" = "Triglycerides_mg_dL", "HDL-C (mg/dL)" = "HDL_C_mg_dL",
  "LDL-C (mg/dL)" = "LDL_C_mg_dL", "Urea (mg/dL)" = "Urea_mg_dL",
  "Creatinine (mg/dL)" = "Serum_creatinine_mg_dL", "eGFR (mL/min/1.73 m2)" = "eGFR_mL_min_1_73m2",
  "Urine ACR (mg/g)" = "Urine_ACR_mg_g"
)

# Normality screen decides mean +/- SD versus median (IQR)
is_normal <- sapply(continuous_vars, function(v) shapiro.test(dat[[v]])$p.value >= 0.05)

# ---- Table 1: baseline characteristics ---------------------------------------
t1 <- data.frame(
  Variable = names(continuous_vars),
  Summary = mapply(function(v, nrm) if (nrm) mean_sd(dat[[v]], 2) else median_iqr(dat[[v]], 2),
                   continuous_vars, is_normal),
  Statistic = ifelse(is_normal, "Mean ± SD", "Median (IQR)")
)
cat_rows <- rbind(
  data.frame(Variable = paste0("Sex: ", levels(dat$Sex)),
             Summary = sapply(levels(dat$Sex), function(l) n_pct(dat$Sex, l)), Statistic = "n (%)"),
  data.frame(Variable = paste0("Smoking: ", levels(dat$Smoking_status)),
             Summary = sapply(levels(dat$Smoking_status), function(l) n_pct(dat$Smoking_status, l)),
             Statistic = "n (%)"),
  data.frame(Variable = paste0("Albuminuria: ", sort(unique(dat$Albuminuria_category))),
             Summary = sapply(sort(unique(dat$Albuminuria_category)), function(l) n_pct(dat$Albuminuria_category, l)),
             Statistic = "n (%)")
)
save_table(rbind(t1, cat_rows), "Table1_baseline_characteristics")

# ---- Table 2: characteristics by risk category (Kruskal-Wallis / Fisher) ------
t2 <- lapply(names(continuous_vars), function(lab) {
  v <- continuous_vars[[lab]]
  by_grp <- tapply(dat[[v]], dat$SCORE2D_category, median_iqr, d = 2)
  data.frame(Variable = lab, t(by_grp), P_value = fmt_p(kruskal.test(dat[[v]] ~ dat$SCORE2D_category)$p.value),
             Test = "Kruskal-Wallis", check.names = FALSE)
})
t2 <- do.call(rbind, t2)
for (cv in c("Sex", "Smoking_status", "Albuminuria_category")) {
  tab <- table(dat[[cv]], dat$SCORE2D_category)
  set.seed(2026)
  p <- fisher.test(tab, simulate.p.value = TRUE, B = 20000)$p.value
  rows <- t(apply(tab, 1, function(r) sprintf("%d (%.1f%%)", r, 100 * r / colSums(tab))))
  colnames(rows) <- levels(dat$SCORE2D_category)
  t2 <- rbind(t2, data.frame(Variable = paste0(cv, ": ", rownames(tab)), rows,
                             P_value = c(fmt_p(p), rep("", nrow(tab) - 1)),
                             Test = c("Fisher (Monte Carlo)", rep("", nrow(tab) - 1)), check.names = FALSE))
}
save_table(t2, "Table2_characteristics_by_risk_category")

# ---- Table 3: distribution of risk categories (exact 95% CI) -----------------
t3 <- as.data.frame(table(Category = dat$SCORE2D_category))
t3 <- t3 %>% rowwise() %>%
  mutate(Percent = round(100 * Freq / nrow(dat), 1),
         CI_lower = round(100 * binom.test(Freq, nrow(dat))$conf.int[1], 1),
         CI_upper = round(100 * binom.test(Freq, nrow(dat))$conf.int[2], 1)) %>% ungroup()
save_table(as.data.frame(t3), "Table3_risk_category_distribution")

# ---- Table 4: metabolic indices by risk category + Dunn (BH) ------------------
t4 <- lapply(names(indices), function(lab) {
  v <- indices[[lab]]
  kw <- kruskal.test(dat[[v]] ~ dat$SCORE2D_category)
  dn <- dunn_test(dat[[v]], dat$SCORE2D_category, "BH")
  eps2 <- (kw$statistic - length(levels(dat$SCORE2D_category)) + 1) / (nrow(dat) - length(levels(dat$SCORE2D_category)))
  list(
    summary = data.frame(Index = lab, t(tapply(dat[[v]], dat$SCORE2D_category, median_iqr, d = 3)),
                         H = round(kw$statistic, 2), Epsilon_squared = round(eps2, 3),
                         P_value = fmt_p(kw$p.value), check.names = FALSE),
    posthoc = data.frame(Index = lab, dn[, c("Comparison", "Z")], P_BH = fmt_p(dn$P_adjusted))
  )
})
save_table(do.call(rbind, lapply(t4, `[[`, "summary")), "Table4_indices_by_risk_category")
ph <- do.call(rbind, lapply(t4, `[[`, "posthoc")); ph$Z <- round(ph$Z, 3)
save_table(ph, "Table4B_dunn_posthoc_BH")

# ---- Table 5: Spearman correlations with continuous risk (BH) ----------------
spearman_ci <- function(x, y, conf = 0.95) {
  r <- cor(x, y, method = "spearman"); n <- length(x)
  se <- sqrt((1 + r^2 / 2) / (n - 3))  # Bonett-Wright standard error
  z <- atanh(r) + c(-1, 1) * qnorm(1 - (1 - conf) / 2) * se
  c(r, tanh(z))
}
t5 <- do.call(rbind, lapply(names(indices), function(lab) {
  ci <- spearman_ci(dat[[indices[[lab]]]], dat[[risk]])
  p <- suppressWarnings(cor.test(dat[[indices[[lab]]]], dat[[risk]], method = "spearman", exact = FALSE)$p.value)
  data.frame(Index = lab, Rho = round(ci[1], 3), CI_lower = round(ci[2], 3), CI_upper = round(ci[3], 3), P_raw = p)
}))
t5$P_BH <- fmt_p(p.adjust(t5$P_raw, "BH")); t5$P_raw <- fmt_p(t5$P_raw)
save_table(t5, "Table5_spearman_indices_vs_risk")

# ---- Table 6: risk according to albuminuria category -------------------------
alb <- droplevels(factor(dat$Albuminuria_category))
wt <- wilcox.test(dat[[risk]] ~ alb, exact = FALSE)
n1 <- sum(alb == levels(alb)[1]); n2 <- sum(alb == levels(alb)[2])
rrb <- 1 - 2 * wt$statistic / (n1 * n2)
idx_p <- sapply(indices, function(v) wilcox.test(dat[[v]] ~ alb, exact = FALSE)$p.value)
t6 <- data.frame(
  Variable = c("Estimated 10-year risk (%)", names(indices)),
  rbind(tapply(dat[[risk]], alb, median_iqr, d = 2),
        t(sapply(indices, function(v) tapply(dat[[v]], alb, median_iqr, d = 3)))),
  P_value = c(fmt_p(wt$p.value), fmt_p(idx_p)),
  P_BH_indices = c("", fmt_p(p.adjust(idx_p, "BH"))),
  check.names = FALSE
)
save_table(t6, "Table6_risk_by_albuminuria")
set.seed(2026)
alb_fisher <- fisher.test(table(alb, dat$SCORE2D_category), simulate.p.value = TRUE, B = 20000)
save_table(data.frame(Test = c("Wilcoxon rank-sum (risk %)", "Rank-biserial r", "Fisher (risk category x albuminuria)"),
                      Value = c(round(wt$statistic, 1), round(rrb, 3), NA),
                      P_value = c(fmt_p(wt$p.value), "", fmt_p(alb_fisher$p.value))),
           "Table6B_albuminuria_tests")

# ---- Table 7: sex-stratified correlations with bootstrap CIs -----------------
boot_diff <- function(d, i, v) {
  dd <- d[i, ]
  rf <- cor(dd[[v]][dd$Sex == "Female"], dd[[risk]][dd$Sex == "Female"], method = "spearman")
  rm <- cor(dd[[v]][dd$Sex == "Male"], dd[[risk]][dd$Sex == "Male"], method = "spearman")
  c(rf, rm, rm - rf)
}
t7 <- do.call(rbind, lapply(names(indices), function(lab) {
  set.seed(2026)
  b <- boot(dat, boot_diff, R = 2000, strata = dat$Sex, v = indices[[lab]])
  ci <- sapply(1:3, function(k) boot.ci(b, type = "perc", index = k)$percent[4:5])
  p_diff <- 2 * min(mean(b$t[, 3] <= 0), mean(b$t[, 3] >= 0))
  data.frame(Index = lab,
             Female_rho = sprintf("%.3f (%.3f to %.3f)", b$t0[1], ci[1, 1], ci[2, 1]),
             Male_rho = sprintf("%.3f (%.3f to %.3f)", b$t0[2], ci[1, 2], ci[2, 2]),
             Difference_M_minus_F = sprintf("%.3f (%.3f to %.3f)", b$t0[3], ci[1, 3], ci[2, 3]),
             P_difference = fmt_p(max(p_diff, 1 / 2000)))
}))
save_table(t7, "Table7_sex_stratified_bootstrap")

# ---- Table 8: sensitivity analysis excluding severe renal target-organ damage --
# Severe renal TOD: eGFR < 45, or eGFR 45-59 with ACR 30-300 mg/g, or ACR > 300 mg/g
tod <- with(dat, eGFR_mL_min_1_73m2 < 45 |
              (eGFR_mL_min_1_73m2 < 60 & Urine_ACR_mg_g >= 30 & Urine_ACR_mg_g <= 300) |
              Urine_ACR_mg_g > 300)
sens <- dat[!tod, ]
t8 <- do.call(rbind, lapply(names(indices), function(lab) {
  ci <- spearman_ci(sens[[indices[[lab]]]], sens[[risk]])
  p <- suppressWarnings(cor.test(sens[[indices[[lab]]]], sens[[risk]], method = "spearman", exact = FALSE)$p.value)
  data.frame(Index = lab, N = nrow(sens), Rho = round(ci[1], 3), CI_lower = round(ci[2], 3),
             CI_upper = round(ci[3], 3), P_raw = p)
}))
t8$P_BH <- fmt_p(p.adjust(t8$P_raw, "BH")); t8$P_raw <- fmt_p(t8$P_raw)
save_table(t8, "Table8_sensitivity_excluding_severe_TOD")

message("Tables written to output/tables (", sum(tod), " participants flagged with severe renal TOD).")
