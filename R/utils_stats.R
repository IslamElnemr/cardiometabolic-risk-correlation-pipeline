# ==============================================================================
# utils_stats.R
# Small, dependency-free helpers shared by the analysis scripts.
# ==============================================================================

fmt_p <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
}

mean_sd <- function(x, d = 1) {
  sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

median_iqr <- function(x, d = 1) {
  q <- quantile(x, c(.5, .25, .75), na.rm = TRUE)
  sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), q[1], q[2], q[3])
}

n_pct <- function(x, level) {
  n <- sum(x == level, na.rm = TRUE)
  sprintf("%d (%.1f%%)", n, 100 * n / sum(!is.na(x)))
}

# Dunn's post hoc test after Kruskal-Wallis, with tie correction
dunn_test <- function(x, g, p_adjust = "BH") {
  ok <- !is.na(x) & !is.na(g)
  x <- x[ok]; g <- droplevels(as.factor(g[ok]))
  N <- length(x); r <- rank(x)
  ties <- table(x); tie_term <- sum(ties^3 - ties) / (12 * (N - 1))
  mr <- tapply(r, g, mean); ni <- tapply(r, g, length)
  pairs <- utils::combn(levels(g), 2)
  res <- data.frame(
    Comparison = paste(pairs[1, ], "vs", pairs[2, ]),
    Z = apply(pairs, 2, function(p) {
      (mr[p[1]] - mr[p[2]]) /
        sqrt((N * (N + 1) / 12 - tie_term) * (1 / ni[p[1]] + 1 / ni[p[2]]))
    })
  )
  res$P_unadjusted <- 2 * stats::pnorm(-abs(res$Z))
  res$P_adjusted <- stats::p.adjust(res$P_unadjusted, method = p_adjust)
  res
}

save_table <- function(df, name) {
  utils::write.csv(df, file.path("output", "tables", paste0(name, ".csv")), row.names = FALSE)
  invisible(df)
}
