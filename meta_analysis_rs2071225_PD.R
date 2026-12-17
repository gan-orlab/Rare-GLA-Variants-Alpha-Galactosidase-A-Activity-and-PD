# ============================================================
# Meta-analysis of rs2071225 association with Parkinson's disease risk
# Fixed-effects inverse-variance meta-analysis using metafor
# Produces summary ORs for Table 1 and Figure 2
# ============================================================

library(metafor)

# ---- Data: per-cohort logistic regression results ----
# OR and SE on log scale, stratified by sex

strata_list <- list(

  ALL_noproxy = data.frame(
    cohort = c("McGill", "Columbia", "Pavlov", "Sheba", "AMP-PD", "UKBB"),
    OR     = c(0.9137,   0.8359,    1.768,   1.043,   0.9554,   1.0357),
    SE     = c(0.1623,   0.1889,    0.243,   0.1973,  0.0743,   0.0424)
  ),

  ALL_withproxy = data.frame(
    cohort = c("McGill", "Columbia", "Pavlov", "Sheba", "AMP-PD", "UKBB+proxies"),
    OR     = c(0.9137,   0.8359,    1.768,   1.043,   0.9554,   1.0528),
    SE     = c(0.1623,   0.1889,    0.243,   0.1973,  0.0743,   0.0174)
  ),

  MALES_noproxy = data.frame(
    cohort = c("McGill", "Columbia", "Pavlov", "Sheba", "AMP-PD", "UKBB"),
    OR     = c(0.6797,   0.9240,    2.386,   0.8547,  0.9470,   1.0506),
    SE     = c(0.2533,   0.4664,    0.5174,  0.3069,  0.0884,   0.0480)
  ),

  MALES_withproxy = data.frame(
    cohort = c("McGill", "Columbia", "Pavlov", "Sheba", "AMP-PD", "UKBB+proxies"),
    OR     = c(0.6797,   0.9240,    2.386,   0.8547,  0.9470,   1.0444),
    SE     = c(0.2533,   0.4664,    0.5174,  0.3069,  0.0884,   0.0220)
  ),

  FEMALES_noproxy = data.frame(
    cohort = c("McGill", "Columbia", "Pavlov", "Sheba", "AMP-PD", "UKBB"),
    OR     = c(1.118,    0.8175,    1.610,   1.117,   0.9593,   0.9878),
    SE     = c(0.2073,   0.2078,    0.2777,  0.2605,  0.1387,   0.0892)
  ),

  FEMALES_withproxy = data.frame(
    cohort = c("McGill", "Columbia", "Pavlov", "Sheba", "AMP-PD", "UKBB+proxies"),
    OR     = c(1.118,    0.8175,    1.610,   1.117,   0.9593,   1.0675),
    SE     = c(0.2073,   0.2078,    0.2777,  0.2605,  0.1387,   0.0288)
  )
)

# ---- Run fixed-effects meta-analysis for each stratum ----
cat("=== Fixed-effects meta-analysis results for rs2071225 ===\n\n")

results <- list()

for (name in names(strata_list)) {
  df <- strata_list[[name]]
  df$logOR <- log(df$OR)

  res <- rma(yi = logOR, sei = SE, data = df, method = "FE")
  results[[name]] <- res

  cat(sprintf("--- %s ---\n", name))
  cat(sprintf("  OR    = %.3f (95%% CI %.3f-%.3f)\n",
              exp(res$beta), exp(res$ci.lb), exp(res$ci.ub)))
  cat(sprintf("  P     = %.4g\n", res$pval))
  cat(sprintf("  I²    = %.1f%%\n", res$I2))
  cat(sprintf("  Q     = %.2f, df = %d, P_Q = %.4g\n\n",
              res$QE, res$k - 1, res$QEp))
}

# ---- Sensitivity analysis: exclude Pavlov ----
cat("\n=== Sensitivity analysis: excluding Pavlov cohort ===\n\n")

for (name in names(strata_list)) {
  df <- strata_list[[name]]
  df <- df[df$cohort != "Pavlov", ]
  df$logOR <- log(df$OR)

  res <- rma(yi = logOR, sei = SE, data = df, method = "FE")

  cat(sprintf("--- %s (excl. Pavlov) ---\n", name))
  cat(sprintf("  OR    = %.3f (95%% CI %.3f-%.3f)\n",
              exp(res$beta), exp(res$ci.lb), exp(res$ci.ub)))
  cat(sprintf("  P     = %.4g\n", res$pval))
  cat(sprintf("  I²    = %.1f%%\n\n", res$I2))
}
