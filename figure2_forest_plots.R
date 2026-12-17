# ============================================================
# Figure 2: Forest plots for rs2071225 association with PD risk
# 6-panel figure: All / Males / Females x No proxy / With proxy
# Requires: metafor, png (base R)
# ============================================================

library(metafor)

# ---- Data (same as meta_analysis_rs2071225_PD.R) ----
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

panel_titles <- list(
  ALL_noproxy      = "All | No proxy",
  ALL_withproxy    = "All | With proxy",
  MALES_noproxy    = "Males | No proxy",
  MALES_withproxy  = "Males | With proxy",
  FEMALES_noproxy  = "Females | No proxy",
  FEMALES_withproxy = "Females | With proxy"
)

panel_labels <- c("A", "B", "C", "D", "E", "F")

# ---- Generate one PNG per panel ----
dir.create("forest_panels", showWarnings = FALSE)

for (i in seq_along(strata_list)) {
  name  <- names(strata_list)[i]
  df    <- strata_list[[name]]
  df$logOR <- log(df$OR)

  res <- rma(yi = logOR, sei = SE, data = df, method = "FE")

  outfile <- file.path("forest_panels", paste0(panel_labels[i], "_", name, ".png"))
  png(outfile, width = 2400, height = 1800, res = 300)

  forest(res,
         slab     = df$cohort,
         atransf  = exp,
         refline  = 0,
         xlab     = "Odds Ratio (log scale)",
         xlim     = c(-2.5, 4),
         alim     = c(log(0.5), log(5)),
         at       = log(c(0.5, 1, 2, 3, 5)),
         clim     = c(log(0.5), log(5)),
         main     = panel_titles[[name]],
         header   = c("Study", "OR [95% CI]"),
         digits   = 2,
         efac     = c(1, 1.5),
         cex      = 0.9)

  dev.off()
  cat(sprintf("Saved: %s\n", outfile))
}

cat("\nAll panels saved to forest_panels/\n")
cat("Merge panels A+B, C+D, E+F into Figure 2 using ImageMagick or Python.\n")
