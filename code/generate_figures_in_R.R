# ==============================================================================
# Reproducible R 4.6.2 Verification & Visual Cross-Check Script (v5.0.2)
# Title: Subunit and multi-epitope vaccines against carbapenem-resistant
#        Acinetobacter baumannii: a systematic review and meta-analysis
# Registration: PROSPERO CRD420261572661 | Zenodo: 10.5281/zenodo.24655513
# Note: Strictly uses base R (stats, graphics, grDevices) with zero external
#       package dependencies so verification runs out-of-the-box on R 4.6.2.
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args_all, value = TRUE)
if (length(script_flag) > 0) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_flag[1])))
} else {
  script_dir <- getwd()
}

data_dir <- normalizePath(file.path(script_dir, "..", "data"), mustWork = FALSE)
fig_dir  <- normalizePath(file.path(script_dir, "..", "figures"), mustWork = FALSE)
if (!file.exists(file.path(data_dir, "track1_experiment_level.csv"))) {
  # Fallback when invoked from supplementary_files_bundle
  data_dir <- normalizePath(script_dir, mustWork = TRUE)
  fig_dir  <- data_dir
}

# 1. Track 1: Preclinical Murine Challenge Meta-Analysis (k = 23 expts, N = 598 mice)
t1 <- read.csv(file.path(data_dir, "track1_experiment_level.csv"), stringsAsFactors = FALSE)
arms <- read.csv(file.path(data_dir, "track1_arm_level.csv"), stringsAsFactors = FALSE)
stopifnot(
  nrow(t1) == 23,
  nrow(arms) == 50,
  sum(t1$vaccinated_n) == 402,
  sum(t1$control_n) == 196,
  sum(t1$vaccinated_survivors) == 289,
  sum(t1$control_survivors) == 13
)

# Haldane-Anscombe +0.5 continuity correction on zero-cell 2x2 tables
ev <- t1$vaccinated_survivors
nv <- t1$vaccinated_n
ec <- t1$control_survivors
nc <- t1$control_n
zero_cell <- (ev == 0) | (ev == nv) | (ec == 0) | (ec == nc)

a <- ifelse(zero_cell, ev + 0.5, ev)
b <- ifelse(zero_cell, (nv - ev) + 0.5, nv - ev)
c_cell <- ifelse(zero_cell, ec + 0.5, ec)
d <- ifelse(zero_cell, (nc - ec) + 0.5, nc - ec)

lnRR <- log((a / (a + b)) / (c_cell / (c_cell + d)))
var_lnRR <- (1 / a) - (1 / (a + b)) + (1 / c_cell) - (1 / (c_cell + d))

# DerSimonian-Laird + HKSJ + Prediction Interval helper
dl_pool <- function(yi, vi) {
  k <- length(yi)
  wi <- 1 / vi
  mu_fe <- sum(wi * yi) / sum(wi)
  Q <- sum(wi * (yi - mu_fe)^2)
  C_val <- sum(wi) - sum(wi^2) / sum(wi)
  tau2 <- max(0, (Q - (k - 1)) / C_val)
  wi_re <- 1 / (vi + tau2)
  mu <- sum(wi_re * yi) / sum(wi_re)
  se_dl <- sqrt(1 / sum(wi_re))
  q_hksj <- sum(wi_re * (yi - mu)^2) / (k - 1)
  se_hksj <- se_dl * sqrt(max(1, q_hksj))
  tcrit <- qt(0.975, df = k - 1)
  tcrit_pi <- qt(0.975, df = k - 2)
  se_pi <- sqrt(tau2 + se_dl^2)
  I2 <- if (Q > 0) max(0, (Q - (k - 1)) / Q) * 100 else 0
  list(
    k = k, mu = mu, mu_fe = mu_fe, se_fe = sqrt(1 / sum(wi)),
    se_dl = se_dl, se_hksj = se_hksj, tau2 = tau2,
    wald_ci = mu + c(-1, 1) * qnorm(0.975) * se_dl,
    hksj_ci = mu + c(-1, 1) * tcrit * se_hksj,
    pi = mu + c(-1, 1) * tcrit_pi * se_pi,
    Q = Q, p_Q = pchisq(Q, df = k - 1, lower.tail = FALSE), I2 = I2,
    weights_pct = wi_re / sum(wi_re) * 100,
    z = mu / se_dl,
    p_wald = 2 * pnorm(-abs(mu / se_dl)),
    p_hksj = 2 * pt(-abs(mu / se_hksj), df = k - 1)
  )
}

res_rr <- dl_pool(lnRR, var_lnRR)
cat(sprintf(
  "Track 1 Pooled (k=%d, %d pubs, %d arms, N=%d mice): %d/%d (%.1f%%) vs %d/%d (%.1f%%)\n",
  nrow(t1), length(unique(t1$publication)), nrow(arms),
  sum(nv) + sum(nc), sum(ev), sum(nv), sum(ev) / sum(nv) * 100,
  sum(ec), sum(nc), sum(ec) / sum(nc) * 100
))
cat(sprintf(
  "  RR_DL = %.2f [Wald 95%% CI: %.2f-%.2f; HKSJ 95%% CI: %.2f-%.2f; 95%% PI: %.2f-%.2f]\n",
  exp(res_rr$mu), exp(res_rr$wald_ci[1]), exp(res_rr$wald_ci[2]),
  exp(res_rr$hksj_ci[1]), exp(res_rr$hksj_ci[2]),
  exp(res_rr$pi[1]), exp(res_rr$pi[2])
))
cat(sprintf(
  "  Q = %.2f (df = %d, p = %.2f), I2 = %.1f%%, tau2 = %.3f, p_HKSJ = %.2e\n",
  res_rr$Q, nrow(t1) - 1, res_rr$p_Q, res_rr$I2, res_rr$tau2, res_rr$p_hksj
))

# Additive Risk Difference (+0.5 zero-cell adjustment)
p1_h <- a / (a + b)
p0_h <- c_cell / (c_cell + d)
rd_h <- (p1_h - p0_h) * 100
var_rd_h <- ((p1_h * (1 - p1_h) / (a + b)) + (p0_h * (1 - p0_h) / (c_cell + d))) * 10000
res_rd <- dl_pool(rd_h, var_rd_h)
cat(sprintf(
  "  RD_DL = +%.1f pp [Wald: %.1f-%.1f; HKSJ: %.1f-%.1f; 95%% PI: +%.1f to +%.1f], Q_RD = %.2f (p = %.4f), I2_RD = %.1f%%\n",
  res_rd$mu, res_rd$wald_ci[1], res_rd$wald_ci[2],
  res_rd$hksj_ci[1], res_rd$hksj_ci[2],
  res_rd$pi[1], res_rd$pi[2], res_rd$Q, res_rd$p_Q, res_rd$I2
))

# Egger's regression (precision-weighted SNP on inverse SE)
se_lnRR <- sqrt(var_lnRR)
snd <- lnRR / se_lnRR
prec <- 1 / se_lnRR
eg <- lm(snd ~ prec)
eg_sum <- summary(eg)$coefficients
cat(sprintf(
  "  Egger regression intercept = %.2f (SE = %.2f, t = %.2f, p = %.2e)\n",
  eg_sum[1, 1], eg_sum[1, 2], eg_sum[1, 3], eg_sum[1, 4]
))

# Leave-one-publication-out (21 unique publications)
pubs <- unique(t1$publication)
loo_df <- do.call(rbind, lapply(pubs, function(p_omit) {
  keep <- t1$publication != p_omit
  r <- dl_pool(lnRR[keep], var_lnRR[keep])
  data.frame(
    omitted = p_omit,
    rr = exp(r$mu),
    wald_lo = exp(r$wald_ci[1]),
    wald_hi = exp(r$wald_ci[2]),
    hksj_lo = exp(r$hksj_ci[1]),
    hksj_hi = exp(r$hksj_ci[2]),
    stringsAsFactors = FALSE
  )
}))
loo_df <- loo_df[order(loo_df$rr), ]
cat(sprintf(
  "  LOO (21 pubs): RR range = %.2f to %.2f; lowest HKSJ lower bound = %.2f\n",
  min(loo_df$rr), max(loo_df$rr), min(loo_df$hksj_lo)
))
prim_exps <- c("Badmasti","Singh","Rasooli","Araujo","Mansouri","Huang15","Abdollahi","Huang16","Akbari","Chaud","Qamsari","Ren","Hagag","Prather1","Prather2","Zhu")
is_prim <- t1$experiment %in% prim_exps
res_prim_rr <- dl_pool(lnRR[is_prim], var_lnRR[is_prim])
res_prim_rd <- dl_pool(rd_h[is_prim], var_rd_h[is_prim])
cat(sprintf(
  "  Primary-search set (14 + Zhu = 15 pubs, k = %d, N = %d): RR = %.2f [HKSJ %.2f-%.2f], RD = +%.1f pp\n",
  sum(is_prim), sum(nv[is_prim]) + sum(nc[is_prim]),
  exp(res_prim_rr$mu), exp(res_prim_rr$hksj_ci[1]), exp(res_prim_rr$hksj_ci[2]), res_prim_rd$mu
))

# 2. Track 2: In Silico MEVC Quality Rubric (k = 22 studies)
t2 <- read.csv(file.path(data_dir, "Track2_22_insilico_rubric_verified.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(t2) == 22, abs(mean(t2$total_verified_14) - 4.909091) < 1e-4)
cat(sprintf(
  "Track 2 Rubric Score (k = %d): Mean = %.2f +/- %.2f / 14 (Median = %.1f, Range = %d-%d)\n",
  nrow(t2), mean(t2$total_verified_14), sd(t2$total_verified_14),
  median(t2$total_verified_14), min(t2$total_verified_14), max(t2$total_verified_14)
))

# 3. Track 3: Regional ICU Epidemiology (k = 17 cohorts)
t3 <- read.csv(file.path(data_dir, "Track3_17_cohorts_verified.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(t3) == 17, sum(as.numeric(t3$n_isolates_analyzed)) == 1724)
eg_unsel <- subset(t3, region_group == "Egypt" & selection_category == "Unselected_Surveillance" & carbapenem_reported == "True")
wt_eg <- sum(as.numeric(eg_unsel$carbapenem_r_n_derived)) / sum(as.numeric(eg_unsel$n_isolates_analyzed)) * 100
all_unsel <- subset(t3, selection_category == "Unselected_Surveillance" & carbapenem_reported == "True")
wt_all_unsel <- sum(as.numeric(all_unsel$carbapenem_r_n_derived)) / sum(as.numeric(all_unsel$n_isolates_analyzed)) * 100
non_crab_det <- subset(t3, selection_category != "CRAB_Preselected" & carbapenem_reported == "True" & cohort_id != "MENA_05")
non_crab_sens <- subset(t3, selection_category != "CRAB_Preselected" & carbapenem_reported == "True")
bmd_cohorts <- subset(t3, colistin_is_verified_bmd == "True")
bmd_eg <- subset(bmd_cohorts, region_group == "Egypt")
mort_cohorts <- subset(t3, !is.na(mortality_deaths_n) & !is.na(mortality_denom_n))
mort_pcts <- mort_cohorts$mortality_deaths_n / mort_cohorts$mortality_denom_n * 100
alotaibi <- subset(t3, grepl("Alotaibi", study))
itani <- subset(t3, grepl("Itani", study))
hafiz <- subset(t3, grepl("Hafiz", study))
stopifnot(
  sum(as.numeric(eg_unsel$carbapenem_r_n_derived)) == 500,
  sum(as.numeric(eg_unsel$n_isolates_analyzed)) == 551,
  sum(as.numeric(non_crab_det$carbapenem_r_n_derived)) == 908,
  sum(as.numeric(non_crab_det$n_isolates_analyzed)) == 974,
  sum(as.numeric(non_crab_sens$carbapenem_r_n_derived)) == 1021,
  sum(as.numeric(non_crab_sens$n_isolates_analyzed)) == 1089,
  nrow(bmd_cohorts) == 4, nrow(bmd_eg) == 3,
  itani$mortality_deaths_n == 79, itani$mortality_denom_n == 105
)
cat(sprintf(
  "Track 3 Unselected Egypt CRAB (k = %d, N = %d): %.1f%% (%d/%d) | All Unselected (k = %d, N = %d): %.1f%% (%d/%d)\n",
  nrow(eg_unsel), sum(as.numeric(eg_unsel$n_isolates_analyzed)), wt_eg,
  sum(as.numeric(eg_unsel$carbapenem_r_n_derived)), sum(as.numeric(eg_unsel$n_isolates_analyzed)),
  nrow(all_unsel), sum(as.numeric(all_unsel$n_isolates_analyzed)), wt_all_unsel,
  sum(as.numeric(all_unsel$carbapenem_r_n_derived)), sum(as.numeric(all_unsel$n_isolates_analyzed))
))
cat(sprintf(
  "Track 3 Non-CRAB-Preselected CRAB: %.1f%% (%d/%d, k = %d excl. Hafiz) vs %.1f%% (~%d/%d, k = %d sens. incl. Hafiz ~98%%)\n",
  sum(as.numeric(non_crab_det$carbapenem_r_n_derived)) / sum(as.numeric(non_crab_det$n_isolates_analyzed)) * 100,
  sum(as.numeric(non_crab_det$carbapenem_r_n_derived)), sum(as.numeric(non_crab_det$n_isolates_analyzed)), nrow(non_crab_det),
  sum(as.numeric(non_crab_sens$carbapenem_r_n_derived)) / sum(as.numeric(non_crab_sens$n_isolates_analyzed)) * 100,
  sum(as.numeric(non_crab_sens$carbapenem_r_n_derived)), sum(as.numeric(non_crab_sens$n_isolates_analyzed)), nrow(non_crab_sens)
))
cat(sprintf(
  "Track 3 Ref. BMD Colistin-R (k = %d): %.1f%%-%.1f%% (Egypt k = %d: %.1f%%-%.1f%%) | Mortality (k = %d): %.1f%%-%.1f%% (Alotaibi %.1f%% [%d/%d], Hafiz %.1f%% [%d/%d], Itani %.1f%% [%d/%d] at 30d)\n",
  nrow(bmd_cohorts), min(as.numeric(bmd_cohorts$colistin_r_pct)), max(as.numeric(bmd_cohorts$colistin_r_pct)),
  nrow(bmd_eg), min(as.numeric(bmd_eg$colistin_r_pct)), max(as.numeric(bmd_eg$colistin_r_pct)),
  nrow(mort_cohorts), min(mort_pcts), max(mort_pcts),
  alotaibi$mortality_deaths_n / alotaibi$mortality_denom_n * 100, alotaibi$mortality_deaths_n, alotaibi$mortality_denom_n,
  hafiz$mortality_deaths_n / hafiz$mortality_denom_n * 100, hafiz$mortality_deaths_n, hafiz$mortality_denom_n,
  itani$mortality_deaths_n / itani$mortality_denom_n * 100, itani$mortality_deaths_n, itani$mortality_denom_n
))

# 4. Generate Clean R 4.6.2 Cross-Verification Graphic (Forest + LOO side-by-side)
out_png <- file.path(fig_dir, "R_v5_Forest_and_LOO_Verification.png")
png(out_png, width = 14.5, height = 8.8, units = "in", res = 600, type = "cairo")

par(mfrow = c(1, 2), oma = c(2.0, 0.5, 3.2, 0.5), family = "sans", bg = "white")

# --- Panel A: Forest Plot (k = 23) ---
par(mar = c(4.2, 11.5, 3.0, 8.8))
n_k <- nrow(t1)
ys <- rev(seq_len(n_k))
indiv_lo <- exp(lnRR - qnorm(0.975) * sqrt(var_lnRR))
indiv_hi <- exp(lnRR + qnorm(0.975) * sqrt(var_lnRR))

plot(
  NA, xlim = c(0.35, 350), ylim = c(-0.8, n_k + 0.8),
  log = "x", yaxt = "n", xaxt = "n", bty = "n",
  xlab = "Risk Ratio (log scale, +0.5 correction on zero cells)", ylab = "",
  main = "A. R 4.6.2 Forest Cross-Check (k = 23, DL)"
)
abline(h = seq(1, n_k), col = "#F0F2F6", lwd = 0.6)
rect(exp(res_rr$wald_ci[1]), -0.4, exp(res_rr$wald_ci[2]), n_k + 0.6, col = "#EAF1FF", border = NA)
abline(v = 1, col = "#444B54", lty = 2, lwd = 1.1)
abline(v = exp(res_rr$mu), col = "#B22222", lty = 3, lwd = 1.4)

segments(indiv_lo, ys, indiv_hi, ys, col = "#1E4E8C", lwd = 1.2)
is_surv <- ec > 0
points(
  t1$RR, ys,
  pch = ifelse(is_surv, 21, 22),
  bg = ifelse(is_surv, "#0D9488", "#1E4E8C"),
  col = "#0F172A",
  cex = 0.75 + 1.1 * sqrt(res_rr$weights_pct / 100)
)

# Summary Diamond at y = -0.35
dm_x <- c(exp(res_rr$wald_ci[1]), exp(res_rr$mu), exp(res_rr$wald_ci[2]), exp(res_rr$mu))
dm_y <- c(-0.35, -0.05, -0.35, -0.65)
polygon(dm_x, dm_y, col = "#B22222", border = "#0F172A", lwd = 1.0)

axis(1, at = c(0.5, 1, 2, 5, 15, 50, 200), labels = c("0.5", "1", "2", "5", "15", "50", "200"), cex.axis = 0.82)
mtext(paste0(t1$publication, " (", ev, "/", nv, ")"), side = 2, at = ys, las = 2, line = 0.4, cex = 0.70, col = "#1E293B")
mtext(sprintf("DL Pooled (N = %d)", sum(nv) + sum(nc)), side = 2, at = -0.35, las = 2, line = 0.4, cex = 0.72, font = 2, col = "#B22222")
mtext(sprintf("%.2f [%.2f, %.2f]", t1$RR, indiv_lo, indiv_hi), side = 4, at = ys, las = 2, line = 0.4, cex = 0.68, col = "#1E293B")
mtext(sprintf("%.2f [%.2f, %.2f]", exp(res_rr$mu), exp(res_rr$wald_ci[1]), exp(res_rr$wald_ci[2])), side = 4, at = -0.35, las = 2, line = 0.4, cex = 0.70, font = 2, col = "#B22222")

# --- Panel B: Leave-One-Publication-Out (21 pubs) ---
par(mar = c(4.2, 10.0, 3.0, 8.2))
n_p <- nrow(loo_df)
yp <- rev(seq_len(n_p))
plot(
  NA, xlim = c(0.75, 13.0), ylim = c(0.3, n_p + 0.7),
  log = "x", yaxt = "n", xaxt = "n", bty = "n",
  xlab = "Pooled RR After Omitting Publication (log scale)", ylab = "",
  main = "B. Leave-One-Publication-Out (21 Iterations)"
)
abline(h = seq(1, n_p), col = "#F0F2F6", lwd = 0.6)
rect(exp(res_rr$wald_ci[1]), 0.3, exp(res_rr$wald_ci[2]), n_p + 0.6, col = "#EAF1FF", border = NA)
abline(v = 1, col = "#444B54", lty = 3, lwd = 1.0)
abline(v = exp(res_rr$mu), col = "#B22222", lty = 2, lwd = 1.4)

segments(loo_df$hksj_lo, yp, loo_df$hksj_hi, yp, col = "#94A3B8", lwd = 4.2)
segments(loo_df$wald_lo, yp, loo_df$wald_hi, yp, col = "#1E4E8C", lwd = 1.7)
points(loo_df$rr, yp, pch = 19, col = "#0F172A", cex = 0.9)

axis(1, at = c(1, 2, 3, 5, 7, 10), labels = c("1", "2", "3", "5", "7", "10"), cex.axis = 0.82)
mtext(loo_df$omitted, side = 2, at = yp, las = 2, line = 0.4, cex = 0.74, col = "#1E293B")
mtext(sprintf("%.2f [%.2f, %.2f]", loo_df$rr, loo_df$hksj_lo, loo_df$hksj_hi), side = 4, at = yp, las = 2, line = 0.4, cex = 0.70, col = "#1E293B")
legend(
  "bottomleft", inset = c(0.015, 0.02), bty = "o", bg = "#FFFFFF", box.col = "#CBD5E1", cex = 0.64,
  legend = c("Pooled RR (DL)", "Wald 95% CI", "HKSJ 95% CI", "Full RR = 3.79"),
  col = c("#0F172A", "#1E4E8C", "#94A3B8", "#B22222"),
  pch = c(19, NA, NA, NA), lty = c(NA, 1, 1, 2), lwd = c(NA, 1.8, 4.2, 1.4)
)

mtext(
  "Independent R 4.6.2 Cross-Verification (v5.0.2: k = 23 Expts, 21 Pubs, N = 598 Mice | Zenodo: 10.5281/zenodo.24655513)",
  outer = TRUE, side = 3, line = 1.0, cex = 1.08, font = 2, col = "#0F172A"
)
mtext(
  sprintf("DL RR = %.2f (Wald %.2f-%.2f; HKSJ %.2f-%.2f) | I2 = %.1f%% | Additive RD = +%.1f pp | Egger p = %.2e",
          exp(res_rr$mu), exp(res_rr$wald_ci[1]), exp(res_rr$wald_ci[2]),
          exp(res_rr$hksj_ci[1]), exp(res_rr$hksj_ci[2]), res_rr$I2, res_rd$mu, eg_sum[1, 4]),
  outer = TRUE, side = 1, line = 0.6, cex = 0.82, col = "#334155"
)
dev.off()
cat("Saved R 4.6.2 cross-verification figure:", out_png, "\n")
