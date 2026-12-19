# ==============================================================================
# Reproducible R 4.6.2 Verification & Visual Cross-Check Script (v5.0.4, 2026-12-19)
# Title: Subunit vaccines against carbapenem-resistant Acinetobacter baumannii:
#        a systematic review and meta-analysis
# Registration: PROSPERO CRD420261572661
# Zenodo v5.0.4 DOI: 10.5281/zenodo.25405372 | Concept DOI: 10.5281/zenodo.24214866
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

# Locate Data and Figures folders case-insensitively (works in both AF1 and legacy trees)
cand_data <- c(
  file.path(script_dir, "..", "Data"),
  file.path(script_dir, "..", "data"),
  script_dir
)
data_dir <- NULL
for (d in cand_data) {
  if (file.exists(file.path(d, "track1_experiment_level.csv"))) {
    data_dir <- normalizePath(d, mustWork = TRUE)
    break
  }
}
stopifnot(!is.null(data_dir))
fig_dir <- if (dir.exists(file.path(script_dir, "..", "Figures"))) {
  normalizePath(file.path(script_dir, "..", "Figures"))
} else if (dir.exists(file.path(script_dir, "..", "figures"))) {
  normalizePath(file.path(script_dir, "..", "figures"))
} else {
  data_dir
}

# 1. Load Track 1 primary tables
t1 <- read.csv(file.path(data_dir, "track1_experiment_level.csv"), stringsAsFactors = FALSE)
arms <- read.csv(file.path(data_dir, "track1_arm_level.csv"), stringsAsFactors = FALSE)
stopifnot(
  nrow(t1) == 23, nrow(arms) == 50,
  sum(t1$vaccinated_n) == 402, sum(t1$control_n) == 196,
  sum(t1$vaccinated_survivors) == 289, sum(t1$control_survivors) == 13
)

compute_yi_vi <- function(ev, nv, ec, nc) {
  zc <- (ev == 0) | (ev == nv) | (ec == 0) | (ec == nc)
  a <- ifelse(zc, ev + 0.5, ev)
  b <- ifelse(zc, (nv - ev) + 0.5, nv - ev)
  cc <- ifelse(zc, ec + 0.5, ec)
  d <- ifelse(zc, (nc - ec) + 0.5, nc - ec)
  list(
    yi = log((a / (a + b)) / (cc / (cc + d))),
    vi = (1 / a) - (1 / (a + b)) + (1 / cc) - (1 / (cc + d))
  )
}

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
    k = k, mu = mu, mu_fe = mu_fe, se_dl = se_dl, se_hksj = se_hksj, tau2 = tau2,
    wald_ci = mu + c(-1, 1) * qnorm(0.975) * se_dl,
    hksj_ci = mu + c(-1, 1) * tcrit * se_hksj,
    pi = mu + c(-1, 1) * tcrit_pi * se_pi,
    Q = Q, p_Q = pchisq(Q, df = k - 1, lower.tail = FALSE), I2 = I2,
    weights_pct = wi_re / sum(wi_re) * 100
  )
}

# REML estimator via exact 1D maximization
reml_pool <- function(yi, vi) {
  k <- length(yi); df <- k - 1
  nll <- function(t2) {
    w <- 1 / (vi + t2)
    sw <- sum(w)
    mu <- sum(w * yi) / sw
    0.5 * (sum(log(vi + t2)) + log(sw) + sum(w * (yi - mu)^2))
  }
  grid <- seq(0, 5, length.out = 501)
  best0 <- grid[which.min(sapply(grid, nll))]
  opt <- optimize(nll, interval = c(max(0, best0 - 0.1), best0 + 0.1))
  tau2 <- if (nll(0) <= opt$objective) 0 else opt$minimum
  w <- 1 / (vi + tau2)
  mu <- sum(w * yi) / sum(w)
  se <- sqrt(1 / sum(w))
  qh <- sum(w * (yi - mu)^2) / df
  seh <- sqrt(max(1, qh) / sum(w))
  tcrit <- qt(0.975, df = df)
  list(tau2 = tau2, mu = mu, wald = mu + c(-1, 1) * qnorm(0.975) * se, hksj = mu + c(-1, 1) * tcrit * seh)
}

# Two-step Sidik-Jonkman (SJ) estimator
sj_pool <- function(yi, vi) {
  k <- length(yi); df <- k - 1
  t2_0 <- max(1e-8, sum((yi - mean(yi))^2) / k)
  ws <- 1 / (vi / t2_0 + 1)
  mu_s <- sum(ws * yi) / sum(ws)
  tau2 <- max(0, sum(ws * (yi - mu_s)^2) / df)
  w <- 1 / (vi + tau2)
  mu <- sum(w * yi) / sum(w)
  se <- sqrt(1 / sum(w))
  qh <- sum(w * (yi - mu)^2) / df
  seh <- sqrt(max(1, qh) / sum(w))
  tcrit <- qt(0.975, df = df)
  list(tau2 = tau2, mu = mu, wald = mu + c(-1, 1) * qnorm(0.975) * se, hksj = mu + c(-1, 1) * tcrit * seh)
}

ef <- compute_yi_vi(t1$vaccinated_survivors, t1$vaccinated_n, t1$control_survivors, t1$control_n)
lnRR <- ef$yi; var_lnRR <- ef$vi
res_rr <- dl_pool(lnRR, var_lnRR)
res_reml <- reml_pool(lnRR, var_lnRR)
res_sj <- sj_pool(lnRR, var_lnRR)

cat(sprintf("Track 1 Pooled (k=%d, %d pubs, %d arms, N=%d mice): %d/%d (%.1f%%) vs %d/%d (%.1f%%)\n",
  nrow(t1), length(unique(t1$publication)), nrow(arms),
  sum(t1$vaccinated_n) + sum(t1$control_n), sum(t1$vaccinated_survivors), sum(t1$vaccinated_n),
  sum(t1$vaccinated_survivors) / sum(t1$vaccinated_n) * 100, sum(t1$control_survivors), sum(t1$control_n),
  sum(t1$control_survivors) / sum(t1$control_n) * 100))
cat(sprintf("  DL   RR = %.4f [Wald %.2f-%.2f; HKSJ %.2f-%.2f; PI %.2f-%.2f], tau2=%.4f, I2=%.1f%%, Mansouri_wt=%.2f%%\n",
  exp(res_rr$mu), exp(res_rr$wald_ci[1]), exp(res_rr$wald_ci[2]),
  exp(res_rr$hksj_ci[1]), exp(res_rr$hksj_ci[2]), exp(res_rr$pi[1]), exp(res_rr$pi[2]),
  res_rr$tau2, res_rr$I2, res_rr$weights_pct[t1$experiment == "Mansouri"]))
cat(sprintf("  REML RR = %.4f [Wald %.2f-%.2f; HKSJ %.2f-%.2f], tau2=%.4f\n",
  exp(res_reml$mu), exp(res_reml$wald[1]), exp(res_reml$wald[2]),
  exp(res_reml$hksj[1]), exp(res_reml$hksj[2]), res_reml$tau2))
cat(sprintf("  SJ   RR = %.4f [Wald %.2f-%.2f; HKSJ %.2f-%.2f], tau2=%.4f\n",
  exp(res_sj$mu), exp(res_sj$wald[1]), exp(res_sj$wald[2]),
  exp(res_sj$hksj[1]), exp(res_sj$hksj[2]), res_sj$tau2))

# Small-study regression tests: Egger, Peters (2006), Harbord (2006)
ev <- t1$vaccinated_survivors; nv <- t1$vaccinated_n
ec <- t1$control_survivors; nc <- t1$control_n
se <- sqrt(var_lnRR); precision <- 1 / se; snd <- lnRR / se
eg_fit <- lm(snd ~ precision)
eg_sum <- summary(eg_fit)

n_tot <- nv + nc; m1 <- ev + ec; m0 <- n_tot - m1
zc <- (ev == 0) | (ev == nv) | (ec == 0) | (ec == nc)
a_c <- ifelse(zc, ev + 0.5, ev); b_c <- ifelse(zc, (nv - ev) + 0.5, nv - ev)
c_c <- ifelse(zc, ec + 0.5, ec); d_c <- ifelse(zc, (nc - ec) + 0.5, nc - ec)
lor <- log((a_c * d_c) / (b_c * c_c))
peters_fit <- lm(lor ~ I(1 / n_tot), weights = (m1 * m0 / n_tot))
peters_p <- summary(peters_fit)$coefficients[2, 4]
Z_h <- ev - m1 * nv / n_tot; V_h <- m1 * m0 * nv * nc / ((n_tot^2) * (n_tot - 1))
harbord_fit <- lm(I(Z_h / sqrt(V_h)) ~ I(sqrt(V_h)))
harbord_p <- summary(harbord_fit)$coefficients[1, 4]
cat(sprintf("  Small-study tests: Egger intercept=%.2f (p=%.2e) | Peters p=%.4f | Harbord p=%.4f\n",
  coef(eg_fit)[1], eg_sum$coefficients[1, 4], peters_p, harbord_p))

# Sensitivity scenarios
t_zhu_ns <- t1; t_zhu_ns$control_n[t_zhu_ns$experiment == "Zhu"] <- 6
ef_z <- compute_yi_vi(t_zhu_ns$vaccinated_survivors, t_zhu_ns$vaccinated_n, t_zhu_ns$control_survivors, t_zhu_ns$control_n)
r_zhu_ns <- dl_pool(ef_z$yi, ef_z$vi)

t_hag <- t1; t_hag$control_survivors[t_hag$experiment == "Hagag"] <- 6; t_hag$control_n[t_hag$experiment == "Hagag"] <- 30
ef_h <- compute_yi_vi(t_hag$vaccinated_survivors, t_hag$vaccinated_n, t_hag$control_survivors, t_hag$control_n)
r_hag <- dl_pool(ef_h$yi, ef_h$vi)

t_m8 <- t1; idx_m <- t_m8$experiment == "Mansouri"
t_m8$vaccinated_survivors[idx_m] <- 24; t_m8$vaccinated_n[idx_m] <- 24
t_m8$control_survivors[idx_m] <- 4; t_m8$control_n[idx_m] <- 8
ef_m8 <- compute_yi_vi(t_m8$vaccinated_survivors, t_m8$vaccinated_n, t_m8$control_survivors, t_m8$control_n)
r_m8 <- dl_pool(ef_m8$yi, ef_m8$vi)

cat(sprintf("  Sensitivity Zhu saline-only control (0/6, N=592): DL RR = %.4f [Wald %.2f-%.2f; HKSJ %.2f-%.2f]\n",
  exp(r_zhu_ns$mu), exp(r_zhu_ns$wald_ci[1]), exp(r_zhu_ns$wald_ci[2]), exp(r_zhu_ns$hksj_ci[1]), exp(r_zhu_ns$hksj_ci[2])))
cat(sprintf("  Sensitivity Hagag summed controls (6/30, N=618): DL RR = %.4f [Wald %.2f-%.2f; HKSJ %.2f-%.2f]\n",
  exp(r_hag$mu), exp(r_hag$wald_ci[1]), exp(r_hag$wald_ci[2]), exp(r_hag$hksj_ci[1]), exp(r_hag$hksj_ci[2])))
cat(sprintf("  Sensitivity Mansouri n=8/group (24/24 vs 4/8): DL RR = %.4f [Wald %.2f-%.2f; HKSJ %.2f-%.2f]\n",
  exp(r_m8$mu), exp(r_m8$wald_ci[1]), exp(r_m8$wald_ci[2]), exp(r_m8$hksj_ci[1]), exp(r_m8$hksj_ci[2])))

# Leave-one-publication-out (21 pubs)
pubs <- unique(t1$publication)
loo_df <- do.call(rbind, lapply(pubs, function(p) {
  keep <- t1$publication != p
  r <- dl_pool(lnRR[keep], var_lnRR[keep])
  data.frame(pub = p, rr = exp(r$mu), hksj_lo = exp(r$hksj_ci[1]), hksj_hi = exp(r$hksj_ci[2]), stringsAsFactors = FALSE)
}))
cat(sprintf("  Leave-one-out range: min RR=%.2f (omit %s) to max RR=%.2f (omit %s)\n",
  min(loo_df$rr), loo_df$pub[which.min(loo_df$rr)], max(loo_df$rr), loo_df$pub[which.max(loo_df$rr)]))

# 2. Generate 600-DPI Verification Figure (Forest + LOO + Estimators/Sensitivities)
out_png <- file.path(fig_dir, "R_v5_Forest_and_LOO_Verification.png")
png(out_png, width = 14.5, height = 9.2, units = "in", res = 600)
par(mfrow = c(1, 2), mar = c(4.6, 12.5, 3.4, 1.5), oma = c(2.0, 0, 2.8, 0), cex.axis = 0.85)

# Panel A: Forest plot
rr_i <- exp(lnRR); ci_l <- exp(lnRR - qnorm(0.975) * sqrt(var_lnRR)); ci_h <- exp(lnRR + qnorm(0.975) * sqrt(var_lnRR))
ord <- rev(seq_len(nrow(t1)))
plot(NA, xlim = c(0.2, 400), ylim = c(0.5, nrow(t1) + 2.8), log = "x", yaxt = "n",
     xlab = "Risk Ratio (log scale)", ylab = "", main = "A. Experiment-Level Forest Plot (k = 23)", cex.main = 1.0)
abline(v = 1, lty = 3, col = "gray45")
abline(v = exp(res_rr$mu), lty = 2, col = "#b91c1c", lwd = 1.4)
segments(ci_l[ord], seq_along(ord), ci_h[ord], seq_along(ord), col = "#1e3a8a", lwd = 1.1)
points(rr_i[ord], seq_along(ord), pch = ifelse(t1$control_survivors[ord] > 0, 19, 15),
       col = ifelse(t1$control_survivors[ord] > 0, "#0d9488", "#1d4ed8"), cex = 0.85)
axis(2, at = seq_along(ord), labels = t1$experiment[ord], las = 2, cex.axis = 0.72)
# Pooled DL & REML summary markers at top
points(exp(res_rr$mu), nrow(t1) + 1.2, pch = 18, col = "#b91c1c", cex = 1.3)
segments(exp(res_rr$hksj_ci[1]), nrow(t1) + 1.2, exp(res_rr$hksj_ci[2]), nrow(t1) + 1.2, col = "#b91c1c", lwd = 2)
rect(0.22, nrow(t1) + 1.75, 220, nrow(t1) + 2.65, col = rgb(1, 1, 1, 0.92), border = NA)
text(exp(res_rr$mu), nrow(t1) + 2.15, sprintf("DL %.2f [%.2f-%.2f] | REML %.2f | SJ %.2f",
  exp(res_rr$mu), exp(res_rr$hksj_ci[1]), exp(res_rr$hksj_ci[2]), exp(res_reml$mu), exp(res_sj$mu)),
  cex = 0.70, col = "#0f294a", font = 2)

# Panel B: LOO + Key Estimators/Sensitivities
par(mar = c(4.6, 11.5, 3.4, 2.2))
loo_s <- loo_df[order(loo_df$rr), ]
plot(NA, xlim = c(1.5, 13.0), ylim = c(0.5, nrow(loo_s) + 1), log = "x", yaxt = "n",
     xlab = "Pooled Risk Ratio (HKSJ 95% CI, log scale)", ylab = "",
     main = "B. Leave-One-Out Sensitivity (21 Pubs)", cex.main = 1.0)
rect(exp(res_rr$wald_ci[1]), 0.5, exp(res_rr$wald_ci[2]), nrow(loo_s) + 0.5, col = rgb(0.85, 0.92, 1, 0.5), border = NA)
abline(v = 1, lty = 3, col = "gray45")
abline(v = exp(res_rr$mu), lty = 2, col = "#b91c1c", lwd = 1.3)
ys <- rev(seq_len(nrow(loo_s)))
segments(loo_s$hksj_lo, ys, loo_s$hksj_hi, ys, col = "#475569", lwd = 1.4)
points(loo_s$rr, ys, pch = 19, col = "#0f294a", cex = 0.78)
axis(2, at = ys, labels = loo_s$pub, las = 2, cex.axis = 0.72)

mtext("Base R 4.6.2 Independent Statistical Verification (v5.0.4, 2026-12-19 | k = 23 Expts, N = 598 Mice)", outer = TRUE, side = 3, line = 0.8, cex = 1.05, font = 2)
mtext(sprintf("Zenodo v5.0.4: 10.5281/zenodo.25405372 (Concept: 10.5281/zenodo.24214866) | DL RR = %.2f [HKSJ %.2f-%.2f] | REML = %.2f | SJ = %.2f | Peters p = %.4f | Harbord p = %.4f",
  exp(res_rr$mu), exp(res_rr$hksj_ci[1]), exp(res_rr$hksj_ci[2]), exp(res_reml$mu), exp(res_sj$mu), peters_p, harbord_p),
  outer = TRUE, side = 1, line = 0.6, cex = 0.78, col = "#334155")
dev.off()
cat("Saved R 600-DPI verification panel to:", out_png, "\n")
