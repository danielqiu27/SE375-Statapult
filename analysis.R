# =============================================================================
# SE375 DOE Project - Statapult Screening Experiment & Targeting
# Design analysed: Design 1 (2^3 full factorial, 4 replicates = 32 runs)
#   Varied : projectile (smooth/dimpled), tension pin (1/4), stop angle (1/4)
#   Fixed  : hook position = 1, arm angle = 4
# Target distance: 55 in
#
# HOW TO RUN: open the repo root as your working directory (or setwd() to it),
# then source("code/analysis.R"). Only base R is required. All figures are
# written to output/ so every screenshot in the Readme is reproducible.
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------
set.seed(375)
TARGET   <- 55          # assigned target distance (in)
TOL      <- 3           # "close enough" tolerance for the average of 3 shots (in)
dir.create("output", showWarnings = FALSE)

# ---- 1. Load data -----------------------------------------------------------
# data/design1_data.csv is the long (tidy) version of the Excel sheet:
# one row per launch with run, projectile, tension, stop, hook, arm, trial, distance
dat <- read.csv("data/design1_data.csv", stringsAsFactors = FALSE)

# OPTIONAL: rebuild the tidy CSV straight from the wide Excel sheet
# (needs the readxl package; leave commented out if you just use the CSV)
# library(readxl)
# raw  <- read_excel("data/Project_Proposal_Excel.xlsx", range = "A1:I5", col_names = FALSE)
# hdr  <- as.character(raw[1, -1]); vals <- as.matrix(raw[-1, -1])
# dat  <- do.call(rbind, lapply(seq_along(hdr), function(j) {
#   p <- regmatches(hdr[j], regexec("(\\w+), Tension (\\d), Stop (\\d), Hook (\\d), Arm (\\d)", hdr[j]))[[1]]
#   data.frame(projectile = p[2], tension = as.integer(p[3]), stop = as.integer(p[4]),
#              hook = as.integer(p[5]), arm = as.integer(p[6]),
#              trial = 1:4, distance = as.numeric(vals[, j]))
# }))
# dat$run <- seq_len(nrow(dat)); write.csv(dat, "data/design1_data.csv", row.names = FALSE)

stopifnot(nrow(dat) == 32, !any(is.na(dat$distance)))

# Coded (-1/+1) factors, matching the proposal: smooth & level 1 = "-", dimpled & level 4 = "+"
dat$P <- ifelse(dat$projectile == "Dimpled", 1, -1)
dat$T <- ifelse(dat$tension == 4, 1, -1)
dat$S <- ifelse(dat$stop == 4, 1, -1)

# Factor versions for plots / ANOVA tables
dat$Projectile <- factor(dat$projectile, levels = c("Smooth", "Dimpled"))
dat$Tension    <- factor(dat$tension)
dat$Stop       <- factor(dat$stop)
dat$cell       <- interaction(dat$Projectile, dat$Tension, dat$Stop, sep = " | ")

# ---- 2. Exploratory summary -------------------------------------------------
cat("\n===== CELL MEANS / SDs (n = 4 each) =====\n")
cell_tab <- aggregate(distance ~ Projectile + Tension + Stop, data = dat,
                      FUN = function(x) c(n = length(x), mean = mean(x), sd = sd(x)))
cell_tab <- do.call(data.frame, cell_tab)
print(cell_tab, row.names = FALSE)
write.csv(cell_tab, "output/cell_summary.csv", row.names = FALSE)

png("output/01_boxplot_by_cell.png", width = 1100, height = 650, res = 120)
par(mar = c(9, 4.5, 3, 1))
boxplot(distance ~ cell, data = dat, las = 2, col = "lightsteelblue",
        ylab = "Distance (in)", main = "Launch distance by treatment combination")
abline(h = TARGET, col = "red", lty = 2, lwd = 2)
legend("topleft", legend = paste("Target =", TARGET, "in"), col = "red", lty = 2, bty = "n")
dev.off()

# ---- 3. Full-factorial model (all main effects + interactions) --------------
# Using +/-1 coding so coefficients x 2 = classic factorial "effects"
fit_full <- lm(distance ~ P * T * S, data = dat)
cat("\n===== FULL MODEL SUMMARY =====\n")
print(summary(fit_full))

cat("\n===== ANOVA (full 2^3 model) =====\n")
aov_full <- aov(distance ~ Projectile * Tension * Stop, data = dat)
print(summary(aov_full))
capture.output(summary(aov_full), file = "output/anova_full.txt")

# Effect estimates (high - low) with standard errors and 95% CIs
cf   <- coef(fit_full)[-1]
se   <- summary(fit_full)$coefficients[-1, "Std. Error"]
tcrit <- qt(0.975, df.residual(fit_full))
eff  <- data.frame(term   = c("Projectile", "Tension", "Stop",
                              "Proj:Tension", "Proj:Stop", "Tension:Stop", "Proj:Tension:Stop"),
                   effect = 2 * cf, se = 2 * se)
eff$lower <- eff$effect - tcrit * eff$se
eff$upper <- eff$effect + tcrit * eff$se
eff$p     <- summary(fit_full)$coefficients[-1, "Pr(>|t|)"]
eff$sig   <- eff$p < 0.05
cat("\n===== EFFECT ESTIMATES (change in inches, + level vs - level) =====\n")
print(format(eff, digits = 4), row.names = FALSE)
write.csv(eff, "output/effect_estimates.csv", row.names = FALSE)

# Pareto chart of absolute effects with a significance (margin of error) line
png("output/02_pareto_effects.png", width = 1000, height = 600, res = 120)
ord <- order(abs(eff$effect))
par(mar = c(4.5, 10, 3, 1))
barplot(abs(eff$effect)[ord], names.arg = eff$term[ord], horiz = TRUE, las = 1,
        col = ifelse(eff$sig[ord], "firebrick", "grey70"),
        xlab = "|Effect| (in)", main = "Pareto chart of effects (red = p < 0.05)")
abline(v = tcrit * mean(eff$se), lty = 2)   # approx. 95% margin of error
dev.off()

# Normal probability plot of effects (screening view)
png("output/03_normal_plot_effects.png", width = 800, height = 650, res = 120)
q <- qqnorm(eff$effect, plot.it = FALSE)
plot(q$x, q$y, pch = 19, xlab = "Normal quantile", ylab = "Effect (in)",
     main = "Normal plot of effects")
abline(h = 0, lty = 3)
text(q$x, q$y, labels = eff$term, pos = 4, cex = 0.75)
dev.off()

# ---- 4. Main-effect and interaction plots -----------------------------------
png("output/04_main_effects.png", width = 1300, height = 450, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (v in c("Projectile", "Tension", "Stop")) {
  m <- tapply(dat$distance, dat[[v]], mean)
  plot(seq_along(m), m, type = "b", pch = 19, xaxt = "n", xlim = c(0.7, length(m) + 0.3),
       ylim = range(dat$distance), xlab = v, ylab = "Mean distance (in)",
       main = paste("Main effect:", v))
  axis(1, at = seq_along(m), labels = names(m))
  abline(h = TARGET, col = "red", lty = 2)
}
dev.off()

png("output/05_interaction_plots.png", width = 1300, height = 450, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
interaction.plot(dat$Tension,    dat$Projectile, dat$distance, type = "b", pch = 19, lty = 1,
                 col = c("steelblue", "darkorange"), xlab = "Tension pin", ylab = "Mean distance (in)",
                 trace.label = "Projectile", main = "Projectile x Tension")
interaction.plot(dat$Stop,       dat$Projectile, dat$distance, type = "b", pch = 19, lty = 1,
                 col = c("steelblue", "darkorange"), xlab = "Stop angle", ylab = "Mean distance (in)",
                 trace.label = "Projectile", main = "Projectile x Stop")
interaction.plot(dat$Stop,       dat$Tension,    dat$distance, type = "b", pch = 19, lty = 1,
                 col = c("steelblue", "darkorange"), xlab = "Stop angle", ylab = "Mean distance (in)",
                 trace.label = "Tension", main = "Tension x Stop")
dev.off()

# ---- 5. Model adequacy (residual diagnostics) -------------------------------
cat("\n===== MODEL ADEQUACY CHECKS =====\n")
res <- residuals(fit_full)
cat("Shapiro-Wilk normality of residuals:\n"); print(shapiro.test(res))
cat("Bartlett test of equal variance across the 8 cells:\n")
print(bartlett.test(distance ~ cell, data = dat))
cat("Fligner-Killeen (robust) test of equal variance:\n")
print(fligner.test(distance ~ cell, data = dat))

png("output/06_residual_diagnostics.png", width = 1300, height = 450, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
qqnorm(res, main = "Normal Q-Q of residuals", pch = 19); qqline(res)
plot(fitted(fit_full), res, pch = 19, xlab = "Fitted (in)", ylab = "Residual (in)",
     main = "Residuals vs fitted"); abline(h = 0, lty = 2)
plot(dat$run, res, type = "b", pch = 19, xlab = "Run order (as recorded)", ylab = "Residual (in)",
     main = "Residuals vs run order"); abline(h = 0, lty = 2)
dev.off()
# NOTE: the run column follows the Excel layout (cell by cell). If your team has the real
# launch order, replace dat$run with it to check for drift/learning effects.

# ---- 6. Reduced model (keep only meaningful terms) --------------------------
# Terms flagged in the full model are kept (hierarchy respected). Edit the formula
# if your own ANOVA results differ.
sig_terms <- eff$term[eff$sig]
cat("\nTerms significant at 0.05 in full model:", paste(sig_terms, collapse = ", "), "\n")

fit_red <- lm(distance ~ T + S + P + P:T + T:S + P:T:S, data = dat)  # edit as needed
cat("\n===== REDUCED MODEL =====\n")
print(summary(fit_red))
cat("\nF-test: reduced vs full model\n"); print(anova(fit_red, fit_full))

# Pick the model used for targeting (full model is the safe default with n = 32)
fit_use <- fit_full
sigma   <- summary(fit_use)$sigma
cat(sprintf("\nPooled run-to-run standard deviation (sigma-hat) = %.2f in on %d df\n",
            sigma, df.residual(fit_use)))

# ---- 7. Targeting -----------------------------------------------------------
# Pins 1 and 4 were tested. Pins 2 and 3 were NOT, so predictions for them are
# INTERPOLATIONS (they assume distance is linear in pin number). Pin k maps to coded
# value x = (2k - 5)/3  (pin 1 -> -1, pin 2 -> -1/3, pin 3 -> +1/3, pin 4 -> +1).
# Treat those rows as candidates to confirm, not as established results.
pin_to_code <- function(k) (2 * k - 5) / 3

grid <- expand.grid(projectile = c("Smooth", "Dimpled"), tension = 1:4, stop = 1:4,
                    stringsAsFactors = FALSE)
grid$P <- ifelse(grid$projectile == "Dimpled", 1, -1)
grid$T <- pin_to_code(grid$tension)
grid$S <- pin_to_code(grid$stop)
grid$tested_levels <- grid$tension %in% c(1, 4) & grid$stop %in% c(1, 4)

pr <- predict(fit_use, newdata = grid, se.fit = TRUE)
grid$pred_mean   <- pr$fit
# uncertainty of the AVERAGE OF 3 future shots = model uncertainty + sigma^2/3
grid$se_avg3     <- sqrt(pr$se.fit^2 + sigma^2 / 3)
tc               <- qt(0.975, df.residual(fit_use))
grid$pi_low      <- grid$pred_mean - tc * grid$se_avg3
grid$pi_high     <- grid$pred_mean + tc * grid$se_avg3
grid$miss        <- grid$pred_mean - TARGET
grid$prob_within <- pt((TARGET + TOL - grid$pred_mean) / grid$se_avg3, df.residual(fit_use)) -
                    pt((TARGET - TOL - grid$pred_mean) / grid$se_avg3, df.residual(fit_use))

cand <- grid[order(abs(grid$miss)), ]
cat(sprintf("\n===== TOP TARGETING CANDIDATES (target %d in, hook = 1, arm = 4) =====\n", TARGET))
print(format(head(cand[, c("projectile", "tension", "stop", "tested_levels", "pred_mean",
                           "pi_low", "pi_high", "miss", "prob_within")], 10), digits = 4),
      row.names = FALSE)

cat(sprintf("\nBest TESTED-level-only setting (no interpolation):\n"))
print(format(head(cand[cand$tested_levels, c("projectile", "tension", "stop", "pred_mean",
                                             "pi_low", "pi_high", "miss")], 3), digits = 4),
      row.names = FALSE)
write.csv(cand, "output/targeting_candidates.csv", row.names = FALSE)

# Note on variability: sd within each cell differs a lot (long shots are less repeatable).
cell_sd <- tapply(dat$distance, dat$cell, sd)
cat("\nCell SDs (lower = more repeatable):\n"); print(round(cell_sd, 2))

# Plot: predicted mean (with 95% interval for the average of 3) for the top candidates
top <- head(cand, 8)
png("output/07_targeting_candidates.png", width = 1000, height = 600, res = 120)
par(mar = c(4.5, 14, 3, 1))
lab <- sprintf("%s T%d S%d%s", top$projectile, top$tension, top$stop, ifelse(top$tested_levels, "", " *"))
yy  <- rev(seq_len(nrow(top)))
plot(top$pred_mean, yy, pch = 19, xlim = range(c(top$pi_low, top$pi_high, TARGET)),
     yaxt = "n", ylab = "", xlab = "Predicted average of 3 shots (in)",
     main = "Targeting candidates (95% PI for 3-shot average)")
segments(top$pi_low, yy, top$pi_high, yy)
axis(2, at = yy, labels = lab, las = 1, cex.axis = 0.8)
abline(v = TARGET, col = "red", lty = 2, lwd = 2)
mtext("* = interpolated pin (untested level)", side = 1, line = 3.2, cex = 0.7)
dev.off()

# ---- 8. Lesson 29 targeting-day check ---------------------------------------
# Enter your three shots after Lesson 29 and re-run this section.
shots29 <- c(NA, NA, NA)      # <-- e.g. c(54, 56.5, 55)
if (!any(is.na(shots29))) {
  avg29 <- mean(shots29)
  cat(sprintf("\n===== LESSON 29 RESULT =====\nAverage = %.2f in | error vs target = %+.2f in | sd of 3 shots = %.2f in\n",
              avg29, avg29 - TARGET, sd(shots29)))
  cat(sprintf("Within +/-%g in of target: %s\n", TOL, abs(avg29 - TARGET) <= TOL))
} else {
  cat("\n(Lesson 29 shots not entered yet - fill in `shots29` in section 8.)\n")
}

# ---- 9. Session info for reproducibility ------------------------------------
writeLines(capture.output(sessionInfo()), "output/session_info.txt")
cat("\nDone. Figures and tables saved in output/\n")
