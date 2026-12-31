# SAVHS ACEs and passive leg movement: analysis script
# Reproduces every statistic in the manuscript and supplement from the de-identified data files
# (except participant race counts, which come from records not included in the de-identified files)
# (figures were drawn in GraphPad Prism from the data and summaries this script exports).
# Input: data/savhs_aces_plm_deidentified.csv, data/plm_trials_deidentified.csv, and data/plm_timecourse_deidentified.csv (see data/data_dictionary.csv).
#        The de-identified data files are available from the corresponding author upon reasonable request;
#        place them in data/ before running. Base R only; no packages needed.
# Usage: set the working directory to the project folder (the one containing data/, R/, results/),
#        then source this file, or run from that folder: Rscript R/savhs_aces_plm_analysis.R
# Output: printed results plus CSV tables in results/supplemental_tables/

dir.create("results/supplemental_tables", recursive = TRUE, showWarnings = FALSE)
d  <- read.csv("data/savhs_aces_plm_deidentified.csv", stringsAsFactors = FALSE)
A  <- subset(d, include_primary == 1)          # n = 33 (one extreme outlier and one participant without ACEs data excluded)
A$ACE_group <- factor(A$ACE_group, levels = c("0", "1-3", "4+"))
# Integrity checks: stop if the dataset is not the expected one
stopifnot(nrow(d) == 35, nrow(A) == 33, !anyDuplicated(d$participant),
          all(as.vector(table(A$ACE_group)) == c(10, 18, 5)), all(as.vector(table(A$sex)) == c(18, 15)))
cat("Analytic n =", nrow(A), "\n"); print(table(A$ACE_group)); print(table(A$sex))

OUT <- c("LBF_baseline", "LBF_max", "LBF_dpeak", "LBF_AUC60", "LBF_AUC30")
OUT4 <- OUT[1:4]   # the four outcomes reported in the manuscript and supplement (Holm family); LBF_AUC30 is computed for the record only
EXP <- c("ACE_conventional_0to9", "ACE_total_0to14")
out <- list()

# ---- 1. Spearman, sex-adjusted linear regression, partial Spearman ----
partial_spearman <- function(x, y, z) {
  rx <- resid(lm(rank(x) ~ z)); ry <- resid(lm(rank(y) ~ z))
  r <- cor(rx, ry); n <- length(x); t <- r * sqrt((n - 3) / (1 - r^2))
  c(r = r, p = 2 * pt(-abs(t), n - 3))
}
for (e in EXP) for (o in OUT) {
  s  <- suppressWarnings(cor.test(A[[e]], A[[o]], method = "spearman", exact = FALSE))
  f  <- lm(A[[o]] ~ A[[e]] + A$sex_female); cf <- summary(f)$coefficients; ci <- confint(f)[2, ]
  ps <- partial_spearman(A[[e]], A[[o]], A$sex_female)
  out[[length(out) + 1]] <- data.frame(analysis = "continuous", exposure = e, outcome = o, n = nrow(A),
    spearman_rho = s$estimate, spearman_p = s$p.value,
    beta_per_ACE_sexadj = cf[2, 1], CI95_low = ci[1], CI95_high = ci[2], p_sexadj = cf[2, 4],
    partial_spearman_rho = ps["r"], partial_spearman_p = ps["p"])
}
cont <- do.call(rbind, out); rownames(cont) <- NULL
cat("\n==== Continuous ACE analyses ====\n"); print(format(cont, digits = 3))

# ---- 2. ACE groups: Kruskal-Wallis, 0 vs 4+ Mann-Whitney + Hedges g, sex-adjusted ANCOVA and EMMs ----
hedges_g <- function(a, b) { n1 <- length(a); n2 <- length(b)
  sp <- sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (n1 + n2 - 2)); (mean(b) - mean(a)) / sp * (1 - 3 / (4 * (n1 + n2) - 9)) }
hedges_g_ci <- function(a, b) {   # approximate 95% CI (large-sample SE of g)
  n1 <- length(a); n2 <- length(b); g <- hedges_g(a, b)
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2))); c(g = g, low = g - 1.96 * se, high = g + 1.96 * se) }
grp <- list()
for (o in OUT) {
  y <- A[[o]]; g <- A$ACE_group; sx <- A$sex_female
  kwt <- kruskal.test(y ~ g); kw <- kwt$p.value; eps <- unname(kwt$statistic) / (length(y) - 1)
  gci <- hedges_g_ci(y[g == "0"], y[g == "4+"])
  mw <- suppressWarnings(wilcox.test(y[g == "0"], y[g == "4+"])$p.value)  # exact when no ties (matches scipy)
  f  <- lm(y ~ g + sx); f0 <- lm(y ~ sx); an <- anova(f0, f)
  nd <- data.frame(g = factor(levels(g), levels = levels(g)), sx = mean(sx))
  pr <- predict(f, newdata = nd, se.fit = TRUE); cf <- summary(f)$coefficients
  grp[[o]] <- data.frame(outcome = o,
    mean_0 = mean(y[g == "0"]), mean_1to3 = mean(y[g == "1-3"]), mean_4plus = mean(y[g == "4+"]),
    KW_H = unname(kwt$statistic), KW_p = kw, epsilon_sq = eps, MW_p_0vs4plus = mw,
    hedges_g_4plus_vs_0 = gci[["g"]], g_CI95_low = gci[["low"]], g_CI95_high = gci[["high"]],
    ANCOVA_F = an$F[2], ANCOVA_p = an$`Pr(>F)`[2],
    EMM_0 = pr$fit[1], EMM_1to3 = pr$fit[2], EMM_4plus = pr$fit[3],
    SE_0 = pr$se.fit[1], SE_1to3 = pr$se.fit[2], SE_4plus = pr$se.fit[3],
    p_4plus_vs_0_sexadj = cf["g4+", 4], p_1to3_vs_0_sexadj = cf["g1-3", 4])
}
grp <- do.call(rbind, grp); rownames(grp) <- NULL
cat("\n==== ACE group analyses (0 / 1-3 / 4+) ====\n"); print(format(grp, digits = 3))

# ---- 3. Table 1 by ACE group (mean (SD) or median [IQR] chosen by Shapiro-Wilk; Kruskal-Wallis P for all, given n = 5 in the 4+ group) ----
T1 <- c(# Table 1: demographics, sleep, diet
        "age_y", "BMI", "SES_childhood", "SES_adulthood", "SES_lifetime",
        "TST_h", "sleep_efficiency_pct", "sleep_midpoint_clock_h", "TST_SD_h", "sleep_onset_SD_h", "sleep_midpoint_SD_h",
        "PSQI_global", "ESS",
        "energy_kcal", "sodium_mg_per1000kcal", "potassium_mg_per1000kcal", "fiber_g_per1000kcal",
        "fat_pct_kcal", "carb_pct_kcal", "protein_pct_kcal", "sfa_pct_kcal", "HEI2015_total",
        # Table 2: cardiometabolic and vascular
        "SBP_mmHg", "DBP_mmHg", "glucose_mgdl", "insulin_uUmL", "HOMA_IR",
        "TC_mgdl", "HDL_mgdl", "LDL_mgdl", "TG_mgdl", "femoral_diameter_cm", "LBF_baseline")
fmt <- function(x, normal) if (normal) sprintf("%.1f (%.1f)", mean(x), sd(x)) else
  sprintf("%.1f [%.1f, %.1f]", median(x), quantile(x, .25), quantile(x, .75))
t1 <- lapply(T1, function(v) {
  x <- A[[v]]; ok <- !is.na(x); xx <- x[ok]; gg <- droplevels(A$ACE_group[ok])
  normal <- shapiro.test(xx)$p.value > 0.05
  kt <- kruskal.test(xx ~ gg)
  data.frame(variable = v, n = length(xx), summary = if (normal) "mean (SD)" else "median [IQR]",
    all = fmt(xx, normal), ACE_0 = fmt(xx[gg == "0"], normal), ACE_1to3 = fmt(xx[gg == "1-3"], normal),
    ACE_4plus = fmt(xx[gg == "4+"], normal), p = kt$p.value, epsilon_sq = unname(kt$statistic) / (length(xx) - 1))
})
t1 <- do.call(rbind, t1)
sx <- table(A$ACE_group, A$sex); fisher_p <- fisher.test(sx)$p.value
cat("\nSex by group (Fisher exact p =", signif(fisher_p, 3), ")\n"); print(sx)
t1 <- rbind(data.frame(variable = "female_male_n", n = nrow(A), summary = "n female / n male",
  all = paste(sum(A$sex == "Female"), "/", sum(A$sex == "Male")),
  ACE_0 = paste(sx["0", "Female"], "/", sx["0", "Male"]), ACE_1to3 = paste(sx["1-3", "Female"], "/", sx["1-3", "Male"]),
  ACE_4plus = paste(sx["4+", "Female"], "/", sx["4+", "Male"]), p = fisher_p, epsilon_sq = NA), t1)
cat("\n==== Tables 1 and 2 (P: Kruskal-Wallis; sex: Fisher exact) ====\n"); print(t1, right = FALSE)

# ---- 4. Exploratory (supplement): Spearman of ACEs and LBF outcomes with covariates ----
COV <- c("age_y", "BMI", "SES_lifetime", "SBP_mmHg", "DBP_mmHg", "HOMA_IR", "TC_mgdl", "LDL_mgdl",
         "sodium_mg_per1000kcal", "potassium_mg_per1000kcal", "fiber_g_per1000kcal", "HEI2015_total",
         "TST_h", "sleep_efficiency_pct", "PSQI_global", "ESS")
ex <- expand.grid(covariate = COV, with = c("ACE_conventional_0to9", "LBF_dpeak", "LBF_AUC60", "LBF_AUC30"), stringsAsFactors = FALSE)
ex <- do.call(rbind, lapply(seq_len(nrow(ex)), function(i) {
  x <- A[[ex$covariate[i]]]; y <- A[[ex$with[i]]]; ok <- complete.cases(x, y)
  s <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.frame(ex[i, ], n = sum(ok), rho = unname(s$estimate), p = s$p.value) }))
cat("\n==== Exploratory correlations ====\n"); print(format(ex, digits = 3))

# ---- 5. Sensitivity: rule-based trial exclusion and LVC ----
sens <- do.call(rbind, lapply(c("LBF_dpeak_rulebased", "LBF_AUC60_rulebased", "LBF_AUC30_rulebased",
                                "LVC_dpeak", "LVC_AUC60", "LVC_AUC30"), function(o) {
  ok <- complete.cases(A$ACE_conventional_0to9, A[[o]])
  s <- suppressWarnings(cor.test(A$ACE_conventional_0to9[ok], A[[o]][ok], method = "spearman", exact = FALSE))
  data.frame(outcome = o, n = sum(ok), rho = unname(s$estimate), p = s$p.value) }))
A19 <- subset(d, !is.na(ACE_conventional_0to9))   # n = 34, outlier included
sens <- rbind(sens, do.call(rbind, lapply(c("LBF_dpeak", "LBF_AUC60", "LBF_AUC30"), function(o) {
  s <- suppressWarnings(cor.test(A19$ACE_conventional_0to9, A19[[o]], method = "spearman", exact = FALSE))
  data.frame(outcome = paste0(o, "_with_outlier"), n = nrow(A19), rho = unname(s$estimate), p = s$p.value) })))
cat("\n==== Sensitivity analyses (conventional ACEs) ====\n"); print(format(sens, digits = 3))

# ---- 6. Regression diagnostics and robustness (conventional ACE + sex models) ----
hc3_p <- function(f, term = 2) {   # HC3 heteroskedasticity-robust SE (base R), t test on residual df
  X <- model.matrix(f); e <- resid(f); h <- hatvalues(f); B <- solve(crossprod(X))
  V <- B %*% crossprod(X * (e / (1 - h))) %*% B; se <- sqrt(diag(V))[term]
  2 * pt(-abs(coef(f)[term] / se), df.residual(f)) }
diag_tab <- do.call(rbind, lapply(OUT, function(o) {
  f <- lm(A[[o]] ~ A$ACE_conventional_0to9 + A$sex_female)
  data.frame(outcome = o, shapiro_resid_p = shapiro.test(resid(f))$p.value, max_cooks_d = max(cooks.distance(f)),
             p_OLS = summary(f)$coefficients[2, 4], p_HC3 = unname(hc3_p(f))) }))
h4 <- diag_tab$outcome %in% OUT4; cc4 <- cont[cont$exposure == "ACE_conventional_0to9", ]
diag_tab$holm_p_unadjusted_spearman <- NA; diag_tab$holm_p_sexadj <- NA
diag_tab$holm_p_unadjusted_spearman[h4] <- p.adjust(cc4$spearman_p[match(diag_tab$outcome[h4], cc4$outcome)], "holm")
diag_tab$holm_p_sexadj[h4] <- p.adjust(diag_tab$p_OLS[h4], "holm")
cat("\n==== Regression diagnostics, HC3 robust P, Holm-adjusted P (4 LBF outcomes) ====\n"); print(format(diag_tab, digits = 3))

# ---- 7. Exploratory: sex-stratified Spearman and age-adjusted models ----
strat <- do.call(rbind, lapply(c("Female", "Male"), function(sx) do.call(rbind, lapply(OUT, function(o) {
  B <- subset(A, sex == sx); s <- suppressWarnings(cor.test(B$ACE_conventional_0to9, B[[o]], method = "spearman", exact = FALSE))
  data.frame(sex = sx, outcome = o, n = nrow(B), rho = unname(s$estimate), p = s$p.value) }))))
cat("\n==== Sex-stratified Spearman (conventional ACEs) ====\n"); print(format(strat, digits = 3))
agead <- do.call(rbind, lapply(OUT, function(o) {
  f <- lm(A[[o]] ~ A$ACE_conventional_0to9 + A$sex_female + A$age_y); cf <- summary(f)$coefficients; ci <- confint(f)[2, ]
  data.frame(outcome = o, beta_per_ACE = cf[2, 1], CI95_low = ci[1], CI95_high = ci[2], p = cf[2, 4], row.names = NULL) }))
cat("\n==== Exploratory: outcome ~ ACE + sex + age ====\n"); print(format(agead, digits = 3))
sesad <- do.call(rbind, lapply(OUT, function(o) {
  f <- lm(A[[o]] ~ A$ACE_conventional_0to9 + A$sex_female + A$SES_lifetime); cf <- summary(f)$coefficients; ci <- confint(f)[2, ]
  data.frame(outcome = o, beta_per_ACE = cf[2, 1], CI95_low = ci[1], CI95_high = ci[2], p = cf[2, 4], row.names = NULL) }))
cat("\n==== Exploratory: outcome ~ ACE + sex + lifetime SES (SES-adjusted) ====\n"); print(format(sesad, digits = 3))

# ---- 8. Time course summary by ACE group (Figure 1A) and group effect sizes ----
tcd <- read.csv("data/plm_timecourse_deidentified.csv", stringsAsFactors = FALSE)
tcd <- merge(tcd, A[, c("participant", "ACE_group")], by = "participant")   # primary sample only
stopifnot(length(unique(tcd$participant)) == 33, all(table(tcd$participant) == 61))
tcs <- do.call(rbind, lapply(split(tcd, list(tcd$ACE_group, tcd$time_s)), function(z) {
  if (!nrow(z)) return(NULL)
  data.frame(ACE_group = z$ACE_group[1], time_s = z$time_s[1], n = nrow(z), mean = mean(z$LBF_mL_min),
             SD = sd(z$LBF_mL_min), SEM = sd(z$LBF_mL_min) / sqrt(nrow(z))) }))
tcs <- tcs[order(tcs$ACE_group, tcs$time_s), ]; rownames(tcs) <- NULL
cat("\n==== Time course (first rows; full table saved) ====\n"); print(head(tcs))
eff <- grp[, c("outcome", "KW_H", "KW_p", "epsilon_sq", "ANCOVA_p", "MW_p_0vs4plus", "hedges_g_4plus_vs_0", "g_CI95_low", "g_CI95_high")]
cat("\n==== Group effect sizes ====\n"); print(format(eff, digits = 3))

# ---- 9. Supplemental tables S1 to S5 and Supplemental Figure S1 ----
# S1/S2: Spearman of conventional and total ACEs with Table 1 / Table 2 variables
# S3: full continuous models (Figure 1) for both exposures; S4: group analyses (Figure 2) for both exposures
# S5: sensitivity analyses (conventional ACEs); Figure S1: ACEs vs LVC (beat-to-beat subset)
# Spearman 95% CI: Fisher z with the Bonett and Wright (2000) standard error, sqrt((1 + rho^2 / 2) / (n - 3))
sp_ci <- function(r, n) { se <- sqrt((1 + r^2 / 2) / (n - 3)); tanh(atanh(r) + c(-1, 1) * qnorm(0.975) * se) }
spear <- function(x, y) { ok <- complete.cases(x, y)
  s <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)); r <- unname(s$estimate); ci <- sp_ci(r, sum(ok))
  data.frame(n = sum(ok), rho = r, CI95_low = ci[1], CI95_high = ci[2], p = s$p.value) }
T1only <- T1[1:which(T1 == "HEI2015_total")]; T2only <- setdiff(T1, T1only)
corr_tab <- function(vars) do.call(rbind, lapply(vars, function(v) {
  a <- spear(A$ACE_conventional_0to9, A[[v]]); b <- spear(A$ACE_total_0to14, A[[v]])
  data.frame(variable = v, n = a$n, conv_rho = a$rho, conv_CI95_low = a$CI95_low, conv_CI95_high = a$CI95_high, conv_p = a$p,
             total_rho = b$rho, total_CI95_low = b$CI95_low, total_CI95_high = b$CI95_high, total_p = b$p) }))
S1 <- corr_tab(T1only); S2 <- corr_tab(T2only)
cat("\n==== Supplemental Table S1: ACEs vs Table 1 variables (Spearman) ====\n"); print(format(S1, digits = 3))
cat("\n==== Supplemental Table S2: ACEs vs Table 2 variables (Spearman) ====\n"); print(format(S2, digits = 3))
S3 <- do.call(rbind, lapply(EXP, function(e) do.call(rbind, lapply(OUT4, function(o) {
  f <- lm(A[[o]] ~ A[[e]] + A$sex_female); cf <- summary(f)$coefficients; ci <- confint(f)
  sp <- spear(A[[e]], A[[o]]); pc <- cont[cont$exposure == e & cont$outcome == o, ]
  data.frame(exposure = e, outcome = o, n = sp$n, rho = sp$rho, rho_CI95_low = sp$CI95_low, rho_CI95_high = sp$CI95_high, rho_p = sp$p,
    partial_rho_sex = pc$partial_spearman_rho, partial_rho_p = pc$partial_spearman_p,
    beta_ACE = cf[2, 1], beta_ACE_CI95_low = ci[2, 1], beta_ACE_CI95_high = ci[2, 2], beta_ACE_p = cf[2, 4],
    beta_female = cf[3, 1], beta_female_CI95_low = ci[3, 1], beta_female_CI95_high = ci[3, 2], beta_female_p = cf[3, 4],
    intercept = cf[1, 1], R2 = summary(f)$r.squared, adj_R2 = summary(f)$adj.r.squared, p_HC3_ACE = unname(hc3_p(f))) }))))
cat("\n==== Supplemental Table S3: continuous models (Figure 1), conventional and total ACEs ====\n"); print(format(S3, digits = 3))
A$ACE_group_total <- cut(A$ACE_total_0to14, c(-1, 0, 3, Inf), labels = c("0", "1-3", "4+"))
grp_stats <- function(gv, e) do.call(rbind, lapply(OUT4, function(o) {
  y <- A[[o]]; g <- A[[gv]]; sx <- A$sex_female
  kwt <- kruskal.test(y ~ g); gci <- hedges_g_ci(y[g == "0"], y[g == "4+"])
  mw <- suppressWarnings(wilcox.test(y[g == "0"], y[g == "4+"])$p.value)
  f <- lm(y ~ g + sx); an <- anova(lm(y ~ sx), f); cf <- summary(f)$coefficients
  ms <- function(k) c(mean(y[g == k]), sd(y[g == k]), sum(g == k))
  m0 <- ms("0"); m1 <- ms("1-3"); m4 <- ms("4+")
  data.frame(exposure = e, outcome = o, n_0 = m0[3], n_1to3 = m1[3], n_4plus = m4[3],
    mean_0 = m0[1], SD_0 = m0[2], mean_1to3 = m1[1], SD_1to3 = m1[2], mean_4plus = m4[1], SD_4plus = m4[2],
    KW_p = kwt$p.value, epsilon_sq = unname(kwt$statistic) / (length(y) - 1), ANCOVA_p = an$`Pr(>F)`[2],
    hedges_g_4plus_vs_0 = gci[["g"]], g_CI95_low = gci[["low"]], g_CI95_high = gci[["high"]], MW_p_0vs4plus = mw,
    p_4plus_vs_0_sexadj = cf["g4+", 4]) }))
S4 <- rbind(grp_stats("ACE_group", "ACE_conventional_0to9"), grp_stats("ACE_group_total", "ACE_total_0to14"))
cat("\nTotal ACE groups (0 / 1-3 / 4+):\n"); print(table(A$ACE_group_total))
cat("\n==== Supplemental Table S4: group analyses (Figure 2), conventional and total ACE groups ====\n"); print(format(S4, digits = 3))
cc <- subset(cont, exposure == "ACE_conventional_0to9")
pick <- function(df, o, col) df[[col]][df$outcome == o]
S5 <- do.call(rbind, lapply(OUT4, function(o) data.frame(outcome = o,
  primary_rho = pick(cc, o, "spearman_rho"), primary_p = pick(cc, o, "spearman_p"),
  holm_p_unadjusted = pick(diag_tab, o, "holm_p_unadjusted_spearman"),
  primary_beta_sexadj = pick(cc, o, "beta_per_ACE_sexadj"), primary_p_sexadj = pick(cc, o, "p_sexadj"),
  holm_p_sexadj = pick(diag_tab, o, "holm_p_sexadj"), p_HC3_sexadj = pick(diag_tab, o, "p_HC3"),
  rulebased_rho = spear(A$ACE_conventional_0to9, A[[paste0(o, "_rulebased")]])$rho, rulebased_p = spear(A$ACE_conventional_0to9, A[[paste0(o, "_rulebased")]])$p,
  outlier_rho = spear(A19$ACE_conventional_0to9, A19[[o]])$rho, outlier_p = spear(A19$ACE_conventional_0to9, A19[[o]])$p,
  female_rho = strat$rho[strat$sex == "Female" & strat$outcome == o], female_p = strat$p[strat$sex == "Female" & strat$outcome == o],
  male_rho = strat$rho[strat$sex == "Male" & strat$outcome == o], male_p = strat$p[strat$sex == "Male" & strat$outcome == o])))
cat("\n==== Supplemental Table S5: sensitivity analyses (conventional ACEs) ====\n"); print(format(S5, digits = 3))
LVC <- c("LVC_baseline", "LVC_max", "LVC_dpeak", "LVC_AUC30", "LVC_AUC60")
FS1 <- do.call(rbind, lapply(LVC, function(v) { B <- A[!is.na(A[[v]]), ]
  f <- lm(B[[v]] ~ B$ACE_conventional_0to9 + B$sex_female); cf <- summary(f)$coefficients; ci <- confint(f)[2, ]
  cbind(outcome = v, spear(A$ACE_conventional_0to9, A[[v]]), beta_ACE_sexadj = cf[2, 1], beta_CI95_low = ci[1], beta_CI95_high = ci[2], beta_p = cf[2, 4]) }))
lvc_n <- table(A$ACE_group[!is.na(A$LVC_dpeak)]); cat("\nLVC subset by ACE group:\n"); print(lvc_n)
cat("\n==== Supplemental Figure S1: conventional ACEs vs LVC (Spearman, beat-to-beat subset) ====\n"); print(format(FS1, digits = 3))

# ---- 10. Rule-based trial exclusion: trial-to-trial CV before and after (values cited in the Supplemental Table S5 legend) ----
# Rule (applied separately to each outcome, three valid trials only): if the trial-to-trial CV exceeds 20%,
# drop the trial farthest from the median when doing so lowers the CV. CV = SD / |mean| (SD with n - 1).
TR <- read.csv("data/plm_trials_deidentified.csv", stringsAsFactors = FALSE)
cvf <- function(v) if (length(v) > 1 && mean(v) != 0) sd(v) / abs(mean(v)) else NA
rule_fn <- function(v) { v <- v[!is.na(v)]; c0 <- cvf(v); keep <- v; drop <- NA
  if (length(v) == 3 && c0 > 0.20) { i <- which.max(abs(v - median(v))); k2 <- v[-i]
    if (cvf(k2) < c0) { keep <- k2; drop <- i } }
  c(mean_all = mean(v), cv_all = c0, mean_rule = mean(keep), cv_rule = cvf(keep), dropped = drop) }
S6p <- do.call(rbind, lapply(OUT4, function(o) do.call(rbind, lapply(A$participant, function(id) {
  r <- rule_fn(TR[[o]][TR$participant == id]); data.frame(outcome = o, participant = id, t(r)) }))))
for (o in OUT4) { z <- S6p[S6p$outcome == o, ]; m <- match(z$participant, A$participant)   # integrity: matches the analysis file
  stopifnot(isTRUE(all.equal(z$mean_all, A[[o]][m])), isTRUE(all.equal(z$mean_rule, A[[paste0(o, "_rulebased")]][m]))) }
S6 <- do.call(rbind, lapply(OUT4, function(o) { z <- S6p[S6p$outcome == o, ]; d <- !is.na(z$dropped)
  data.frame(outcome = o, n = nrow(z), n_three_trials = sum(!is.na(z$cv_all) & table(TR$participant[!is.na(TR[[o]])])[z$participant] == 3),
    cv_all_mean = 100 * mean(z$cv_all), cv_all_median = 100 * median(z$cv_all), n_cv_all_over20 = sum(z$cv_all > 0.20),
    n_trial_dropped = sum(d), cv_rule_mean = 100 * mean(z$cv_rule), cv_rule_median = 100 * median(z$cv_rule), n_cv_rule_over20 = sum(z$cv_rule > 0.20)) }))
cat("\n==== Rule-based trial exclusion: trial-to-trial CV before and after (Supplemental Table S5 legend) ====\n"); print(format(S6, digits = 3))

# ---- 11. Figure 1 regression lines: unadjusted least-squares fits drawn in panels D and E ----
fig1_fit <- do.call(rbind, lapply(OUT4, function(o) { f <- lm(A[[o]] ~ A$ACE_conventional_0to9)
  data.frame(outcome = o, slope = coef(f)[2], intercept = coef(f)[1], R2 = summary(f)$r.squared, p = summary(f)$coefficients[2, 4], row.names = NULL) }))
cat("\n==== Figure 1: unadjusted least-squares fits (Y = slope * ACE + intercept) ====\n"); print(format(fig1_fit, digits = 3))

write.csv(cont, "results/supplemental_tables/continuous.csv", row.names = FALSE)
write.csv(diag_tab, "results/supplemental_tables/diagnostics_robustness.csv", row.names = FALSE)
write.csv(tcs,  "results/supplemental_tables/timecourse_summary.csv", row.names = FALSE)
write.csv(eff,  "results/supplemental_tables/group_effect_sizes.csv", row.names = FALSE)
write.csv(grp,  "results/supplemental_tables/groups.csv", row.names = FALSE)
write.csv(t1,   "results/supplemental_tables/table1.csv", row.names = FALSE)
write.csv(ex,   "results/supplemental_tables/exploratory.csv", row.names = FALSE)
write.csv(strat, "results/supplemental_tables/sex_stratified.csv", row.names = FALSE)
write.csv(agead, "results/supplemental_tables/age_adjusted.csv", row.names = FALSE)
write.csv(sesad, "results/supplemental_tables/ses_adjusted.csv", row.names = FALSE)
write.csv(sens, "results/supplemental_tables/sensitivity.csv", row.names = FALSE)
write.csv(S1,   "results/supplemental_tables/supp_table_S1_ACEs_vs_Table1.csv", row.names = FALSE)
write.csv(S2,   "results/supplemental_tables/supp_table_S2_ACEs_vs_Table2.csv", row.names = FALSE)
write.csv(S3,   "results/supplemental_tables/supp_table_S3_continuous_models.csv", row.names = FALSE)
write.csv(S4,   "results/supplemental_tables/supp_table_S4_group_analyses.csv", row.names = FALSE)
write.csv(S5,   "results/supplemental_tables/supp_table_S5_sensitivity.csv", row.names = FALSE)
write.csv(S6,   "results/supplemental_tables/rule_based_cv_summary.csv", row.names = FALSE)
write.csv(fig1_fit, "results/supplemental_tables/figure1_regression_lines.csv", row.names = FALSE)
write.csv(FS1,  "results/supplemental_tables/supp_figure_S1_LVC_correlations.csv", row.names = FALSE)
cat("\nDone.", R.version.string, "\n")
