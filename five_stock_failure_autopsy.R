# =============================================================================
# five_stock_failure_autopsy.R
#
# "Why does multivariate return prediction fail on five same-industry stocks?"
#
# An autopsy in five sections:
#   S1. One dominant factor: PCA eigenvalues vs the Marchenko-Pastur noise band
#   S2. Residuals after the common factor: correlation collapses toward identity
#   S3. VAR lag structure does not replicate across subsamples
#   S4. Cross-validated VAR forecasts lose to naive benchmarks (returns)
#   S5. Control: the SAME pipeline on squared returns (volatility proxy),
#       where forecastability genuinely exists
#
# Methods follow Hyndman & Athanasopoulos, "Forecasting: Principles and
# Practice" (3rd ed): ch. 5 (evaluation, TSCV), ch. 9 (stationarity),
# ch. 12.3 (VAR).
#
# NOT trading advice. The expected headline result is that return forecasts
# do NOT beat naive; that is the point of the exercise.
# =============================================================================

# ---- packages ---------------------------------------------------------------
# install.packages(c("tidyquant", "tidyverse", "tsibble", "fable", "fabletools",
#                    "feasts", "vars", "urca"))
library(tidyquant)   # data download
library(tidyverse)
library(tsibble)
library(fable)       # NAIVE, MEAN, VAR models + forecasting
library(fabletools)
library(feasts)
library(vars)        # classical VAR inference: lag selection, Granger tests

# ---- configuration ----------------------------------------------------------
# Five stocks, one industry. Defaults: US oil & gas majors.
# Other classic high-intra-correlation choices:
#   banks: c("JPM","BAC","C","WFC","GS")
#   semis: c("NVDA","AMD","AVGO","TXN","QCOM")
TICKERS    <- c("XOM", "CVX", "COP", "SLB", "EOG")
DATE_FROM  <- "2018-01-01"
DATE_TO    <- Sys.Date()
MAX_VAR_P  <- 5        # max VAR lag order considered
CV_INIT    <- 750      # initial training window for TSCV (~3 trading years)
CV_STEP    <- 21       # re-fit roughly monthly to keep runtime sane

set.seed(1)

# ---- data: prices -> log returns, trading-day index -------------------------
prices <- tq_get(TICKERS, from = DATE_FROM, to = DATE_TO) |>
  dplyr::select(symbol, date, adjusted)

returns_long <- prices |>
  group_by(symbol) |>
  arrange(date) |>
  mutate(ret = log(adjusted) - lag(log(adjusted))) |>
  ungroup() |>
  drop_na(ret)

# Wide matrix of returns, complete cases only (aligned trading days).
returns_wide <- returns_long |>
  dplyr::select(symbol, date, ret) |>
  pivot_wider(names_from = symbol, values_from = ret) |>
  drop_na()

# fable needs a regular index; calendar dates skip weekends/holidays,
# so index by trading-day number instead.
returns_ts <- returns_wide |>
  mutate(t = row_number()) |>
  as_tsibble(index = t)

R  <- returns_wide |> dplyr::select(-date) |> as.matrix()
Tn <- nrow(R)
N  <- ncol(R)
cat(sprintf("Loaded %d trading days x %d stocks\n", Tn, N))

# =============================================================================
# S1. PCA vs Marchenko-Pastur: how much of the correlation is one factor,
#     and how many eigenvalues escape the pure-noise band?
# =============================================================================
C_mat  <- cor(R)
eig    <- eigen(C_mat, symmetric = TRUE)
q      <- N / Tn
mp_lo  <- (1 - sqrt(q))^2   # Marchenko-Pastur band for a random correlation
mp_hi  <- (1 + sqrt(q))^2   # matrix with aspect ratio q = N/T

s1_table <- tibble(
  component      = paste0("PC", seq_len(N)),
  eigenvalue     = eig$values,
  var_explained  = eig$values / N,
  above_noise    = eig$values > mp_hi
)
cat("\n--- S1: eigenvalue spectrum vs Marchenko-Pastur noise band ---\n")
cat(sprintf("MP noise band: [%.3f, %.3f]\n", mp_lo, mp_hi))
print(s1_table)
cat(sprintf("PC1 alone explains %.1f%% of total variance.\n",
            100 * s1_table$var_explained[1]))

p_s1 <- ggplot(s1_table, aes(component, eigenvalue)) +
  geom_col() +
  geom_hline(yintercept = mp_hi, linetype = "dashed") +
  labs(title = "S1: Eigenvalues vs Marchenko-Pastur noise ceiling (dashed)",
       subtitle = "Eigenvalues below the dashed line are indistinguishable from noise",
       y = "Eigenvalue of correlation matrix", x = NULL)
print(p_s1)

# =============================================================================
# S2. Strip the common factor; what correlation is left?
# =============================================================================
pc1_scores <- R %*% eig$vectors[, 1]
resid_mat  <- apply(R, 2, function(col) residuals(lm(col ~ pc1_scores)))
C_resid    <- cor(resid_mat)

offdiag <- function(m) m[lower.tri(m)]
cat("\n--- S2: pairwise correlations before vs after removing PC1 ---\n")
cat(sprintf("Mean |off-diagonal correlation|  raw: %.3f   after PC1 removed: %.3f\n",
            mean(abs(offdiag(C_mat))), mean(abs(offdiag(C_resid)))))
cat("Residual correlation matrix (should be near identity):\n")
print(round(C_resid, 3))

# =============================================================================
# S3. Does VAR lag structure replicate? Fit on each half; compare which
#     coefficients are 'significant'.
# =============================================================================
half   <- floor(Tn / 2)
fit_h1 <- vars::VAR(R[1:half, ],          lag.max = MAX_VAR_P, ic = "AIC")
fit_h2 <- vars::VAR(R[(half + 1):Tn, ],   lag.max = MAX_VAR_P, ic = "AIC")

sig_coefs <- function(fit, alpha = 0.05) {
  # names of slope coefficients (excluding const) with p < alpha, across equations
  out <- character(0)
  for (eq in names(fit$varresult)) {
    cf <- summary(fit$varresult[[eq]])$coefficients
    cf <- cf[rownames(cf) != "const", , drop = FALSE]
    hits <- rownames(cf)[cf[, 4] < alpha]
    if (length(hits)) out <- c(out, paste(eq, hits, sep = " <- "))
  }
  out
}

s3_h1 <- sig_coefs(fit_h1)
s3_h2 <- sig_coefs(fit_h2)
overlap <- intersect(s3_h1, s3_h2)

cat("\n--- S3: 'significant' (p<.05) VAR coefficients, first vs second half ---\n")
cat(sprintf("Half 1: VAR(p=%d), %d significant slope coefficients\n",
            fit_h1$p, length(s3_h1)))
cat(sprintf("Half 2: VAR(p=%d), %d significant slope coefficients\n",
            fit_h2$p, length(s3_h2)))
cat(sprintf("Coefficients significant in BOTH halves: %d\n", length(overlap)))
if (length(overlap)) print(overlap)
n_tests <- N * (N * max(fit_h1$p, fit_h2$p))
cat(sprintf("(For reference: ~%d coefficients tested per half; at alpha=0.05,\n",
            n_tests))
cat(sprintf(" ~%.0f false positives are expected from noise alone.)\n",
            0.05 * n_tests))

# Granger causality, full sample, for completeness
fit_full <- vars::VAR(R, lag.max = MAX_VAR_P, ic = "AIC")
cat(sprintf("\nFull-sample VAR order chosen by AIC: p = %d\n", fit_full$p))
cat("Granger tests (each stock vs the rest):\n")
for (s in colnames(R)) {
  g <- vars::causality(fit_full, cause = s)$Granger
  cat(sprintf("  %-5s Granger-causes the others: p = %.3f\n", s, g$p.value))
}

# =============================================================================
# S4. The punchline: rolling-origin (expanding window) one-step forecasts,
#     VAR vs naive benchmarks, on RETURNS. (fpp3 ch. 5 discipline, implemented
#     as an explicit loop with vars::VAR to avoid fable version quirks.)
#
#     naive: tomorrow = today          (random-walk benchmark)
#     mean : tomorrow = training mean  (white-noise benchmark)
#     var  : VAR(p), p chosen by AIC on each training window
# =============================================================================
run_forecast_comparison <- function(M, label) {
  origins <- seq(CV_INIT, nrow(M) - 1, by = CV_STEP)
  e_naive <- e_mean <- e_var <- NULL

  for (o in origins) {
    train  <- M[1:o, , drop = FALSE]
    actual <- M[o + 1, ]

    fit <- tryCatch(vars::VAR(train, lag.max = MAX_VAR_P, ic = "AIC"),
                    error = function(e) NULL)
    pred_var <- if (is.null(fit)) rep(NA_real_, ncol(M)) else
      vapply(predict(fit, n.ahead = 1)$fcst,
             function(f) f[1, "fcst"], numeric(1))[colnames(M)]

    e_naive <- rbind(e_naive, actual - train[o, ])
    e_mean  <- rbind(e_mean,  actual - colMeans(train))
    e_var   <- rbind(e_var,   actual - pred_var)
  }

  rmse <- function(e) sqrt(mean(e^2, na.rm = TRUE))
  mae  <- function(e) mean(abs(e),  na.rm = TRUE)
  acc <- tibble(
    .model = c("naive", "mean", "var"),
    RMSE   = c(rmse(e_naive), rmse(e_mean), rmse(e_var)),
    MAE    = c(mae(e_naive),  mae(e_mean),  mae(e_var))
  ) |> arrange(RMSE)

  cat(sprintf("\n--- %s: one-step rolling-origin accuracy over %d origins (lower is better) ---\n",
              label, length(origins)))
  print(acc)
  invisible(acc)
}

acc_returns <- run_forecast_comparison(R, "S4 RETURNS")

# =============================================================================
# S5. Control: volatility forecasting done properly.
#
#     Target: FORWARD 21-day realized variance (mean of squared returns over
#     the next ~month). Daily squared returns are far too noisy a proxy for
#     variance -- a single crash day dominates RMSE -- so evaluating against
#     the averaged target is standard practice in the volatility literature.
#
#     Forecasters:
#       mean     : unconditional mean of training squared returns (no dynamics)
#       trailing : trailing 21-day realized variance (pure persistence)
#       ewma     : RiskMetrics EWMA, lambda = 0.94 (industry benchmark)
#
#     If volatility persistence is real, trailing/ewma should beat mean here
#     even though nothing beat mean on returns in S4.
# =============================================================================
VOL_H      <- 21    # realized-variance horizon (trading days)
EWMA_LAMBDA <- 0.94

ewma_last <- function(x, lambda) {
  s <- x[1]
  for (i in 2:length(x)) s <- lambda * s + (1 - lambda) * x[i]
  s
}

run_vol_comparison <- function(R, label) {
  sq <- R^2
  origins <- seq(CV_INIT, nrow(sq) - VOL_H, by = CV_STEP)
  e_mean <- e_trail <- e_ewma <- NULL

  for (o in origins) {
    target <- colMeans(sq[(o + 1):(o + VOL_H), , drop = FALSE])

    f_mean  <- colMeans(sq[1:o, , drop = FALSE])
    f_trail <- colMeans(sq[(o - VOL_H + 1):o, , drop = FALSE])
    f_ewma  <- apply(sq[1:o, , drop = FALSE], 2, ewma_last, lambda = EWMA_LAMBDA)

    e_mean  <- rbind(e_mean,  target - f_mean)
    e_trail <- rbind(e_trail, target - f_trail)
    e_ewma  <- rbind(e_ewma,  target - f_ewma)
  }

  rmse <- function(e) sqrt(mean(e^2, na.rm = TRUE))
  mae  <- function(e) mean(abs(e),  na.rm = TRUE)
  acc <- tibble(
    .model = c("mean", "trailing", "ewma"),
    RMSE   = c(rmse(e_mean), rmse(e_trail), rmse(e_ewma)),
    MAE    = c(mae(e_mean),  mae(e_trail),  mae(e_ewma))
  ) |> arrange(RMSE)

  cat(sprintf("\n--- %s: %d-day-ahead realized variance, %d origins (lower is better) ---\n",
              label, VOL_H, length(origins)))
  print(acc)
  invisible(acc)
}

acc_vol <- run_vol_comparison(R, "S5 FORWARD REALIZED VARIANCE")

# =============================================================================
# Summary
# =============================================================================
cat("\n================= AUTOPSY SUMMARY =================\n")
cat(sprintf("S1: PC1 explains %.0f%% of variance; %d of %d eigenvalues exceed the noise band.\n",
            100 * s1_table$var_explained[1], sum(s1_table$above_noise), N))
cat(sprintf("S2: mean |pairwise corr| falls from %.2f to %.2f once PC1 is removed.\n",
            mean(abs(offdiag(C_mat))), mean(abs(offdiag(C_resid)))))
cat(sprintf("S3: %d significant VAR coefficients replicate across halves (chance-expected ~%.1f).\n",
            length(overlap), 0.05 * length(s3_h1)))
cat("S4: see table above -- expected: mean/naive beat VAR on returns (no mean dynamics).\n")
cat("S5: see table above -- expected: trailing/EWMA beat mean on forward realized\n")
cat("    variance (volatility persistence is real).\n")
cat("Conclusion template: the co-movement is one unforecastable factor (S1),\n")
cat("what remains is idiosyncratic (S2), apparent lag structure is unstable (S3),\n")
cat("forecasts confirm no exploitable mean dynamics (S4), and the methods are\n")
cat("sound because persistence models find real structure in volatility once a\n")
cat("proper (averaged) target is used (S5).\n")

