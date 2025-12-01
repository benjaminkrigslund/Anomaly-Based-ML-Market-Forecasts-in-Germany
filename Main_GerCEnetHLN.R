# ===================== Germany C-ENet OOS (with HLN) =====================
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(glmnet)
  library(sandwich)
  library(ggplot2)
})

# ------------------------------ CONFIG -----------------------------------
CONFIG <- list(
  # Provide your file paths (columns required: date, location, freq, weighting, name, ret)
  anom_path = "[deu]_[all_factors]_[monthly]_[vw_cap].csv",  # anomalies: date,name,ret (long format)
  mkt_path  = "[deu]_[mkt]_[monthly]_[vw_cap].csv",          # market or market-excess: date,name,ret
  
  # If your market file is NOT excess (MKT – RF), set FALSE and provide rf_path with cols: date, rf
  assume_mkt_is_excess = TRUE,
  rf_path = NULL,
  
  # Filters that must match your files
  location  = "deu",
  freq      = "monthly",
  weighting = "vw_cap",
  
  # Backtest knobs
  min_train_years = 15,                 # expanding-window warm-up (years)
  K_forward       = 10,                 # forward-CV folds (4–8 is typical)
  alpha_grid      = c(seq(0,1,0.05)),   # ridge … lasso
  lambda_path     = NULL,               # NULL = let glmnet build its own path (recommended)
  coverage_threshold = 0.95,            # drop predictors with <95% non-missing overall
  seed = 123,
  
  # Outputs
  out_panel_csv  = "cenet_oos_panel.csv",
  out_metrics_csv = "cenet_oos_metrics.csv",
  make_plots = TRUE,
  out_plot_prefix = "cenet_"
)

# ------------------------------ HELPERS -----------------------------------
hac_lag <- function(T) max(1, floor(T^(1/3)))

# Train-based prep (no leakage): drop all-NA cols, impute train-mean NAs, drop zero-variance,
# then apply same columns & means to 'others'
prep_with_train_stats <- function(X_train, X_other_list = list()) {
  if (is.null(dim(X_train))) {
    return(list(X_train = matrix(numeric(0), nrow = length(X_train), ncol = 0),
                X_others = lapply(X_other_list, function(o) matrix(numeric(0), nrow = nrow(o), ncol = 0))))
  }
  keep1 <- which(colSums(!is.na(X_train)) > 0)
  X_train <- X_train[, keep1, drop = FALSE]
  if (ncol(X_train) == 0) {
    X_others <- lapply(X_other_list, function(o) matrix(numeric(0), nrow = nrow(o), ncol = 0))
    return(list(X_train = X_train, X_others = X_others))
  }
  cm <- suppressWarnings(apply(X_train, 2, function(z) mean(z, na.rm = TRUE)))
  for (j in seq_along(cm)) {
    idx_na <- which(is.na(X_train[, j]))
    if (length(idx_na)) X_train[idx_na, j] <- cm[j]
  }
  sds <- suppressWarnings(apply(X_train, 2, sd))
  keep2 <- which(is.finite(sds) & sds > 0)
  X_train <- X_train[, keep2, drop = FALSE]
  if (ncol(X_train) == 0) {
    X_others <- lapply(X_other_list, function(o) matrix(numeric(0), nrow = nrow(o), ncol = 0))
    return(list(X_train = X_train, X_others = X_others))
  }
  cm <- cm[keep2]
  
  X_others <- lapply(X_other_list, function(Xo) {
    Xo <- Xo[, keep1, drop = FALSE]
    Xo <- Xo[, keep2, drop = FALSE]
    for (j in seq_along(cm)) {
      idx_na <- which(is.na(Xo[, j]))
      if (length(idx_na)) Xo[idx_na, j] <- cm[j]
    }
    Xo
  })
  list(X_train = X_train, X_others = X_others)
}

make_forward_splits <- function(Tn, K = 6) {
  K <- max(2, min(K, Tn - 2))
  cuts <- floor(seq(0, Tn, length.out = K + 1))
  lapply(1:K, function(k) {
    list(train = seq_len(cuts[k]), valid = seq.int(cuts[k] + 1, cuts[k + 1]))
  })
}

# Forward-CV with support for lambda_path=NULL (uses a common λ grid from first split)
cv_lambda_forward <- function(X, y, alpha_val, lambdas = NULL, K = 6, n_grid = 60) {
  Tn <- nrow(X)
  if (Tn < 12) return(if (is.null(lambdas)) 1e-2 else lambdas[length(lambdas)])
  splits <- make_forward_splits(Tn, K)
  
  # find first usable split
  first <- NULL
  for (sp in splits) if (length(sp$train) >= 6 && length(sp$valid) >= 1) { first <- sp; break }
  if (is.null(first)) return(if (is.null(lambdas)) 1e-2 else lambdas[length(lambdas)])
  
  prep1 <- prep_with_train_stats(X[first$train, , drop = FALSE],
                                 list(X[first$valid, , drop = FALSE]))
  Xtr1 <- prep1$X_train; Xva1 <- prep1$X_others[[1]]
  if (ncol(Xtr1) == 0) return(if (is.null(lambdas)) 1e-2 else lambdas[length(lambdas)])
  
  fit1 <- glmnet(Xtr1, y[first$train], alpha = alpha_val,
                 lambda = lambdas, intercept = TRUE, standardize = TRUE)
  lam_grid <- if (is.null(lambdas)) {
    lam_path <- sort(as.numeric(fit1$lambda), decreasing = TRUE)
    exp(seq(log(max(lam_path)), log(min(lam_path)), length.out = n_grid))
  } else {
    lambdas
  }
  
  se_cols <- rep(0, length(lam_grid)); nval_total <- 0
  PR1 <- predict(fit1, newx = Xva1, s = lam_grid)
  Yva1 <- matrix(y[first$valid], nrow = nrow(PR1), ncol = ncol(PR1))
  se_cols <- se_cols + as.numeric(colSums((Yva1 - PR1)^2))
  nval_total <- nval_total + length(first$valid)
  
  for (sp in splits) {
    if (identical(sp, first)) next
    if (length(sp$train) < 6 || length(sp$valid) < 1) next
    prep <- prep_with_train_stats(X[sp$train, , drop = FALSE],
                                  list(X[sp$valid, , drop = FALSE]))
    Xtr <- prep$X_train; Xva <- prep$X_others[[1]]
    if (ncol(Xtr) == 0) {
      pr <- rep(mean(y[sp$train]), length(sp$valid))
      se_cols <- se_cols + rep(sum((y[sp$valid] - pr)^2), length(lam_grid))
      nval_total <- nval_total + length(sp$valid)
      next
    }
    fit <- glmnet(Xtr, y[sp$train], alpha = alpha_val,
                  lambda = NULL, intercept = TRUE, standardize = TRUE)
    PR  <- predict(fit, newx = Xva, s = lam_grid)
    Yva <- matrix(y[sp$valid], nrow = nrow(PR), ncol = ncol(PR))
    se_cols <- se_cols + as.numeric(colSums((Yva - PR)^2))
    nval_total <- nval_total + length(sp$valid)
  }
  if (nval_total == 0) return(lam_grid[length(lam_grid)])
  lam_grid[which.min(se_cols)]
}

clark_west <- function(y, f0, f1, L = NULL) {
  e0 <- y - f0; e1 <- y - f1
  d  <- (e0^2 - e1^2) - (f1 - f0)^2
  reg <- lm(d ~ 1)
  if (is.null(L)) L <- hac_lag(length(d))
  Vnw <- sandwich::NeweyWest(reg, lag = L, prewhite = FALSE, adjust = TRUE)
  t  <- coef(reg)[1] / sqrt(Vnw[1,1])
  p  <- 1 - pnorm(t)  # one-sided: big model better than mean
  list(t_stat = as.numeric(t), p_value = as.numeric(p), L = L)
}

# ------------------------------ HLN (Forecast Encompassing) ---------------
# Harvey–Leybourne–Newbold (1998) modified statistic (as used by RSZ 2010)
# Tests H0: forecast in 'f_col' encompasses 'g_col' (lambda = 0)
# One-sided alternative: model g adds info (lambda > 0) => reject H0
hln_mhln <- function(y, f_col, g_col) {
  stopifnot(length(y) == length(f_col), length(y) == length(g_col))
  ok <- is.finite(y) & is.finite(f_col) & is.finite(g_col)
  y  <- y[ok]; f_col <- f_col[ok]; g_col <- g_col[ok]
  n <- length(y)
  if (n < 5) return(list(MHLN_t = NA_real_, p_value = NA_real_, n_used = n))
  
  u_i <- y - f_col
  u_j <- y - g_col
  d   <- (u_i - u_j) * u_i                 # HLN's d_{t+1}
  dbar <- mean(d)
  phi0 <- mean( (d - dbar)^2 )             # φ̂0
  V_dbar <- phi0 / n                       # Var(dbar) = φ̂0 / n
  MHLN  <- ((n - 1) / n) * dbar / sqrt(V_dbar)   # t_{n-1} approx, upper tail
  pval  <- 1 - pt(MHLN, df = n - 1)
  list(MHLN_t = as.numeric(MHLN), p_value = as.numeric(pval), n_used = n)
}

# Optional HAC-robust variant (regress d on const with NW SE) — not original HLN, but handy
hln_mhln_hac <- function(y, f_col, g_col, L = NULL) {
  stopifnot(length(y) == length(f_col), length(y) == length(g_col))
  ok <- is.finite(y) & is.finite(f_col) & is.finite(g_col)
  y  <- y[ok]; f_col <- f_col[ok]; g_col <- g_col[ok]
  n <- length(y)
  if (n < 5) return(list(t_stat = NA_real_, p_value = NA_real_, L = NA_integer_, n_used = n))
  
  u_i <- y - f_col
  u_j <- y - g_col
  d   <- (u_i - u_j) * u_i
  reg <- lm(d ~ 1)
  if (is.null(L)) L <- hac_lag(n)
  Vnw <- sandwich::NeweyWest(reg, lag = L, prewhite = FALSE, adjust = TRUE)
  t   <- coef(reg)[1] / sqrt(Vnw[1,1])
  p   <- 1 - pnorm(t)
  list(t_stat = as.numeric(t), p_value = as.numeric(p), L = L, n_used = n)
}

# ------------------------------ DATA -------------------------------------
load_data <- function(cfg = CONFIG) {
  anom <- read_csv(cfg$anom_path, show_col_types = FALSE)
  mkt  <- read_csv(cfg$mkt_path,  show_col_types = FALSE)
  
  anom <- anom %>%
    mutate(across(c(location, freq, weighting, name), tolower),
           date = as_date(date)) %>%
    filter(location == cfg$location, freq == cfg$freq, weighting == cfg$weighting) %>%
    select(date, name, ret)
  
  mkt <- mkt %>%
    mutate(across(c(location, freq, weighting, name), tolower),
           date = as_date(date)) %>%
    filter(location == cfg$location, freq == cfg$freq, weighting == cfg$weighting) %>%
    select(date, name, ret)
  
  mkt_series <- mkt %>%
    filter(name %in% c("mktrf","mkt","market","mkt_rf","excess_market")) %>%
    arrange(date) %>% select(date, ret)
  if (nrow(mkt_series) == 0) stop("No market series found with expected names.")
  
  if (!cfg$assume_mkt_is_excess) {
    if (is.null(cfg$rf_path)) stop("Provide rf_path or set assume_mkt_is_excess=TRUE")
    rf <- read_csv(cfg$rf_path, show_col_types = FALSE) %>%
      mutate(date = as_date(date)) %>% select(date, rf)
    mkt_series <- mkt_series %>% left_join(rf, by = "date") %>%
      mutate(ret = ret - rf) %>% select(date, ret)
  }
  names(mkt_series)[2] <- "MKT_RF"
  
  anom_wide <- anom %>% pivot_wider(names_from = name, values_from = ret) %>% arrange(date)
  dat <- left_join(anom_wide, mkt_series, by = "date") %>% arrange(date)
  
  # Drop sparse predictors globally (cheap safeguard)
  pred_cols <- setdiff(names(dat), c("date","MKT_RF"))
  keep <- pred_cols[sapply(dat[pred_cols], function(z) mean(!is.na(z)) >= CONFIG$coverage_threshold)]
  dat  <- dat %>% select(date, all_of(keep), MKT_RF)
  
  # Build target y_{t+1}
  dat <- dat %>% mutate(y_lead = lead(MKT_RF, 1)) %>% drop_na(y_lead)
  list(dat = dat, pred_cols = keep)
}

# ----------------------- C-ENet CORE FUNCTIONS ---------------------------
# Stage 1: Expanding-window univariate forecasts for each predictor i
build_univariate_forecasts <- function(y, X, min_train_years = 10) {
  n <- length(y)
  T0 <- min_train_years * 12
  Fhat <- matrix(NA_real_, nrow = n, ncol = ncol(X))
  colnames(Fhat) <- colnames(X)
  
  for (t in (T0 + 1):n) {
    idx_tr <- 1:(t - 1)
    y_tr <- y[idx_tr]
    x_te <- X[t, ]
    for (j in seq_len(ncol(X))) {
      x_tr_j <- X[idx_tr, j]
      ok <- is.finite(y_tr) & is.finite(x_tr_j)
      if (sum(ok) < 24L || !is.finite(x_te[j])) {
        Fhat[t, j] <- mean(y_tr[is.finite(y_tr)], na.rm = TRUE)
      } else {
        fit <- lm(y_tr[ok] ~ x_tr_j[ok])
        Fhat[t, j] <- as.numeric(coef(fit)[1] + coef(fit)[2] * x_te[j])
      }
    }
  }
  Fhat
}

# Stage 2: C-ENet = ENet on the univariate forecast panel
# C-ENet: use ENet to SELECT univariate forecasts, then equal-weight the selected ones
run_c_enet_backtest <- function(dat, pred_cols, cfg = CONFIG) {
  set.seed(cfg$seed)
  y <- dat$y_lead
  X_raw <- dat %>% select(all_of(pred_cols)) %>% as.matrix()
  n <- nrow(dat); min_train <- cfg$min_train_years * 12
  
  message("[2a/3] Building univariate forecasts (Stage 1) …")
  Fhat <- build_univariate_forecasts(y, X_raw, min_train_years = cfg$min_train_years)
  
  # Light global cap on the forecast panel (extra guard against cells gone wild)
  cap_mat <- function(M, p = 0.001) {
    for (j in seq_len(ncol(M))) {
      col <- M[, j]; fin <- is.finite(col)
      if (sum(fin) > 50) {
        lo <- quantile(col[fin], p,     na.rm = TRUE, names = FALSE)
        hi <- quantile(col[fin], 1 - p, na.rm = TRUE, names = FALSE)
        col[fin] <- pmin(pmax(col[fin], lo), hi)
        M[, j] <- col
      }
    }
    M
  }
  Fhat <- cap_mat(Fhat, p = 0.001)
  
  # Design for selection is the forecast matrix
  X <- Fhat
  
  pred_cenet <- pred_eq <- pred_mean <- rep(NA_real_, n)
  alpha_used <- lambda_used <- nnz_sel <- rep(NA_real_, n)
  
  message("[2b/3] Running expanding-window C-ENet (selection) …")
  for (t in (min_train + 1):n) {
    idx_tr <- 1:(t - 1)
    X_tr_raw <- X[idx_tr, , drop = FALSE]     # univariate forecast histories up to t-1
    y_tr <- y[idx_tr]
    x_te <- X[t, , drop = FALSE]              # univariate forecasts at time t
    
    ## Standardize forecast regressors using TRAIN-only stats
    # drop columns with all-NA or ~zero variance in training
    fin_cols <- which(colSums(is.finite(X_tr_raw)) >= 24)
    if (length(fin_cols) == 0) {
      pred_cenet[t] <- mean(y_tr); pred_eq[t] <- mean(y_tr); nnz_sel[t] <- 0
      pred_mean[t] <- mean(y_tr)
      next
    }
    X_tr_sub <- X_tr_raw[, fin_cols, drop = FALSE]
    x_te_sub <- x_te[, fin_cols, drop = FALSE]
    
    # impute train means (no leakage), drop near-zero sd, z-score
    train_means <- apply(X_tr_sub, 2, function(z) mean(z[is.finite(z)], na.rm = TRUE))
    for (j in seq_along(train_means)) {
      idx_na <- which(!is.finite(X_tr_sub[, j]))
      if (length(idx_na)) X_tr_sub[idx_na, j] <- train_means[j]
      if (!is.finite(x_te_sub[1, j])) x_te_sub[1, j] <- train_means[j]
    }
    train_sds <- apply(X_tr_sub, 2, sd)
    keep_sd <- which(is.finite(train_sds) & train_sds > 0)
    if (length(keep_sd) == 0) {
      pred_cenet[t] <- mean(y_tr); pred_eq[t] <- mean(y_tr); nnz_sel[t] <- 0
      pred_mean[t] <- mean(y_tr)
      next
    }
    X_tr_std <- scale(X_tr_sub[, keep_sd, drop = TRUE])
    x_te_std <- (x_te_sub[, keep_sd, drop = TRUE] - attr(X_tr_std, "scaled:center")) /
      attr(X_tr_std, "scaled:scale")
    
    # Pick alpha & lambda via forward-CV on standardized forecasts
    best_alpha <- NA; best_lam <- NA; best_mse <- Inf; best_fit <- NULL
    for (a in cfg$alpha_grid) {
      lam_star <- cv_lambda_forward(
        X_tr_std, y_tr,
        alpha_val = a,
        lambdas   = CONFIG$lambda_path,
        K         = CONFIG$K_forward
      )
      fit_a <- glmnet(X_tr_std, y_tr, alpha = a, lambda = lam_star,
                      intercept = TRUE, standardize = FALSE)  # already standardized
      pr_tr <- as.numeric(predict(fit_a, newx = X_tr_std, s = lam_star))
      mse_a <- mean((y_tr - pr_tr)^2)
      if (mse_a < best_mse) { best_mse <- mse_a; best_alpha <- a; best_lam <- lam_star; best_fit <- fit_a }
    }
    
    # Selected set from ENet (non-zero on standardized regressors)
    cf <- as.numeric(coef(best_fit, s = best_lam))  # intercept + betas
    sel <- which(cf[-1] != 0)  # indices in 'keep_sd' space
    nnz_sel[t] <- length(sel)
    
    # --- C-ENet forecast is EQUAL average of the selected univariate forecasts (on RAW scale)
    if (length(sel) == 0) {
      pred_cenet[t] <- mean(y_tr)  # fall back to mean if nothing selected
    } else {
      # map 'sel' back to original predictor indices via 'fin_cols' and 'keep_sd'
      sel_cols <- fin_cols[keep_sd][sel]
      f_vec <- as.numeric(x_te[1, sel_cols, drop = TRUE])  # raw univariate forecasts at time t
      pred_cenet[t] <- mean(f_vec, na.rm = TRUE)
    }
    
    # also compute simple *equal-weighted* combo across all usable forecasts (sanity check)
    pred_eq[t] <- mean(as.numeric(x_te[1, fin_cols[keep_sd], drop = TRUE]), na.rm = TRUE)
    
    pred_mean[t] <- mean(y_tr)
    alpha_used[t]  <- best_alpha
    lambda_used[t] <- as.numeric(best_lam)[1]
  }
  
  oos_idx <- which(is.finite(pred_cenet))
  panel <- tibble(
    date     = dat$date[oos_idx],
    y        = y[oos_idx],
    f_cenet  = pred_cenet[oos_idx],   # selected-average combo
    f_equal  = pred_eq[oos_idx],      # simple equal-weight combo (baseline)
    f_mean   = pred_mean[oos_idx],
    alpha    = alpha_used[oos_idx],
    lambda   = lambda_used[oos_idx],
    nnz      = nnz_sel[oos_idx]
  )
  
  # Metrics for C-ENet
  R2_OS_cenet <- 1 - mean((panel$y - panel$f_cenet)^2) / mean((panel$y - panel$f_mean)^2)
  cw_cenet <- clark_west(panel$y, panel$f_mean, panel$f_cenet)
  
  # Metrics for simple equal-weight combo (sanity baseline)
  R2_OS_equal <- 1 - mean((panel$y - panel$f_equal)^2) / mean((panel$y - panel$f_mean)^2)
  cw_equal <- clark_west(panel$y, panel$f_mean, panel$f_equal)

  # ------------------------- HLN TESTS (two-way) --------------------------
  # C-ENet vs Mean
  # H0: C-ENet encompasses Mean (reject => Mean adds info beyond C-ENet)
  hln_cenet_encomp_mean <- hln_mhln(panel$y, panel$f_cenet, panel$f_mean)
  # H0: Mean encompasses C-ENet (reject => C-ENet adds info beyond Mean)
  hln_mean_encomp_cenet <- hln_mhln(panel$y, panel$f_mean, panel$f_cenet)
  
  # Equal-weight vs Mean
  hln_equal_encomp_mean <- hln_mhln(panel$y, panel$f_equal, panel$f_mean)
  hln_mean_encomp_equal <- hln_mhln(panel$y, panel$f_mean, panel$f_equal)
  # -----------------------------------------------------------------------

  list(
    panel = panel,
    metrics = bind_rows(
      tibble(
        model  = "C-ENet (selected-average)",
        n_oos  = length(oos_idx),
        R2_OS  = R2_OS_cenet,
        cw_t   = cw_cenet$t_stat,
        cw_p   = cw_cenet$p_value,
        hac_L  = cw_cenet$L,
        avg_nnz = mean(panel$nnz, na.rm = TRUE),
        # HLN for C-ENet
        hln_encomp_mean_t = hln_cenet_encomp_mean$MHLN_t,
        hln_encomp_mean_p = hln_cenet_encomp_mean$p_value,
        hln_mean_encomp_t = hln_mean_encomp_cenet$MHLN_t,
        hln_mean_encomp_p = hln_mean_encomp_cenet$p_value
      ),
      tibble(
        model  = "Equal-weight combination",
        n_oos  = length(oos_idx),
        R2_OS  = R2_OS_equal,
        cw_t   = cw_equal$t_stat,
        cw_p   = cw_equal$p_value,
        hac_L  = cw_equal$L,
        avg_nnz = NA_real_,
        # HLN for Equal-weight
        hln_encomp_mean_t = hln_equal_encomp_mean$MHLN_t,
        hln_encomp_mean_p = hln_equal_encomp_mean$p_value,
        hln_mean_encomp_t = hln_mean_encomp_equal$MHLN_t,
        hln_mean_encomp_p = hln_mean_encomp_equal$p_value
      )
    )
  )
}

# ------------------------------- RUN -------------------------------------
run_main <- function(cfg = CONFIG) {
  message("[1/3] Loading & preparing data …")
  d <- load_data(cfg)
  
  message("[2/3] Running C-ENet backtest …")
  res <- run_c_enet_backtest(d$dat, d$pred_cols, cfg)
  
  message("[3/3] Saving outputs …")
  readr::write_csv(res$panel,   cfg$out_panel_csv)
  readr::write_csv(res$metrics, cfg$out_metrics_csv)
  
  cat("\n==== Germany Combination ENet (C-ENet) Forecasts ====\n")
  print(res$metrics)
  
  # Choose the C-ENet row to print scalar summary
  m <- res$metrics[res$metrics$model == "C-ENet (selected-average)", ]
  
  cat("\n==== Germany Combination ENet (C-ENet) Forecast ====\n")
  cat("Obs (OOS): ", m$n_oos, "\n", sep = "")
  cat(sprintf("R2_OS: %.3f %%\n", 100 * m$R2_OS))
  cat(sprintf("Clark–West t = %.2f (p = %.3f), HAC L = %d\n", m$cw_t, m$cw_p, m$hac_L))
  cat(sprintf("Avg #selected forecasts (nnz): %.1f\n", m$avg_nnz))
  cat(sprintf("HLN (C-ENet vs Mean): H0[C-ENet encompasses Mean] t = %.2f (p = %.3f)\n",
              m$hln_encomp_mean_t, m$hln_encomp_mean_p))
  cat(sprintf("HLN (C-ENet vs Mean): H0[Mean encompasses C-ENet] t = %.2f (p = %.3f)\n",
              m$hln_mean_encomp_t, m$hln_mean_encomp_p))
  
  if (cfg$make_plots) {
    panel <- res$panel
    
    # 1) Instantaneous R2_OS (already in your code)
    p <- panel %>%
      mutate(se_cenet = (y - f_cenet)^2,
             se_mean  = (y - f_mean)^2,
             r2_inst  = 1 - se_cenet / se_mean) %>%
      ggplot(aes(date, r2_inst)) +
      geom_line() +
      labs(title = "Instantaneous R2_OS (C-ENet vs Mean)",
           x = NULL, y = "1 - SE_cenet/SE_mean") +
      theme_minimal()
    ggsave(paste0(cfg$out_plot_prefix, "r2_inst.png"),
           p, width = 8, height = 4, dpi = 150)
    
    # 2) nnz over time (already in your code)
    p2 <- panel %>%
      ggplot(aes(date, nnz)) +
      geom_line() +
      labs(title = "Selected Univariate Forecasts Over Time (nnz)",
           x = NULL, y = "Number of selected forecasts") +
      theme_minimal()
    ggsave(paste0(cfg$out_plot_prefix, "nnz.png"),
           p2, width = 8, height = 4, dpi = 150)
    
    # 3) Faceted plot: realized vs forecasts with free scales
    panel_long <- panel %>%
      transmute(
        date,
        Realized = y,
        CENet = f_cenet,
        Mean = f_mean
      ) %>%
      pivot_longer(!date, names_to = "series", values_to = "value")
    
    
    p3 <- panel_long %>%
      ggplot(aes(date, value)) +
      geom_line() +
      facet_wrap(~ series, ncol = 1, scales = "free_y") +
      labs(title = "Realized Returns and Forecasts (free y-scale)",
           x = NULL, y = "Return") +
      theme_minimal()
    
    print(p3)
    ggsave(paste0(cfg$out_plot_prefix, "y_vs_forecasts_facet.png"),
           p3, width = 8, height = 6, dpi = 150)
    
    # 4) Difference between C-ENet and mean forecasts
    p4 <- panel %>%
      mutate(diff_f = f_cenet - f_mean) %>%
      ggplot(aes(date, diff_f)) +
      geom_line() +
      labs(title = "Difference Between C-ENet and Historical Mean Forecasts",
           x = NULL, y = "f_C-ENet - f_mean") +
      theme_minimal()
    
    print(p4)
    ggsave(paste0(cfg$out_plot_prefix, "f_diff_cenet_minus_mean.png"),
           p4, width = 8, height = 4, dpi = 150)
    
    # 5) Forecast errors for C-ENet and mean
    err_long <- panel %>%
      mutate(err_cenet = y - f_cenet,
             err_mean  = y - f_mean) %>%
      select(date, err_cenet, err_mean) %>%
      pivot_longer(cols = -date, names_to = "model", values_to = "error") %>%
      mutate(model = recode(model,
                            err_cenet = "C-ENet",
                            err_mean  = "Historical mean"))
    
    p5 <- err_long %>%
      ggplot(aes(date, error, colour = model)) +
      geom_line(alpha = 0.7) +
      labs(title = "Forecast Errors Over Time",
           x = NULL, y = "y - forecast") +
      theme_minimal() +
      theme(legend.title = element_blank())
    
    print(p5)
    ggsave(paste0(cfg$out_plot_prefix, "errors_over_time.png"),
           p5, width = 8, height = 4, dpi = 150)
    
  }
  invisible(res)
}

# Auto-run if sourced
if (sys.nframe() == 0) {
  set.seed(CONFIG$seed)
  res <- run_main(CONFIG)
  assign("res_cenet", res, envir = .GlobalEnv) # keep results in workspace for inspection
}
# ============================ END OF SCRIPT ==============================
