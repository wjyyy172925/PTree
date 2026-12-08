# =============================================================================
# A 股 P-Tree 单树滚动训练（walk-forward，6:2:2，17 折）
# 数据: data/cn_ptree_allA.csv（全A口径，69 个 z_* 特征）
# 划分键: ym_act（收益兑现月）；months 编码用 ym（信号月，ym_act = ym + 1）
# 训练 72 月 / 验证 24 月 / 测试 24 月，步长 12 月
# 每折独立拟合一棵树；验证集仅诊断（本轮固定参数，不搜索超参）
# =============================================================================

suppressMessages(library(PTree))

dir.create("E:/PTree/output", showWarnings = FALSE)

# --- 1. 读数据 ---------------------------------------------------------------
d <- read.csv("E:/PTree/data/cn_ptree_allA.csv", stringsAsFactors = FALSE)
d$ym <- as.character(d$ym)
d$ym_act <- as.character(d$ym_act)
z_cols <- grep("^z_", names(d), value = TRUE)
stopifnot(length(z_cols) == 69)
stopifnot(!anyNA(d[, z_cols]))
d <- d[!is.na(d$ret_ex) & !is.na(d$ret_raw_ex) & !is.na(d$mv_float), ]

# --- 2. 参数（沿用论文复现口径，固定） --------------------------------------
min_leaf_size <- 20
max_depth     <- 10
num_cutpoints <- 4
NUM_ITER      <- 9
equal_weight  <- FALSE
no_H1         <- TRUE
abs_normalize <- TRUE
weighted_loss <- FALSE
lambda_mean   <- 0
lambda_cov    <- 1e-4
lambda_mean_factor <- 0
lambda_cov_factor  <- 1e-5
eta <- 1
early_stop <- FALSE
stop_threshold <- 1
lambda_ridge <- 0
a1 <- 0; a2 <- 0
list_K <- matrix(rep(0, 3), nrow = 3, ncol = 1)
random_split <- FALSE

# Candidate turnover penalties are selected on validation net Sharpe only.
lambda_turnover_grid <- c(0, 0.05, 0.20)
turnover_cost_rate <- 0.0005  # 万五 per side; net return = gross - 2 * TO * c

# --- 3. 滚动窗口（6:2:2，步长 1 年） ---------------------------------------
train_len <- 72L
val_len   <- 24L
test_len  <- 24L
step      <- 12L

months_act <- sort(unique(d$ym_act))
n_total <- length(months_act)
n_folds <- (n_total - train_len - val_len - test_len) %/% step + 1L
stopifnot(n_folds == 17)

# --- 4. 工具函数 -------------------------------------------------------------
perf <- function(ft) {
  c(ann_mean   = mean(ft) * 12,
    ann_vol    = sd(ft) * sqrt(12),
    ann_sharpe = mean(ft) / sd(ft) * sqrt(12),
    n_month    = length(ft))
}

holdings_turnover <- function(months, stocks, mv, leaf_col, w) {
  T <- length(unique(months))
  K <- length(w)
  MV <- matrix(0, T, K)
  for (i in seq_along(mv)) {
    MV[months[i] + 1, leaf_col[i]] <- MV[months[i] + 1, leaf_col[i]] + mv[i]
  }
  wi <- mv / MV[cbind(months + 1, leaf_col)]
  h  <- w[leaf_col] * wi
  to <- rep(NA_real_, T)
  for (m in 1:(T - 1)) {
    cur <- data.frame(s = stocks[months == m],       h = h[months == m])
    prv <- data.frame(s = stocks[months == (m - 1)], hp = h[months == (m - 1)])
    mrg <- merge(cur, prv, by = "s", all = TRUE)
    mrg$h[is.na(mrg$h)] <- 0
    mrg$hp[is.na(mrg$hp)] <- 0
    to[m + 1] <- 0.5 * sum(abs(mrg$h - mrg$hp))
  }
  to
}

holdout_turnover <- function(fit, prev_month, holdout, w) {
  prev_month <- prev_month[prev_month$ym == max(prev_month$ym), ]
  x <- rbind(prev_month, holdout)
  x <- x[order(x$ym, x$Stkcd), ]
  month_names <- sort(unique(x$ym))
  months_x <- match(x$ym, month_names) - 1L
  stocks_x <- as.numeric(factor(x$Stkcd)) - 1
  pred_x <- predict(fit, as.matrix(x[, z_cols]), x$ret_raw_ex, months_x, x$mv_float)
  leaf_col_x <- match(pred_x$leaf_index, fit$leaf_id)
  to_x <- holdings_turnover(months_x, stocks_x, x$mv_float, leaf_col_x, w)
  hold_month_names <- sort(unique(holdout$ym))
  to_x[match(hold_month_names, month_names)]
}

run_fold <- function(k) {
  i0 <- (k - 1L) * step
  train_m <- months_act[(i0 + 1L):(i0 + train_len)]
  val_m   <- months_act[(i0 + train_len + 1L):(i0 + train_len + val_len)]
  test_m  <- months_act[(i0 + train_len + val_len + 1L):(i0 + train_len + val_len + test_len)]

  idx_train <- d$ym_act %in% train_m
  idx_val   <- d$ym_act %in% val_m
  idx_test  <- d$ym_act %in% test_m

  dt <- d[idx_train, ]
  X_train <- as.matrix(dt[, z_cols])
  R_train <- dt$ret_ex
  Y_train <- dt$ret_ex
  Z_train <- cbind(1, as.matrix(dt[, z_cols[1:5]]))
  H_train <- dt$rf_m
  pw <- dt$mv_float
  lw <- dt$mv_float
  stocks_train <- as.numeric(factor(dt$Stkcd)) - 1
  months_train <- as.numeric(factor(dt$ym)) - 1
  num_stocks <- length(unique(stocks_train))
  num_months <- length(unique(months_train))

  dval <- d[idx_val, ][order(d[idx_val, ]$ym, d[idx_val, ]$Stkcd), ]
  dte <- d[idx_test, ][order(d[idx_test, ]$ym, d[idx_test, ]$Stkcd), ]
  dtrain_last <- dt[dt$ym == max(dt$ym), ]
  dval_last <- dval[dval$ym == max(dval$ym), ]

  fit_model <- function(lambda_to) {
    fit <- PTree(R_train, Y_train, X_train, Z_train, H_train, pw, lw,
                 stocks_train, months_train, 0:68, 0:68,
                 num_stocks, num_months,
                 min_leaf_size, max_depth, NUM_ITER, num_cutpoints,
                 eta, equal_weight, no_H1, abs_normalize, weighted_loss,
                 lambda_mean, lambda_cov, lambda_mean_factor, lambda_cov_factor,
                 early_stop, stop_threshold, lambda_ridge, a1, a2, list_K,
                 random_split, lambda_to, turnover_cost_rate)
    w <- as.numeric(fit$leaf_weight)
    pred_tr <- predict(fit, X_train, R_train, months_train, pw)
    if (mean(pred_tr$portfolio %*% w) < 0) w <- -w

    pred_val <- predict(fit, as.matrix(dval[, z_cols]), dval$ret_raw_ex,
                        as.numeric(factor(dval$ym)) - 1, dval$mv_float)
    val_gross <- as.numeric(pred_val$portfolio %*% w)
    to_val <- holdout_turnover(fit, dtrain_last, dval, w)
    val_net <- val_gross - 2 * turnover_cost_rate * to_val

    # The first training month is the portfolio's initialization month; charge
    # turnover only for observed month-to-month rebalances within the window.
    dtrain_first <- dt[dt$ym == min(dt$ym), ]
    to_train <- c(0, holdout_turnover(fit, dtrain_first, dt[dt$ym > min(dt$ym), ], w))
    tr_net <- as.numeric(pred_tr$portfolio %*% w) - 2 * turnover_cost_rate * to_train
    list(fit = fit, w = w, n_leafs = length(fit$leaf_id),
         perf_train = perf(tr_net), perf_val = perf(val_net))
  }

  models <- lapply(lambda_turnover_grid, fit_model)
  val_scores <- vapply(models, function(m) m$perf_val["ann_sharpe"], numeric(1))
  val_scores[!is.finite(val_scores)] <- -Inf
  selected_idx <- which.max(val_scores)
  baseline_idx <- which(lambda_turnover_grid == 0)[1]

  eval_test <- function(model) {
    fit <- model$fit; w <- model$w
    pred <- predict(fit, as.matrix(dte[, z_cols]), dte$ret_raw_ex,
                    as.numeric(factor(dte$ym)) - 1, dte$mv_float)
    gross <- as.numeric(pred$portfolio %*% w)
    to <- holdout_turnover(fit, dval_last, dte, w)
    list(gross = gross, net = gross - 2 * turnover_cost_rate * to, turnover = to)
  }

  base_test <- eval_test(models[[baseline_idx]])
  reg_test <- eval_test(models[[selected_idx]])
  selected <- models[[selected_idx]]
  ym_map <- unique(dte[, c("ym", "ym_act")])
  ym_map <- ym_map[order(ym_map$ym), ]

  list(
    fold = k,
    train_range = c(train_m[1], train_m[length(train_m)]),
    val_range = c(val_m[1], val_m[length(val_m)]),
    test_range = c(test_m[1], test_m[length(test_m)]),
    lambda_turnover = lambda_turnover_grid[selected_idx],
    validation_net_sharpes = val_scores,
    n_leafs = selected$n_leafs,
    n_train_months = num_months,
    n_train_rows = nrow(dt),
    perf_train = selected$perf_train,
    perf_val = selected$perf_val,
    perf_test_gross = perf(reg_test$gross),
    perf_test_net = perf(reg_test$net),
    perf_base_test_net = perf(base_test$net),
    test_mean_turnover = mean(reg_test$turnover, na.rm = TRUE),
    base_test_mean_turnover = mean(base_test$turnover, na.rm = TRUE),
    test_ym_act = ym_map$ym_act,
    test_ft_net = reg_test$net,
    test_ft_base_net = base_test$net
  )
}

# --- 5. 主循环 ---------------------------------------------------------------
cat(sprintf("滚动训练: %d 折 (train %d / val %d / test %d 月, 步长 %d 月)\n",
            n_folds, train_len, val_len, test_len, step))
cat(sprintf("ym_act 范围: %s ~ %s (共 %d 月)\n\n",
            months_act[1], months_act[length(months_act)], n_total))

res <- vector("list", n_folds)
for (k in seq_len(n_folds)) {
  cat(sprintf("[fold %2d/%d] ", k, n_folds))
  t0 <- proc.time()
  res[[k]] <- run_fold(k)
  cat(sprintf("train %s..%s | leaf=%d | lambda_TO=%.3f | test %s..%s | net SR=%.3f vs %.3f | %.1fs\n",
              res[[k]]$train_range[1], res[[k]]$train_range[2],
              res[[k]]$n_leafs,
              res[[k]]$lambda_turnover,
              res[[k]]$test_range[1], res[[k]]$test_range[2],
              res[[k]]$perf_test_net["ann_sharpe"],
              res[[k]]$perf_base_test_net["ann_sharpe"],
              (proc.time() - t0)[3]))
}

# --- 6. 每折汇总表 -----------------------------------------------------------
tab <- do.call(rbind, lapply(res, function(x) data.frame(
  fold        = x$fold,
  train_start = x$train_range[1], train_end = x$train_range[2],
  val_start   = x$val_range[1],   val_end   = x$val_range[2],
  test_start  = x$test_range[1],  test_end  = x$test_range[2],
  lambda_turnover = x$lambda_turnover,
  n_leafs     = x$n_leafs,
  tr_net_mean = x$perf_train["ann_mean"], tr_net_vol = x$perf_train["ann_vol"], tr_net_sr = x$perf_train["ann_sharpe"],
  val_net_sr = x$perf_val["ann_sharpe"],
  reg_gross_mean = x$perf_test_gross["ann_mean"], reg_net_mean = x$perf_test_net["ann_mean"],
  reg_net_vol = x$perf_test_net["ann_vol"], reg_net_sr = x$perf_test_net["ann_sharpe"],
  base_net_mean = x$perf_base_test_net["ann_mean"], base_net_vol = x$perf_base_test_net["ann_vol"],
  base_net_sr = x$perf_base_test_net["ann_sharpe"],
  reg_turnover = x$test_mean_turnover, base_turnover = x$base_test_mean_turnover
)))
write.csv(tab, "E:/PTree/output/turnover_cost_fold_comparison.csv", row.names = FALSE)

cat("\n================ 每折 OOS 结果 ================\n")
print(tab, digits = 4, row.names = FALSE)

# --- 7. 合并 OOS 序列（每个 ym_act 月只取首次出现，避免折间重叠重复计数） ---
combine_oos <- function(return_name) {
  z <- do.call(rbind, lapply(res, function(x) data.frame(
    ym_act = x$test_ym_act, value = x[[return_name]])))
  z <- z[!duplicated(z$ym_act), ]
  z[order(z$ym_act), ]
}
comb_reg <- combine_oos("test_ft_net")
comb_base <- combine_oos("test_ft_base_net")
overall_reg <- perf(comb_reg$value)
overall_base <- perf(comb_base$value)

cat("\n================ Pooled OOS net performance ================\n")
cat("No turnover penalty:\n"); print(round(overall_base, 4))
cat("Validation-selected turnover penalty:\n"); print(round(overall_reg, 4))

cat("\n================ Fold comparison ================\n")
cat(sprintf("Penalized net Sharpe: mean %.3f / median %.3f / positive folds %d/%d\n",
            mean(tab$reg_net_sr), median(tab$reg_net_sr), sum(tab$reg_net_sr > 0), nrow(tab)))
cat(sprintf("Penalized annual net return: mean %.4f / median %.4f\n",
            mean(tab$reg_net_mean), median(tab$reg_net_mean)))
cat(sprintf("Monthly one-way turnover: penalized %.4f / baseline %.4f\n",
            mean(tab$reg_turnover), mean(tab$base_turnover)))
cat(sprintf("Selected lambda_turnover by fold: %s\n", paste(tab$lambda_turnover, collapse = ", ")))
cat(sprintf("Monthly cost deduction: 2 * TO * %.4f\n", turnover_cost_rate))
