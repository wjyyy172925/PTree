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

  fit <- PTree(R_train, Y_train, X_train, Z_train, H_train, pw, lw,
               stocks_train, months_train, 0:68, 0:68,
               num_stocks, num_months,
               min_leaf_size, max_depth, NUM_ITER, num_cutpoints,
               eta, equal_weight, no_H1, abs_normalize, weighted_loss,
               lambda_mean, lambda_cov, lambda_mean_factor, lambda_cov_factor,
               early_stop, stop_threshold, lambda_ridge, a1, a2, list_K, random_split)

  K <- length(fit$leaf_id)
  w <- as.numeric(fit$leaf_weight)

  pred_tr <- predict(fit, X_train, R_train, months_train, pw)
  P_tr <- pred_tr$portfolio
  if (mean(P_tr %*% w) < 0) w <- -w

  # 验证集诊断
  dval <- d[idx_val, ]
  X_val <- as.matrix(dval[, z_cols])
  months_val <- as.numeric(factor(dval$ym)) - 1
  pred_val <- predict(fit, X_val, dval$ret_raw_ex, months_val, dval$mv_float)

  # 测试集 OOS
  dte <- d[idx_test, ]
  X_test <- as.matrix(dte[, z_cols])
  months_test <- as.numeric(factor(dte$ym)) - 1
  stocks_test <- as.numeric(factor(dte$Stkcd)) - 1
  mv_test <- dte$mv_float
  pred_test <- predict(fit, X_test, dte$ret_raw_ex, months_test, mv_test)

  leaf_col_test <- match(pred_test$leaf_index, fit$leaf_id)
  to_te <- holdings_turnover(months_test, stocks_test, mv_test, leaf_col_test, w)

  ym_map <- unique(dte[, c("ym", "ym_act")])
  ym_map <- ym_map[order(ym_map$ym), ]

  test_ft <- as.numeric(pred_test$portfolio %*% w)
  val_ft  <- as.numeric(pred_val$portfolio %*% w)
  tr_ft   <- as.numeric(P_tr %*% w)

  list(
    fold = k,
    train_range = c(train_m[1], train_m[length(train_m)]),
    val_range   = c(val_m[1], val_m[length(val_m)]),
    test_range  = c(test_m[1], test_m[length(test_m)]),
    n_leafs = K,
    n_train_months = num_months,
    n_train_rows = nrow(dt),
    perf_train = perf(tr_ft),
    perf_val   = perf(val_ft),
    perf_test  = perf(test_ft),
    test_mean_turnover = mean(to_te, na.rm = TRUE),
    test_ym_act = ym_map$ym_act,
    test_ft     = test_ft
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
  cat(sprintf("train %s..%s | leaf=%d | test %s..%s | OOS sr=%.3f | %.1fs\n",
              res[[k]]$train_range[1], res[[k]]$train_range[2],
              res[[k]]$n_leafs,
              res[[k]]$test_range[1], res[[k]]$test_range[2],
              res[[k]]$perf_test["ann_sharpe"],
              (proc.time() - t0)[3]))
}

# --- 6. 每折汇总表 -----------------------------------------------------------
tab <- do.call(rbind, lapply(res, function(x) data.frame(
  fold        = x$fold,
  train_start = x$train_range[1], train_end = x$train_range[2],
  val_start   = x$val_range[1],   val_end   = x$val_range[2],
  test_start  = x$test_range[1],  test_end  = x$test_range[2],
  n_leafs     = x$n_leafs,
  tr_mean = x$perf_train["ann_mean"], tr_vol = x$perf_train["ann_vol"], tr_sr = x$perf_train["ann_sharpe"],
  val_sr  = x$perf_val["ann_sharpe"],
  te_mean = x$perf_test["ann_mean"],  te_vol = x$perf_test["ann_vol"],  te_sr  = x$perf_test["ann_sharpe"],
  te_turnover = x$test_mean_turnover
)))
write.csv(tab, "E:/PTree/output/rolling_fold_results.csv", row.names = FALSE)

cat("\n================ 每折 OOS 结果 ================\n")
print(tab, digits = 4, row.names = FALSE)

# --- 7. 合并 OOS 序列（每个 ym_act 月只取首次出现，避免折间重叠重复计数） ---
comb <- do.call(rbind, lapply(res, function(x) data.frame(ym_act = x$test_ym_act, ft = x$test_ft)))
comb <- comb[!duplicated(comb$ym_act), ]
comb <- comb[order(comb$ym_act), ]
overall <- perf(comb$ft)

cat("\n================ 合并 OOS（每月首次出现，去重） ================\n")
print(round(overall, 4))

cat("\n================ 17 折 OOS 分布 ================\n")
cat(sprintf("test 年化夏普: 均值 %.3f / 中位数 %.3f / 正夏普折数 %d/%d\n",
            mean(tab$te_sr), median(tab$te_sr), sum(tab$te_sr > 0), nrow(tab)))
cat(sprintf("test 年化收益: 均值 %.4f / 中位数 %.4f\n",
            mean(tab$te_mean), median(tab$te_mean)))
cat(sprintf("test 年化波动: 均值 %.4f\n", mean(tab$te_vol)))
cat(sprintf("每折叶子数: 均值 %.1f / 最小 %d / 最大 %d\n",
            mean(tab$n_leafs), min(tab$n_leafs), max(tab$n_leafs)))
cat(sprintf("test 月均换手率: 均值 %.4f\n", mean(tab$te_turnover)))