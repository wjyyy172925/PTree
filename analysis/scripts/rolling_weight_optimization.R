# Fixed-tree turnover-aware leaf-weight optimization.
# Each fold fits one baseline tree, then re-optimizes only its leaf weights.
# The turnover penalty is selected on validation net Sharpe.

suppressMessages(library(PTree))
suppressMessages(library(nloptr))

dir.create("E:/PTree/output", showWarnings = FALSE)
d <- read.csv("E:/PTree/data/cn_ptree_allA.csv", stringsAsFactors = FALSE)
d$ym <- as.character(d$ym)
d$ym_act <- as.character(d$ym_act)
z_cols <- grep("^z_", names(d), value = TRUE)
stopifnot(length(z_cols) == 69L, !anyNA(d[, z_cols]))
d <- d[!is.na(d$ret_ex) & !is.na(d$ret_raw_ex) & !is.na(d$mv_float), ]

# Tree parameters match rolling_train.R. The tree is fit once per fold with
# lambda_turnover=0; all candidates below share this exact tree structure.
min_leaf_size <- 20L
max_depth <- 10L
num_cutpoints <- 4L
num_iter <- 9L
equal_weight <- FALSE
no_H <- TRUE
abs_normalize <- TRUE
weighted_loss <- FALSE
lambda_mean <- 0
lambda_cov <- 1e-4
lambda_mean_factor <- 0
lambda_cov_factor <- 1e-5
eta <- 1
early_stop <- FALSE
stop_threshold <- 1
lambda_ridge <- 0
a1 <- 0
a2 <- 0
list_K <- matrix(rep(0, 3), nrow = 3, ncol = 1)
random_split <- FALSE
turnover_cost_rate <- 0.0005
# Mean-variance risk aversion and extra turnover preference are chosen on
# validation net Sharpe. Values are in monthly-return units.
risk_aversion_grid <- c(5, 15, 40)
weight_turnover_grid <- c(0, 0.0005, 0.001, 0.0025, 0.005)

train_len <- 72L
val_len <- 24L
test_len <- 24L
step <- 12L
months_act <- sort(unique(d$ym_act))
n_folds <- (length(months_act) - train_len - val_len - test_len) %/% step + 1L
stopifnot(n_folds == 17L)

perf <- function(x) {
  c(ann_mean = mean(x) * 12,
    ann_vol = sd(x) * sqrt(12),
    ann_sharpe = mean(x) / sd(x) * sqrt(12),
    n_month = length(x))
}

# Map leaf weights to stock holdings: each leaf's weight is split by market cap.
portfolio_matrices <- function(fit, x, return_col) {
  x <- x[order(x$ym, x$Stkcd), ]
  month_names <- sort(unique(x$ym))
  stock_names <- sort(unique(x$Stkcd))
  month_id <- match(x$ym, month_names)
  stock_id <- match(x$Stkcd, stock_names)
  pred <- predict(fit, as.matrix(x[, z_cols]), x[[return_col]], month_id - 1L,
                  x$mv_float)
  leaf_col <- match(pred$leaf_index, fit$leaf_id)
  stopifnot(!anyNA(leaf_col))

  key <- interaction(month_id, leaf_col, drop = TRUE)
  leaf_mv <- ave(x$mv_float, key, FUN = sum)
  stock_share <- x$mv_float / leaf_mv
  shares <- matrix(0, nrow = length(month_names), ncol = length(stock_names),
                   dimnames = list(month_names, stock_names))
  leaf_map <- matrix(0L, nrow = length(month_names), ncol = length(stock_names),
                     dimnames = list(month_names, stock_names))
  shares[cbind(month_id, stock_id)] <- stock_share
  leaf_map[cbind(month_id, stock_id)] <- leaf_col
  list(months = month_names, leaf_returns = pred$portfolio,
       shares = shares, leaf_map = leaf_map)
}

turnover_from_holdings <- function(H) {
  out <- rep(NA_real_, nrow(H))
  if (nrow(H) > 1L)
    out[2:nrow(H)] <- 0.5 * rowSums(abs(H[2:nrow(H), , drop = FALSE] -
                                         H[1:(nrow(H) - 1L), , drop = FALSE]))
  out
}

apply_weights <- function(mats, w) {
  H <- matrix(0, nrow = nrow(mats$shares), ncol = ncol(mats$shares),
              dimnames = dimnames(mats$shares))
  active <- mats$leaf_map > 0L
  H[active] <- mats$shares[active] * w[mats$leaf_map[active]]
  H
}

optimize_leaf_weights <- function(P, H, w_start, gamma, lambda) {
  objective <- function(w) {
    gross <- as.numeric(P %*% w)
    to <- turnover_from_holdings(apply_weights(H, w))
    mean_to <- if (length(to) > 1L) mean(to[-1L]) else 0
    # Convex mean-variance objective with an extra turnover preference.
    # Actual transaction costs are deducted only when scoring validation/test
    # net returns; they are intentionally excluded from this optimizer.
    -mean(gross) + 0.5 * gamma * var(gross) + lambda * mean_to
  }
  constraint <- function(w) sum(abs(w)) - 1

  w0 <- w_start / sum(abs(w_start))
  if (mean(as.numeric(P %*% w0)) < 0) w0 <- -w0
  fit <- nloptr::nloptr(
    x0 = w0,
    eval_f = objective,
    lb = rep(-1, length(w0)),
    ub = rep(1, length(w0)),
    eval_g_ineq = constraint,
    opts = list(algorithm = "NLOPT_LN_COBYLA", maxeval = 5000,
                xtol_rel = 1e-7, print_level = 0)
  )
  solution <- fit$solution
  solution_l1 <- sum(abs(solution))
  # COBYLA enforces inequalities only to numerical tolerance. Project any
  # feasibility violation back onto the prescribed L1 ball before scoring.
  if (solution_l1 > 1) solution <- solution / solution_l1
  list(w = solution, l1_norm = sum(abs(solution)), convergence = fit$status,
       objective = fit$objective, message = fit$message)
}

run_fold <- function(k) {
  i0 <- (k - 1L) * step
  train_m <- months_act[(i0 + 1L):(i0 + train_len)]
  val_m <- months_act[(i0 + train_len + 1L):(i0 + train_len + val_len)]
  test_m <- months_act[(i0 + train_len + val_len + 1L):(i0 + train_len + val_len + test_len)]
  dt <- d[d$ym_act %in% train_m, ]
  dval <- d[d$ym_act %in% val_m, ]
  dte <- d[d$ym_act %in% test_m, ]
  dt <- dt[order(dt$ym, dt$Stkcd), ]
  dval <- dval[order(dval$ym, dval$Stkcd), ]
  dte <- dte[order(dte$ym, dte$Stkcd), ]

  X <- as.matrix(dt[, z_cols])
  R <- dt$ret_ex
  Z <- cbind(1, as.matrix(dt[, z_cols[1:5]]))
  Hmacro <- dt$rf_m
  pw <- dt$mv_float
  stocks <- as.numeric(factor(dt$Stkcd)) - 1
  months <- as.numeric(factor(dt$ym)) - 1
  fit <- PTree(R, R, X, Z, Hmacro, pw, pw, stocks, months, 0:68, 0:68,
               length(unique(stocks)), length(unique(months)),
               min_leaf_size, max_depth, num_iter, num_cutpoints,
               eta, equal_weight, no_H, abs_normalize, weighted_loss,
               lambda_mean, lambda_cov, lambda_mean_factor, lambda_cov_factor,
               early_stop, stop_threshold, lambda_ridge, a1, a2, list_K,
               random_split, 0, turnover_cost_rate)
  w_base <- as.numeric(fit$leaf_weight)
  pred_train_base <- predict(fit, X, R, months, pw)
  if (mean(as.numeric(pred_train_base$portfolio %*% w_base)) < 0) w_base <- -w_base

  # Include the preceding month so validation/test turnover includes the
  # rebalance from the prior window's final target holdings.
  train_mats <- portfolio_matrices(fit, dt, "ret_ex")
  train_H <- apply_weights(train_mats, w_base)
  train_to <- turnover_from_holdings(train_H)
  train_to[1L] <- 0

  dtrain_last <- dt[dt$ym == max(dt$ym), ]
  val_input <- rbind(dtrain_last, dval)
  val_mats <- portfolio_matrices(fit, val_input, "ret_raw_ex")
  val_start <- match(min(dval$ym), val_mats$months)
  test_input <- rbind(dval[dval$ym == max(dval$ym), ], dte)
  test_mats <- portfolio_matrices(fit, test_input, "ret_raw_ex")
  test_start <- match(min(dte$ym), test_mats$months)

  parameter_grid <- expand.grid(gamma = risk_aversion_grid,
                                lambda = weight_turnover_grid)
  optimized_candidates <- lapply(seq_len(nrow(parameter_grid)), function(i) {
    optimize_leaf_weights(train_mats$leaf_returns, train_mats, w_base,
                          parameter_grid$gamma[i], parameter_grid$lambda[i])
  })
  # Keep the original fitted weights in the validation choice set so the
  # reweighting step can never be forced on when it validates worse.
  candidates <- c(list(list(w = w_base, convergence = 0L, objective = NA_real_)),
                  optimized_candidates)
  val_eval <- lapply(candidates, function(candidate) {
    w <- candidate$w
    gross <- as.numeric(val_mats$leaf_returns %*% w)
    to_all <- turnover_from_holdings(apply_weights(val_mats, w))
    to <- to_all[val_start:nrow(val_mats$shares)]
    net <- gross[val_start:nrow(val_mats$shares)] - 2 * turnover_cost_rate * to
    list(net = net, turnover = to, perf = perf(net))
  })
  val_sr <- vapply(val_eval, function(x) x$perf["ann_sharpe"], numeric(1))
  val_sr[!is.finite(val_sr)] <- -Inf
  # Accept only successful solver termination; baseline weights remain
  # eligible if an optimization candidate did not converge.
  successful_status <- vapply(candidates, function(x) {
    identical(as.integer(x$convergence), 0L) ||
      as.integer(x$convergence) %in% 1:4
  }, logical(1))
  failed <- !successful_status
  val_sr[failed] <- -Inf
  selected <- which.max(val_sr)
  baseline_val <- {
    gross <- as.numeric(val_mats$leaf_returns %*% w_base)
    to <- turnover_from_holdings(apply_weights(val_mats, w_base))[val_start:nrow(val_mats$shares)]
    perf(gross[val_start:nrow(val_mats$shares)] - 2 * turnover_cost_rate * to)
  }

  w_opt <- candidates[[selected]]$w
  selected_gamma <- if (selected == 1L) NA_real_ else parameter_grid$gamma[selected - 1L]
  selected_lambda <- if (selected == 1L) NA_real_ else parameter_grid$lambda[selected - 1L]
  eval_test <- function(w) {
    gross_all <- as.numeric(test_mats$leaf_returns %*% w)
    to_all <- turnover_from_holdings(apply_weights(test_mats, w))
    to <- to_all[test_start:nrow(test_mats$shares)]
    gross <- gross_all[test_start:nrow(test_mats$shares)]
    list(gross = gross, net = gross - 2 * turnover_cost_rate * to,
         turnover = to)
  }
  base_test <- eval_test(w_base)
  opt_test <- eval_test(w_opt)

  list(fold = k, train_range = range(train_m), val_range = range(val_m),
       test_range = range(test_m), gamma = selected_gamma,
       lambda_weight = selected_lambda,
       optimized_weight_l1 = sum(abs(w_opt)),
       validation_net_sharpe = val_sr, leaf_count = length(w_base),
       baseline_train_net = perf(as.numeric(train_mats$leaf_returns %*% w_base) -
                                   2 * turnover_cost_rate * train_to),
       optimized_train_net = {
         to <- turnover_from_holdings(apply_weights(train_mats, w_opt))
         to[1L] <- 0
         perf(as.numeric(train_mats$leaf_returns %*% w_opt) - 2 * turnover_cost_rate * to)
       },
       baseline_val = baseline_val, optimized_val = val_eval[[selected]]$perf,
       baseline_test = perf(base_test$net), optimized_test = perf(opt_test$net),
       baseline_turnover = mean(base_test$turnover, na.rm = TRUE),
       optimized_turnover = mean(opt_test$turnover, na.rm = TRUE),
       n_optimizer_failed = sum(failed[-1L]),
       test_months = test_mats$months[test_start:length(test_mats$months)],
       base_returns = base_test$net, optimized_returns = opt_test$net,
       opt_convergence = candidates[[selected]]$convergence)
}

results <- vector("list", n_folds)
for (k in seq_len(n_folds)) {
  cat(sprintf("[fold %02d/%02d] fitting tree and optimizing leaf weights\n", k, n_folds))
  results[[k]] <- run_fold(k)
  cat(sprintf("  lambda_weight=%.3f | val SR %.3f vs baseline %.3f | test SR %.3f vs %.3f | TO %.3f vs %.3f\n",
              results[[k]]$lambda_weight,
              results[[k]]$optimized_val["ann_sharpe"],
              results[[k]]$baseline_val["ann_sharpe"],
              results[[k]]$optimized_test["ann_sharpe"],
              results[[k]]$baseline_test["ann_sharpe"],
              results[[k]]$optimized_turnover, results[[k]]$baseline_turnover))
}

fold_table <- do.call(rbind, lapply(results, function(x) data.frame(
  fold = x$fold,
  train_start = x$train_range[1], train_end = x$train_range[2],
  val_start = x$val_range[1], val_end = x$val_range[2],
  test_start = x$test_range[1], test_end = x$test_range[2],
  risk_aversion = x$gamma, lambda_weight = x$lambda_weight,
  leaf_count = x$leaf_count, optimized_weight_l1 = x$optimized_weight_l1,
  baseline_train_sr = x$baseline_train_net["ann_sharpe"],
  optimized_train_sr = x$optimized_train_net["ann_sharpe"],
  baseline_val_sr = x$baseline_val["ann_sharpe"],
  optimized_val_sr = x$optimized_val["ann_sharpe"],
  baseline_test_sr = x$baseline_test["ann_sharpe"],
  optimized_test_sr = x$optimized_test["ann_sharpe"],
  baseline_test_mean_turnover = x$baseline_turnover,
  optimized_test_mean_turnover = x$optimized_turnover,
  n_optimizer_failed = x$n_optimizer_failed,
  optimizer_convergence = x$opt_convergence
)))
write.csv(fold_table, "E:/PTree/output/rolling_weight_optimization_folds.csv", row.names = FALSE)

combine_returns <- function(name) {
  z <- do.call(rbind, lapply(results, function(x)
    data.frame(ym = x$test_months, value = x[[name]])))
  z <- z[!duplicated(z$ym), ]
  z[order(z$ym), ]$value
}
base_oos <- combine_returns("base_returns")
optimized_oos <- combine_returns("optimized_returns")
summary <- data.frame(
  strategy = c("Baseline tree weights", "Validation-selected weights (baseline allowed)"),
  annual_net_return = c(perf(base_oos)["ann_mean"], perf(optimized_oos)["ann_mean"]),
  annual_volatility = c(perf(base_oos)["ann_vol"], perf(optimized_oos)["ann_vol"]),
  net_sharpe = c(perf(base_oos)["ann_sharpe"], perf(optimized_oos)["ann_sharpe"]),
  mean_fold_test_turnover = c(mean(fold_table$baseline_test_mean_turnover),
                              mean(fold_table$optimized_test_mean_turnover)),
  months = c(length(base_oos), length(optimized_oos))
)
write.csv(summary, "E:/PTree/output/rolling_weight_optimization_summary.csv", row.names = FALSE)
cat("\nPooled unique-month OOS comparison:\n")
print(summary, digits = 5, row.names = FALSE)
cat(sprintf("Selected weight turnover penalties: %s\n",
            paste(fold_table$lambda_weight, collapse = ", ")))
