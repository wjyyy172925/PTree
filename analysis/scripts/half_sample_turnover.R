# Fixed half-sample comparison: in-sample 2000-01..2012-12, out-of-sample 2013-01..2025-12.
# One tree is fit on the full in-sample window with no split-level turnover
# penalty (lambda_turnover = 0). Leaf weights are then re-optimized on the
# in-sample window, so the turnover penalty enters only the weight layer.
# No inner train/validation split is used; every grid point is reported
# out-of-sample.

suppressMessages(library(PTree))
suppressMessages(library(nloptr))

dir.create("E:/PTree/output", showWarnings = FALSE)

input_path <- "E:/PTree/data/cn_ptree_allA.csv"
d <- read.csv(input_path, stringsAsFactors = FALSE)
d$ym <- as.character(d$ym)
d$ym_act <- as.character(d$ym_act)
z_cols <- grep("^z_", names(d), value = TRUE)
stopifnot(length(z_cols) == 69L, !anyNA(d[, z_cols]))
d <- d[!is.na(d$ret_ex) & !is.na(d$ret_raw_ex) & !is.na(d$mv_float), ]
d <- d[order(d$ym, d$Stkcd), ]

# Fixed split by return realization month: full sample is in-sample, and there
# is no inner validation window.
is_data <- d[d$ym_act >= "2000-01" & d$ym_act <= "2012-12", ]
oos_data <- d[d$ym_act >= "2013-01" & d$ym_act <= "2025-12", ]
stopifnot(length(unique(oos_data$ym_act)) == 156L)

# Tree parameters. The final PTree argument (lambda_turnover) is fixed at 0:
# the turnover penalty is removed from the split criterion.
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

# Weight-layer optimization grids (monthly-return units). Matches the rolling
# reference implementation; no validation set is used to select among them.
risk_aversion_grid <- c(5, 15, 40)
weight_turnover_grid <- c(0, 0.0005, 0.001, 0.0025, 0.005)

perf <- function(x) {
  c(annual_net_return = mean(x) * 12,
    annual_volatility = sd(x) * sqrt(12),
    net_sharpe = mean(x) / sd(x) * sqrt(12),
    months = length(x))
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

# Convex mean-variance leaf-weight optimization with an extra turnover
# preference. Actual transaction costs are deducted only when scoring, not here.
optimize_leaf_weights <- function(P, H, w_start, gamma, lambda) {
  objective <- function(w) {
    gross <- as.numeric(P %*% w)
    to <- turnover_from_holdings(apply_weights(H, w))
    mean_to <- if (length(to) > 1L) mean(to[-1L]) else 0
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
  if (solution_l1 > 1) solution <- solution / solution_l1
  list(w = solution, l1_norm = sum(abs(solution)), convergence = fit$status,
       objective = fit$objective, message = fit$message)
}

# --- Fit the tree once on the full in-sample window, lambda_turnover = 0 ----
is_ordered <- is_data[order(is_data$ym, is_data$Stkcd), ]
X <- as.matrix(is_ordered[, z_cols])
R <- is_ordered$ret_ex
Z <- cbind(1, as.matrix(is_ordered[, z_cols[1:5]]))
Hmacro <- is_ordered$rf_m
pw <- is_ordered$mv_float
stocks <- as.numeric(factor(is_ordered$Stkcd)) - 1
months <- as.numeric(factor(is_ordered$ym)) - 1
fit <- PTree(R, R, X, Z, Hmacro, pw, pw, stocks, months, 0:68, 0:68,
             length(unique(stocks)), length(unique(months)),
             min_leaf_size, max_depth, num_iter, num_cutpoints,
             eta, equal_weight, no_H, abs_normalize, weighted_loss,
             lambda_mean, lambda_cov, lambda_mean_factor, lambda_cov_factor,
             early_stop, stop_threshold, lambda_ridge, a1, a2, list_K,
             random_split, 0, turnover_cost_rate)
w_base <- as.numeric(fit$leaf_weight)
pred_is <- predict(fit, X, R, months, pw)
if (mean(as.numeric(pred_is$portfolio %*% w_base)) < 0) w_base <- -w_base

cat(sprintf("IS: %s..%s (%d months); OOS: %s..%s (%d months); leaves=%d\n",
            min(is_data$ym_act), max(is_data$ym_act), length(unique(is_data$ym_act)),
            min(oos_data$ym_act), max(oos_data$ym_act), length(unique(oos_data$ym_act)),
            length(w_base)))

# In-sample matrices used to optimize the leaf weights.
is_mats <- portfolio_matrices(fit, is_ordered, "ret_ex")

# Out-of-sample matrices, prepending the final in-sample month so the first OOS
# month's turnover is measured against the prior target holdings.
is_last <- is_ordered[is_ordered$ym == max(is_ordered$ym), ]
oos_ordered <- oos_data[order(oos_data$ym, oos_data$Stkcd), ]
oos_input <- rbind(is_last, oos_ordered)
oos_mats <- portfolio_matrices(fit, oos_input, "ret_raw_ex")
oos_start <- match(min(oos_data$ym), oos_mats$months)
stopifnot(nrow(oos_mats$shares) - oos_start + 1L == 156L)

eval_oos <- function(w) {
  gross_all <- as.numeric(oos_mats$leaf_returns %*% w)
  to_all <- turnover_from_holdings(apply_weights(oos_mats, w))
  gross <- gross_all[oos_start:nrow(oos_mats$shares)]
  to <- to_all[oos_start:nrow(oos_mats$shares)]
  list(gross = gross, net = gross - 2 * turnover_cost_rate * to, turnover = to)
}

base_oos <- eval_oos(w_base)

# Optimize leaf weights on the in-sample window for each grid point, then score
# every candidate out-of-sample (no validation selection).
parameter_grid <- expand.grid(gamma = risk_aversion_grid,
                              lambda = weight_turnover_grid)
candidates <- lapply(seq_len(nrow(parameter_grid)), function(i) {
  opt <- optimize_leaf_weights(is_mats$leaf_returns, is_mats, w_base,
                               parameter_grid$gamma[i], parameter_grid$lambda[i])
  list(gamma = parameter_grid$gamma[i], lambda = parameter_grid$lambda[i],
       w = opt$w, l1_norm = opt$l1_norm, convergence = opt$convergence,
       objective = opt$objective)
})

candidate_label <- function(g, l) sprintf("g_%g_l_%g", g, l)

# Monthly OOS detail: baseline plus every grid candidate.
month_map <- unique(oos_data[, c("ym", "ym_act")])
month_map <- month_map[order(month_map$ym), ]
stopifnot(nrow(month_map) == 156L, length(base_oos$net) == 156L)
monthly <- data.frame(ym_signal = month_map$ym, ym_return = month_map$ym_act,
                      baseline_net = base_oos$net,
                      baseline_one_way_turnover = base_oos$turnover)
for (i in seq_along(candidates)) {
  cand_oos <- eval_oos(candidates[[i]]$w)
  lab <- candidate_label(candidates[[i]]$gamma, candidates[[i]]$lambda)
  monthly[[paste0(lab, "_net")]] <- cand_oos$net
  monthly[[paste0(lab, "_one_way_turnover")]] <- cand_oos$turnover
}
write.csv(monthly, "E:/PTree/output/half_sample_oos_monthly.csv", row.names = FALSE)

# Aggregate summary: baseline plus every grid candidate.
base_perf <- perf(base_oos$net)
summary_rows <- list(data.frame(
  strategy = "Baseline tree weights",
  risk_aversion = NA_real_,
  weight_turnover_penalty = NA_real_,
  annual_net_return = base_perf["annual_net_return"],
  annual_volatility = base_perf["annual_volatility"],
  net_sharpe = base_perf["net_sharpe"],
  mean_one_way_turnover = mean(base_oos$turnover, na.rm = TRUE),
  months = base_perf["months"],
  optimizer_convergence = NA_integer_))
for (i in seq_along(candidates)) {
  cand <- candidates[[i]]
  cand_oos <- eval_oos(cand$w)
  cand_perf <- perf(cand_oos$net)
  summary_rows[[i + 1L]] <- data.frame(
    strategy = sprintf("Weight opt gamma=%g lambda=%g", cand$gamma, cand$lambda),
    risk_aversion = cand$gamma,
    weight_turnover_penalty = cand$lambda,
    annual_net_return = cand_perf["annual_net_return"],
    annual_volatility = cand_perf["annual_volatility"],
    net_sharpe = cand_perf["net_sharpe"],
    mean_one_way_turnover = mean(cand_oos$turnover, na.rm = TRUE),
    months = cand_perf["months"],
    optimizer_convergence = as.integer(cand$convergence))
}
summary <- do.call(rbind, summary_rows)
write.csv(summary, "E:/PTree/output/half_sample_oos_summary.csv", row.names = FALSE)

cat("\nOOS net performance, 2013-01..2025-12 (tree fit once, lambda_turnover=0):\n")
print(summary, digits = 5, row.names = FALSE)