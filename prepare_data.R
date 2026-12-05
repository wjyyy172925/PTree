# ============================================================
# 数据准备：A股 parquet -> P-Tree 输入 + 三划分
# 前置：parquet 已由 Python 转成 data/cn_ptree.csv
# 产出：data/ptree_input.rds
# ============================================================

library(PTree)
library(data.table)

t0 <- proc.time()

# 1. 读 CSV（data.table 快读）
df <- fread("E:/PTree/data/cn_ptree.csv")
cat("rows:", nrow(df), "cols:", ncol(df), "\n")

# 2. 列定义
z_cols <- grep("^z_", names(df), value = TRUE)
stopifnot(length(z_cols) == 69)
cat("z_cols:", length(z_cols), "\n")

# 3. 全量向量（与论文 main.R 一一对应）
X <- as.matrix(df[, ..z_cols])          # 分裂特征 splitting_chars
R <- df$ret_ex                          # 收益：缩尾超额（对应论文 xret）
Y <- df$ret_ex                          # 辅助向量
H <- df$rf_m                            # no_H=TRUE 时被忽略
portfolio_weight <- df$mv_float         # 叶内市值加权（对应论文 lag_me）
loss_weight      <- df$mv_float

# 4. 三划分（ym 格式 "YYYY-MM"，字符串比较安全）
train_mask <- df$ym <= "2012-12"
val_mask   <- (df$ym >= "2013-01") & (df$ym <= "2018-12")
test_mask  <- df$ym >= "2019-01"
cat("train/val/test rows:", sum(train_mask), sum(val_mask), sum(test_mask), "\n")

# 5. 每个集合独立编码（stocks/month 从 0 起，predict 要求 months 从 0 起）
make_split <- function(mask) {
  list(
    X = X[mask, , drop = FALSE],
    R = R[mask],
    Y = Y[mask],
    H = H[mask],
    Z = cbind(1, X[mask, z_cols[1:5], drop = FALSE]),  # instruments = top5chars + 常数
    portfolio_weight = portfolio_weight[mask],
    loss_weight      = loss_weight[mask],
    stocks = as.numeric(factor(df$Stkcd[mask])) - 1,
    months = as.numeric(factor(df$ym[mask])) - 1,
    # 保留原始列供后续评估
    ym         = df$ym[mask],
    Stkcd      = df$Stkcd[mask],
    ret_ex     = df$ret_ex[mask],
    ret_raw_ex = df$ret_raw_ex[mask],
    rf_m       = df$rf_m[mask],
    bench      = df$bench[mask],
    bench_ex   = df$bench_ex[mask],
    mv_float   = df$mv_float[mask]
  )
}

train <- make_split(train_mask)
val   <- make_split(val_mask)
test  <- make_split(test_mask)

cat("train: months =", length(unique(train$months)),
    " stocks =", length(unique(train$stocks)), "\n")
cat("val:   months =", length(unique(val$months)), "\n")
cat("test:  months =", length(unique(test$months)), "\n")

# 6. 保存
saveRDS(list(train = train, val = val, test = test, z_cols = z_cols,
             first_split_var = 0:68, second_split_var = 0:68),
        "E:/PTree/data/ptree_input.rds")

cat("saved -> E:/PTree/data/ptree_input.rds  (", round((proc.time() - t0)[3], 1), "s)\n")