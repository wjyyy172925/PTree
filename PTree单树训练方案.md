# A 股 P-Tree 单树训练与样本内外评估方案

> 目标：用 `data/特征_论文54加Barra15_z值.parquet` 训练**一棵** P-Tree（不做 boosting），完成「训练集训练 → 验证集选参 → 测试集样本外评估」全流程。

---

## 1. 环境现状与前置准备

| 项目 | 状态 | 说明 |
|------|------|------|
| R 环境 | ✅ 已装 | `C:\Program Files\R\R-4.3.2`（另有 `D:\R-4.5.0`） |
| Rcpp / RcppArmadillo | ✅ 已装 | PTree 依赖 |
| PTree 包 | ❌ 未装 | 需编译 `src/` 下 C++ 源码 |
| R 的 arrow 包 | ❌ 未装 | 读 parquet 用，改用 Python 转 CSV 规避 |

**前置步骤：**

1. 编译安装 PTree 包（Windows 需 Rtools/编译工具链）：

   ```r
   install.packages("E:/PTree", repos = NULL, type = "source")
   ```

2. 用 Python（pandas）读 parquet，导出为 R 可读的 CSV（或 feather）：

   ```python
   import pandas as pd
   df = pd.read_parquet(r"E:\PTree\data\特征_论文54加Barra15_z值.parquet")
   df.to_csv(r"E:\PTree\data\cn_ptree.csv", index=False)
   ```

---

## 2. 数据映射（A 股列 → PTree 输入）

依据论文复现脚本 `replication-JFE/test/P-Tree-a/main.R` 的构造方式：

| PTree 参数 | A 股 parquet 列 | 说明 |
|-----------|----------------|------|
| `X`（分裂特征） | 69 个 `z_` 开头的列 | 对应论文 `splitting_chars` |
| `R`（收益） | `ret_ex`（= `ret_w − rf_m`） | 对应论文 `xret` 超额收益；训练用缩尾版 |
| `Y`（辅助向量） | 同 `R` | 第一棵树 `Y_train1 = xret` |
| `Z`（工具变量） | 前 5 个 `z_` 列 + `cbind(1, …)` | 对应论文 `instruments = top5chars` |
| `H`（基准因子） | 任意（如 `rf_m`） | `no_H1 = TRUE` 时被忽略 |
| `portfolio_weight` | `mv_float` | 叶内市值加权 |
| `loss_weight` | `mv_float` | 同论文用 `lag_me` |
| `stocks` | `as.numeric(factor(Stkcd)) - 1` | 必须从 0 开始 |
| `months` | `as.numeric(factor(ym)) - 1` | 必须从 0 开始 |
| `first/second_split_var` | `0:68` | 69 个特征列索引（从 0 开始） |

---

## 3. 样本三划分

数据覆盖 2000-01 ~ 2025-12（312 个月 = 26 年）：

| 集合 | 时间 | 月数 | 用途 |
|------|------|------|------|
| 训练集 train | 2000-01 ~ 2012-12 | 156 | 生长树 |
| 验证集 val | 2013-01 ~ 2018-12 | 72 | 选超参数（`num_iter`） |
| 测试集 test | 2019-01 ~ 2025-12 | 84 | 最终 OOS 评估（只用一次） |

---

## 4. 训练流程（八步）

```
① 编译安装 PTree 包
② Python 读 parquet → 导出 CSV；R 读入并构造 X/R/Y/Z/权重/索引
③ 三划分 train / val / test
④ 训练集上训练多棵树：num_iter ∈ {3, 5, 7, 9, 11, 13}
⑤ 验证集上算各树切点组合的夏普比率 → 选最优 num_iter
⑥ 用最优 num_iter 在 train+val 上训练最终树（默认做）
⑦ 样本内评估：fit$ft / fit$portfolio
⑧ 测试集 OOS 评估：predict() → pred$ft / pred$portfolio
```

> `num_iter = k` → `k + 1` 个叶基组合；候选 `{3,5,7,9,11,13}` 对应 `{4,6,8,10,12,14}` 个叶（论文基准为 `num_iter=9` → 10 叶）。

---

## 5. 关键参数（沿用论文复现脚本）

```r
min_leaf_size = 20        # 叶最小股票数（终止条件）
max_depth     = 10        # 最大深度（终止条件）
num_iter      = 9         # 候选集 {3,5,7,9,11,13}
num_cutpoints = 4         # 对应 z 值四分位切点 -0.6/-0.2/0.2/0.6
equal_weight  = FALSE     # 市值加权（非等权）
no_H1         = TRUE      # 第一棵树不用基准因子
abs_normalize = TRUE      # SDF 权重按 sum(abs(w)) 归一
weighted_loss = FALSE
lambda_mean   = 0
lambda_cov    = 1e-4      # Σ 正则化
lambda_mean_factor = 0
lambda_cov_factor  = 1e-5
eta = 1
early_stop = FALSE
stop_threshold = 1
lambda_ridge = 0
a1 = 0; a2 = 0; list_K = matrix(rep(0,3), nrow=3, ncol=1)
random_split = FALSE      # 用夏普准则，非随机切分
```

---

## 6. R 侧核心代码骨架

```r
library(PTree)

# 读入 CSV
df <- read.csv("E:/PTree/data/cn_ptree.csv", stringsAsFactors = FALSE)

# 列拆分
z_cols <- grep("^z_", names(df), value = TRUE)      # 69 个分裂特征
X <- as.matrix(df[, z_cols])
R <- df$ret_ex                                       # 训练收益（缩尾超额）
Y <- df$ret_ex                                       # 辅助向量
Z <- cbind(1, df[, z_cols[1:5]])                     # 前 5 个特征 + 常数
H <- df$rf_m                                         # no_H=TRUE 时被忽略
portfolio_weight <- df$mv_float
loss_weight      <- df$mv_float
stocks <- as.numeric(factor(df$Stkcd)) - 1
months <- as.numeric(factor(df$ym)) - 1
first_split_var  <- 0:68
second_split_var <- 0:68

# 三划分（按 ym）
train_idx <- df$ym <= "2012-12"
val_idx   <- df$ym >= "2013-01" & df$ym <= "2018-12"
test_idx  <- df$ym >= "2019-01"

# 训练一棵树
fit <- PTree(R[train_idx], Y[train_idx], X[train_idx,], Z[train_idx,],
             H[train_idx], portfolio_weight[train_idx], loss_weight[train_idx],
             stocks[train_idx], months[train_idx],
             first_split_var, second_split_var,
             num_stocks, num_months,
             min_leaf_size, max_depth, num_iter, num_cutpoints,
             eta, equal_weight, no_H1, abs_normalize, weighted_loss,
             lambda_mean, lambda_cov, lambda_mean_factor, lambda_cov_factor,
             early_stop, stop_threshold, lambda_ridge, a1, a2, list_K, random_split)

# 样本外预测
pred <- predict(fit, X[test_idx,], R[test_idx], months[test_idx], mv_float[test_idx])
```

> 注：`num_stocks` / `num_months` 需按训练集统计；`months` 索引须对每个切分重新 `factor` 从 0 起。

---

## 7. 样本内评估输出（⑦）

| 输出 | 来源 | 指标 |
|------|------|------|
| 树结构图 | `fit$tree` | 各节点切分特征 + 阈值 |
| 叶基组合画像 | `fit$portfolio` + `leaf_index` | 每叶收益序列、平均收益、波动率、夏普、CAPM α/β/R²、叶规模（月度中位数股票数）、特征画像 |
| 切点组合因子 | `fit$ft` | 年化收益、波动率、年化夏普（月夏普×√12）、CAPM α |
| 叶权重 | `fit$leaf_weight` | 各叶在切点组合中的多空权重 |

---

## 8. 样本外评估输出（⑧）

| 输出 | 来源 | 指标 |
|------|------|------|
| OOS 切点组合 | `pred$ft` | OOS 年化夏普、年化收益、波动率、最大回撤、CAPM α、信息比率 IR |
| OOS 各叶表现 | `pred$portfolio` | 逐叶样本外收益/夏普 |
| 叶成分变化 | `pred$leaf_index` | 每只股票每月落点 → **月度换手率**（换叶股票占比） |
| IS vs OOS 对比 | `fit$ft` vs `pred$ft` | 夏普/α 落差 → 过拟合程度 |

---

## 9. 最终交付物清单

1. `fit` 树结构（可画树图，对照论文图 4）
2. 10 个叶基组合的画像表（收益/夏普/α/规模/特征）
3. 切点组合因子的样本内 + OOS 绩效表（夏普、α、IR、回撤）
4. 月度叶成分与换手率统计
5. 结果 CSV（`fit$ft`、`fit$portfolio`、`pred$ft`、`pred$portfolio`、`pred$leaf_index`）

---

## 10. 边界与注意

1. **CAPM α / 夏普 / IR 可直接用现有数据算**（`rf_m`、`bench`、`bench_ex` 均在 parquet 内）。
2. **FF5 / Q5 等多因子 α 需额外数据**：A 股五因子不在当前 parquet 中，如需另行准备。
3. **收益口径**：训练用 `ret_ex`（缩尾超额），OOS 真实盈亏用 `ret_raw_ex`（未缩尾）。
4. **对齐**：`ym` 是信号月，收益在 `ym+1` 兑现；`rf_m`/`bench` 已按实现月对齐，勿用 `ym` 直接合并。
5. **换手率**：论文未报告换手/成本，本方案通过 `pred$leaf_index` 补上月度换手统计。