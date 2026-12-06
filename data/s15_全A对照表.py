# -*- coding: utf-8 -*-
"""
s15_全A对照表.py — 与 s12 完全相同的特征构造，唯一差别是**不剔除市值后 30%**

用途：论文（JFE 2025）的样本口径没有市值分位筛选，只要求
  ① 上市超过一年  ② 剔除负账面权益（我们以 BM 缺失处理）  ③ 1%/99% winsor。
主表 `特征_论文54加Barra15_z值.parquet` 保留了「剔除市值后 30%」——
这是本组在《数据扩充方案》里为压掉微盘壳价值有意加的，属于自定口径。
本脚本产出与论文口径对齐的对照表，供稳健性检验，不改动主表。

输出
  特征_论文54加Barra15_原始值_全A.parquet
  特征_论文54加Barra15_z值_全A.parquet
  全A对照表_说明.md
"""
from __future__ import annotations

import importlib.util
import os
import time

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
PANEL = os.path.join(BASE, "面板_月度全A_论文61加Barra.parquet")
BARRA_IN = os.path.join(BASE, "barra_out", "barra_style_monthly.parquet")
OUT_RAW = os.path.join(BASE, "特征_论文54加Barra15_原始值_全A.parquet")
OUT_Z = os.path.join(BASE, "特征_论文54加Barra15_z值_全A.parquet")
OUT_MD = os.path.join(BASE, "全A对照表_说明.md")
RF_IN = os.path.join(BASE, "rf_月度.parquet")
BENCH_IN = os.path.join(BASE, "基准_月度.parquet")

spec = importlib.util.spec_from_file_location(
    "s12", os.path.join(BASE, "s12_最终特征.py"))
s12 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s12)
PAPER, BARRA, MIN_STOCKS = s12.PAPER, s12.BARRA, s12.MIN_STOCKS

t0 = time.time()
L = []


def log(m):
    print(m, flush=True)
    L.append(m)


def main():
    log("# 全 A 对照表（不剔除市值后 30%）\n")
    pan = pd.read_parquet(PANEL)
    log("读面板 %d 行" % len(pan))

    univ = (pan["listed_12m"].fillna(False) & pan["tradable"].fillna(False)
            & pan["Listdt"].notna())
    pan["in_universe_all"] = univ
    log("对照域（上市满 12 月 + 可交易，不剔市值）：%d 行 / 月均 %.0f"
        % (univ.sum(), univ.sum() / pan["ym"].nunique()))

    key = ["Stkcd", "ym", "in_universe", "in_universe_all", "ret_next", "sw_name",
           "mv_float", "mv_float_lag"]
    keep = [c for c in key + PAPER if c in pan.columns]
    d = pan[keep].copy()
    d["ym"] = d["ym"].astype(str)
    del pan

    b = pd.read_parquet(BARRA_IN)
    b["ym"] = b["ym"].astype(str)
    b = b.rename(columns={"stkcd": "Stkcd"})
    b = b.rename(columns={s: "BARRA_" + s for s in s12.STY.STYLES})
    d = d.merge(b, on=["ym", "Stkcd"], how="left")
    FEATS = [c for c in PAPER + BARRA if c in d.columns]
    log("合并 Barra 后 %d 行，特征 %d 个，Barra 覆盖 %.1f%%"
        % (len(d), len(FEATS), 100 * d[BARRA].notna().mean().mean()))

    raw = d[["Stkcd", "ym", "in_universe", "in_universe_all", "ret_next",
             "mv_float", "mv_float_lag"] + FEATS]
    raw.to_parquet(OUT_RAW, index=False)
    log("已写出 %s (%.0f MB)" % (os.path.basename(OUT_RAW),
                                 os.path.getsize(OUT_RAW) / 1e6))

    rf = pd.read_parquet(RF_IN).set_index("ym")["rf_m"].to_dict()
    bm = pd.read_parquet(BENCH_IN).set_index("ym")["bench_vw"].to_dict()

    parts = []
    months = sorted(d["ym"].unique())
    for i, ym in enumerate(months):
        g = d[d["ym"] == ym]
        u = g[g["in_universe_all"].fillna(False)]
        if len(u) < MIN_STOCKS:
            continue
        X = u[FEATS].astype("float64").replace([np.inf, -np.inf], np.nan)
        cnt = X.notna().sum()
        R = X.rank(method="average", na_option="keep")
        Z = (R - 1.0).div((cnt - 1.0).replace(0.0, np.nan), axis=1) * 2.0 - 1.0
        Z = Z.fillna(0.0).astype("float32")
        Z.columns = ["z_" + c for c in FEATS]
        Z.insert(0, "ym", ym)
        Z.insert(0, "Stkcd", u["Stkcd"].to_numpy())

        r = u["ret_next"].astype("float64")
        rw = r
        if r.notna().sum() >= 20:
            lo, hi = r.quantile([0.01, 0.99])
            rw = r.clip(lo, hi)
        Z["ret_raw"] = r.astype("float32").to_numpy()
        Z["ret_w"] = rw.astype("float32").to_numpy()
        Z["mv_float"] = u["mv_float"].astype("float64").to_numpy()
        Z["mv_float_lag"] = u["mv_float_lag"].astype("float64").to_numpy()

        act = (pd.Period(ym, freq="M") + 1).strftime("%Y-%m")
        rfm = rf.get(act, np.nan)
        bmk = bm.get(act, np.nan)
        Z["ym_act"] = act
        Z["rf_m"] = np.float32(rfm) if rfm == rfm else np.float32(np.nan)
        Z["bench"] = np.float32(bmk) if bmk == bmk else np.float32(np.nan)
        Z["ret_ex"] = (Z["ret_w"] - Z["rf_m"]).astype("float32")
        Z["ret_raw_ex"] = (Z["ret_raw"] - Z["rf_m"]).astype("float32")
        Z["bench_ex"] = (Z["bench"] - Z["rf_m"]).astype("float32")
        parts.append(Z)
        if (i + 1) % 60 == 0:
            log("  %d/%d" % (i + 1, len(months)))

    Z = pd.concat(parts, ignore_index=True)
    ORDER = ["Stkcd", "ym", "ym_act", "ret_raw", "ret_raw_ex", "ret_w", "ret_ex",
             "rf_m", "bench", "bench_ex", "mv_float", "mv_float_lag"]
    Z = Z[ORDER + [c for c in Z.columns if c not in ORDER]]
    Z.to_parquet(OUT_Z, index=False)
    log("已写出 %s (%.0f MB)  %d 行"
        % (os.path.basename(OUT_Z), os.path.getsize(OUT_Z) / 1e6, len(Z)))

    main_z = pd.read_parquet(os.path.join(BASE, "特征_论文54加Barra15_z值.parquet"),
                             columns=["Stkcd", "ym"])
    g1 = Z.groupby("ym").size()
    g0 = main_z.groupby("ym").size()
    log("")
    log("| 口径 | 行数 | 股票 | 月均 | 最小月 | 最大月 |")
    log("|---|---|---|---|---|---|")
    log("| 主表（剔市值后 30%%） | %d | %d | %.0f | %d | %d |"
        % (len(main_z), main_z.Stkcd.nunique(), g0.mean(), g0.min(), g0.max()))
    log("| 对照（不剔） | %d | %d | %.0f | %d | %d |"
        % (len(Z), Z.Stkcd.nunique(), g1.mean(), g1.min(), g1.max()))
    log("")
    log("ret_raw 缺失 %d 行（%.4f%%）；ret_ex 非空 %.4f%%"
        % (Z.ret_raw.isna().sum(), 100 * Z.ret_raw.isna().mean(),
           100 * Z.ret_ex.notna().mean()))
    log("")
    log("口径与主表一致：逐月截面 2(rank−1)/(n−1)−1，仅在对照域内排序，缺失填 0；")
    log("ret_raw 未缩尾，ret_w 为域内 1%/99% 缩尾；rf/bench 按收益实现月（ym+1）对齐。")
    log("")
    log("耗时 %.1f 分钟" % ((time.time() - t0) / 60))

    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
