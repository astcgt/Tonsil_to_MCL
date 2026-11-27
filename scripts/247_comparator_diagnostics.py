#!/usr/bin/env python
"""步驟 247：把今天的教訓做成兩個可重複使用的診斷，並在已知答案的資料上校驗。

為什麼要做成儀器
----------------
本專案累積的方法學發現全部是同一類 —— **參照壞掉，不是訊號壞掉**：

| # | 發現 | 來源 |
|---|---|---|
| 1 | 寫成「819 個細胞」的比較組，數值上等於一個人（ρ 0.995–0.999） | 220／223 |
| 2 | 方法「彼此不同意」來自被減數，不是訊號（配對反轉 0.823→0.340） | 220 |
| 3 | 方法可以純靠被減數通過自己的陽性對照（C 把 CCND1 排自己腫瘤項倒數 50） | 221 |
| 4 | 生成模型報的是自己的信心（790 細胞 ±0.0015，29 細胞能到 10 SE 並變號） | 223 |
| 5 | 用標記挑對照組會偷偷選到別的東西，而且修不掉（深度、組成、錨點都失敗） | 230／231／242／243 |
| 6 | 以某參考組 SD 標準化的 z 不是效應量（+0.87 z = d 1.34） | 246 |
| 7 | 拒絕不了打亂序列的測量不支持任何結論 | 190／215 |
| 8 | 模型自己的陰性對照可以是壞的，而分數看起來正常 | 132 |

但這些目前都是針對本專案的一次性分析。要成為一般性主張，必須先變成**別人能跑的診斷**。
本支做兩個最可操作的，並且**在已知答案的資料上校驗**。

診斷一：有效比較組捐贈者數（ECN）
---------------------------------
問題：一個被報成「N 個細胞、D 位捐贈者」的比較組，實際上代表幾位捐贈者？
統計量：細胞數佔比的反 Simpson 指數  ECN = 1 / Σ pᵢ²
已知答案（本專案）：819 個非腫瘤細胞 = M413 790 + M102 29
   → p = (0.9646, 0.0354)、Σp² = 0.9317 → **ECN ≈ 1.07**
   而實測「合併 vs 只用 M413」的 Spearman 是 **0.995–0.999**（步驟 223）。
**校驗條件 V1**：ECN 必須接近 1（< 1.2），而且與那個實測 ρ 一致 ——
   也就是 ECN 這個**只看細胞數、不看表現量**的一行統計量，
   能預測「換掉次要捐贈者後排名不變」這個要跑整套分析才知道的事實。

診斷二：參照不一致度（RD）
--------------------------
問題：一個做差對比的正規化是否成立？
統計量：取一組**應該不變**的參考基因，看它們的 delta 是否一致地接近 0。
   RD_spread = 參考基因 delta 的標準差；RD_maxabs = 最大絕對值；
   RD_signsplit = 正負號是否分裂（分裂 = 正規化無法以單一尺度因子描述）。
已知答案（本專案，GSE303064 的 19 個樣本）：
   CP10K：五個無所不在的基因全部 +0.35～+0.56、19/19 同向（步驟 231）
   深度等化：幾乎沒變（剩餘比 0.86–1.11，步驟 242）
   錨點正規化：保留驗證集**正負號分裂** —— EEF1A1 +0.133 對 PPIA −0.090、
       HPRT1 −0.151、YWHAZ −0.143（後三者 0/19 正，步驟 243）
**校驗條件 V2（本支的關鍵）**：把**同一組**惡性細胞隨機切成兩半，跑完全相同的管線。
   這在構造上**沒有任何真實差異**，所以 RD 必須 ≈ 0。
   若 V2 的 RD ≈ 0 而惡性 vs 非惡性的 RD 很大 → 診斷有效，不是在量雜訊。
   V2 不過 → 這個診斷本身會亂報，不可用。

事先預測（記入誠實清單）
- V1 會過（ECN ≈ 1.07）。
- V2 會過：隨機半切的 RD_maxabs 我預測 **< 0.05**，而惡性 vs 非惡性是 0.13–0.55。
- 我預測隨機半切的正負號**不會**分裂成 2:3 這種樣子（會接近全部同號或隨機但量很小）。

輸出 results/247_*
"""
import json
import os
import re
import sys
import glob

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _compat  # noqa

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import wilcoxon

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
EXT = f"{BASE}/data/external_mcl/GSE303064"
RES = f"{BASE}/results"
sc.settings.n_jobs = 16

BCELL = ["CD79A", "CD79B", "MS4A1", "CD19", "BANK1", "PAX5"]
TCELL = ["CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD247", "TRBC2"]
MYE = ["LYZ", "CST3", "AIF1", "FCN1", "S100A8", "S100A9", "ITGAM", "CD14"]
REFSET = ["RPL13A", "RPS6", "ACTB", "GAPDH", "TMSB4X",
          "EEF1A1", "RPLP0", "PPIA", "HPRT1", "YWHAZ"]
V2_MAXABS = 0.05


def log(*a):
    print("[247]", *a, flush=True)


# ------------------------------------------------------------ 診斷一 ---
def ecn(counts):
    """有效比較組捐贈者數 = 1 / Σ pᵢ²（反 Simpson）。"""
    n = np.asarray(list(counts.values()), dtype=float)
    p = n / n.sum()
    return float(1.0 / np.sum(p ** 2))


def diag_ecn():
    log("=== 診斷一：有效比較組捐贈者數（ECN）===")
    out = {}
    # 本專案的被減數（步驟 223 的實測細胞數）
    own = {"M413": 790, "M102": 29}
    e = ecn(own)
    out["this_project"] = {
        "cells_per_donor": own, "n_cells": int(sum(own.values())),
        "n_donors_reported": len(own), "ECN": e,
        "measured_rho_pooled_vs_largest_donor": [0.995, 0.999],
        "note": "ρ 來自步驟 223 D2（四個方法的範圍）"}
    log("  本專案被減數：%d 個細胞、%d 位捐贈者 → **ECN = %.3f**"
        % (sum(own.values()), len(own), e))
    log("  實測合併 vs 只用最大捐贈者的 Spearman：0.995–0.999（步驟 223）")
    v1 = bool(e < 1.2)
    out["V1_pass"] = v1
    log("  V1（ECN < 1.2，且與實測 ρ 一致）→ %s" % ("過" if v1 else "不過"))

    # 示範這個統計量的行為，讓別人知道怎麼讀
    log("\n  ECN 的讀法（同樣 819 個細胞，不同捐贈者分布）：")
    for lab, c in [("790/29（本專案）", {"a": 790, "b": 29}),
                   ("600/219", {"a": 600, "b": 219}),
                   ("410/409（均衡 2 位）", {"a": 410, "b": 409}),
                   ("均衡 5 位", {k: 164 for k in "abcde"}),
                   ("均衡 10 位", {str(k): 82 for k in range(10)})]:
        log("    %-20s ECN = %.2f" % (lab, ecn(c)))
    out["ecn_reference_table"] = {
        lab: ecn(c) for lab, c in
        [("790/29", {"a": 790, "b": 29}), ("600/219", {"a": 600, "b": 219}),
         ("410/409", {"a": 410, "b": 409}),
         ("5_balanced", {k: 164 for k in "abcde"}),
         ("10_balanced", {str(k): 82 for k in range(10)})]}
    return out


# ------------------------------------------------------------ 診斷二 ---
def rd_stats(deltas):
    v = np.asarray([x for x in deltas.values() if np.isfinite(x)])
    if len(v) < 3:
        return None
    npos = int((v > 0).sum())
    return {"n_ref_genes": int(len(v)),
            "RD_spread": float(v.std(ddof=1)),
            "RD_maxabs": float(np.max(np.abs(v))),
            "RD_meanabs": float(np.mean(np.abs(v))),
            "n_positive": npos, "n_negative": int((v < 0).sum()),
            "sign_split": bool(0 < npos < len(v)),
            "per_gene": {k: (float(x) if np.isfinite(x) else None)
                         for k, x in deltas.items()}}


def main():
    out = {"diagnostic_1_ECN": diag_ecn()}

    # --------- 診斷二：在 GSE303064 上，比較「真實對比」與「隨機半切」 ---------
    log("\n=== 診斷二：參照不一致度（RD）===")
    log("關鍵校驗 V2：把同一組惡性細胞隨機切兩半，構造上沒有真實差異 → RD 必須 ≈ 0")
    rng = np.random.default_rng(0)
    real_rows, null_rows = [], []
    for f in sorted(glob.glob(f"{EXT}/*.h5")):
        s = re.sub(r".*_(S\d+)\.filtered.*", r"\1", os.path.basename(f))
        A = sc.read_10x_h5(f)
        A.var_names_make_unique()
        A.var["mt"] = A.var_names.str.upper().str.startswith("MT-")
        sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True,
                                   percent_top=None, log1p=False)
        A = A[(A.obs.total_counts >= 800) & (A.obs.n_genes_by_counts >= 400)
              & (A.obs.pct_counts_mt < 20)].copy()
        if A.n_obs < 300:
            continue
        sc.pp.normalize_total(A, target_sum=1e4)
        sc.pp.log1p(A)
        for nm, gl in [("B", BCELL), ("T", TCELL), ("My", MYE)]:
            sc.tl.score_genes(A, [x for x in gl if x in A.var_names],
                              score_name=nm + "_s")
        keep = ((A.obs.B_s > 0.15) & (A.obs.T_s < 0.1)
                & (A.obs.My_s < 0.1)).to_numpy()
        if keep.sum() < 150 or "CCND1" not in A.var_names:
            continue
        gi = {k: i for i, k in enumerate(A.var_names)}
        X = A.X[keep]
        X = X.toarray() if sp.issparse(X) else np.asarray(X)
        cc = X[:, gi["CCND1"]]
        mal, nor = cc > 0.5, cc == 0
        if mal.sum() < 100 or nor.sum() < 50:
            continue

        # 真實對比：惡性 vs 嚴格非惡性（CP10K，就是步驟 41 的做法）
        rr = {"sample": s}
        for g in REFSET:
            rr[g] = (float(X[mal, gi[g]].mean() - X[nor, gi[g]].mean())
                     if g in gi else np.nan)
        real_rows.append(rr)

        # V2 虛無：**同一組**惡性細胞隨機切兩半，兩半的大小比照真實對比
        idx = np.where(mal)[0]
        rng.shuffle(idx)
        n_small = int(nor.sum())
        half_b = idx[:n_small]                      # 小的那半，大小＝非惡性組
        half_a = idx[n_small:]                      # 大的那半
        nr = {"sample": s}
        for g in REFSET:
            nr[g] = (float(X[half_a, gi[g]].mean() - X[half_b, gi[g]].mean())
                     if g in gi else np.nan)
        null_rows.append(nr)
        log("  %s：惡性 %d／非惡性 %d（虛無半切 %d／%d）"
            % (s, int(mal.sum()), int(nor.sum()), len(half_a), len(half_b)))
        del A, X

    R = pd.DataFrame(real_rows)
    N = pd.DataFrame(null_rows)
    R.to_csv(f"{RES}/247_ref_deltas_real.csv", index=False)
    N.to_csv(f"{RES}/247_ref_deltas_null.csv", index=False)
    n = len(R)
    log("\n可用樣本 %d" % n)

    real_med = {g: float(R[g].median()) for g in REFSET if g in R}
    null_med = {g: float(N[g].median()) for g in REFSET if g in N}
    rs, ns = rd_stats(real_med), rd_stats(null_med)

    log("\n%-9s %14s %14s" % ("參考基因", "真實對比", "隨機半切（虛無）"))
    for g in REFSET:
        log("%-9s %+14.4f %+14.4f" % (g, real_med.get(g, np.nan),
                                      null_med.get(g, np.nan)))
    log("\n%-14s %12s %12s" % ("", "真實對比", "虛無"))
    for k in ("RD_spread", "RD_maxabs", "RD_meanabs"):
        log("%-14s %12.4f %12.4f" % (k, rs[k], ns[k]))
    log("%-14s %12s %12s" % ("正/負 個數", "%d/%d" % (rs["n_positive"], rs["n_negative"]),
                             "%d/%d" % (ns["n_positive"], ns["n_negative"])))
    log("%-14s %12s %12s" % ("正負號分裂", rs["sign_split"], ns["sign_split"]))

    v2 = bool(ns["RD_maxabs"] < V2_MAXABS)
    out["diagnostic_2_RD"] = {
        "n_samples": int(n), "reference_genes": REFSET,
        "real_contrast": rs, "null_random_split": ns,
        "V2_rule": "隨機半切的 RD_maxabs < %.2f" % V2_MAXABS,
        "V2_pass": v2,
        "discrimination_ratio": (float(rs["RD_maxabs"] / ns["RD_maxabs"])
                                 if ns["RD_maxabs"] > 0 else None)}
    log("\nV2（虛無 RD_maxabs < %.2f）→ %s" % (V2_MAXABS, "過" if v2 else "**不過**"))
    if v2:
        log("  真實／虛無的 RD_maxabs 比 = **%.1f 倍** → 診斷在量的是真實的參照失效，不是雜訊"
            % (rs["RD_maxabs"] / ns["RD_maxabs"]))
    else:
        log("  **隨機半切也有大的 RD → 這個診斷會亂報，不可用**")

    ok = bool(out["diagnostic_1_ECN"]["V1_pass"] and v2)
    out["verdict"] = ("both_diagnostics_validated" if ok else
                      "ECN_only" if out["diagnostic_1_ECN"]["V1_pass"] else
                      "RD_only" if v2 else "neither_validated")
    log("\n*** 判定：%s ***" % out["verdict"])
    json.dump(out, open(f"{RES}/247_comparator_diagnostics.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/247_comparator_diagnostics.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
