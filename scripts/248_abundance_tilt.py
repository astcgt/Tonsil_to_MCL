#!/usr/bin/env python
"""步驟 248：步驟 242／243 留下的「沒有機制」—— 現在有一個可檢定的候選：隨表現量傾斜。

步驟 247 看到的新線索
---------------------
在**未經錨點正規化**的 CP10K 上，十個參考基因的 delta **全部為正**（10/0，沒有正負分裂），
但量級差到 **39 倍**：

    TMSB4X +0.5550、RPL13A +0.4283、RPS6 +0.4122、EEF1A1 +0.3873、RPLP0 +0.3869、
    ACTB +0.3841、PPIA +0.3540、GAPDH +0.3504、YWHAZ +0.1284、**HPRT1 +0.0144**

前八個是高表現基因、後兩個是中等表現。也就是說：
**步驟 243 看到的「正負號分裂」是錨點正規化自己造成的**（錨點全是高表現基因，
校正後中等表現的被過度校正成負），**內在的模式不是分裂，是一個隨表現量的梯度**。

這把 242／243 的「它沒有機制」變成一個可以否證的具體假設。

事先寫死的檢定與判準（在跑之前寫完）
------------------------------------
T1 **主要假設**：全基因組逐基因的 delta 與該基因的平均表現量**正相關**。
   規則：Spearman **r > 0.5**、p < 1×10⁻¹⁰（基因數上萬，門檻要嚴）。
T2 **虛無對照（守門，沿用步驟 247 校驗過的設計）**：把**同一組**惡性細胞隨機切兩半
   （兩半大小比照真實對比），跑完全相同的管線。
   構造上沒有真實差異，所以 delta 與表現量的相關必須**接近 0**（|r| < 0.15）。
   不過 → 這個相關是管線的產物而非對比的產物，T1 不可解讀，整支作廢。
T3 **效應的形狀**：把基因按平均表現量分十分位，報每個十分位的 delta 中位數。
   若 T1 成立，應看到單調上升。這一項是描述性的，用來讓別人判斷該怎麼校正。
T4 **可否證的對照**：若傾斜是真的，那麼**只用高表現基因當錨點**必然過度校正中低表現基因
   （這正是 243 的保留驗證集所見）。報「錨點正規化後」的 delta 與表現量的相關：
   它應該變成**負的**（過度校正）。

事先預測（記入誠實清單）
- T2 會過（步驟 247 已證明隨機半切的參考基因 RD_maxabs 只有 0.0227）。
- T1 會過，我預測 Spearman **r 在 0.5–0.8 之間**。
- T4 的錨點後相關會是負的。

**如果 T1 成立，它解釋的不只是本專案**：任何用 CP10K／logCPM 做兩群比較的單細胞分析，
只要兩群的整體轉錄體不同，就會得到一個隨表現量傾斜的系統性偏移，
而那個偏移無法用單一尺度因子移除（步驟 242／243 已實證兩種常見做法都失敗）。

輸出 results/248_*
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
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
EXT = f"{BASE}/data/external_mcl/GSE303064"
RES = f"{BASE}/results"
sc.settings.n_jobs = 16

BCELL = ["CD79A", "CD79B", "MS4A1", "CD19", "BANK1", "PAX5"]
TCELL = ["CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD247", "TRBC2"]
MYE = ["LYZ", "CST3", "AIF1", "FCN1", "S100A8", "S100A9", "ITGAM", "CD14"]
ANCHOR = ["RPL13A", "RPS6", "ACTB", "GAPDH", "TMSB4X"]
MIN_DETECT = 0.02          # 只分析在 ≥2% 細胞中被偵測到的基因
T1_MIN_R, T2_MAX_R = 0.5, 0.15


def log(*a):
    print("[248]", *a, flush=True)


def main():
    rng = np.random.default_rng(0)
    acc = {}   # gene -> lists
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
        names = np.asarray(A.var_names)
        gi = {k: i for i, k in enumerate(names)}
        X = A.X[keep]
        X = X.toarray() if sp.issparse(X) else np.asarray(X)
        cc = X[:, gi["CCND1"]]
        mal, nor = cc > 0.5, cc == 0
        if mal.sum() < 100 or nor.sum() < 50:
            continue

        det = (X > 0).mean(0)
        ok = det >= MIN_DETECT
        mean_all = X.mean(0)
        d_real = X[mal].mean(0) - X[nor].mean(0)

        idx = np.where(mal)[0]
        rng.shuffle(idx)
        nb = int(nor.sum())
        hb, ha = idx[:nb], idx[nb:]
        d_null = X[ha].mean(0) - X[hb].mean(0)

        aidx = [gi[g] for g in ANCHOR if g in gi]
        anc_m = X[np.ix_(mal, aidx)].mean(1).mean()
        anc_n = X[np.ix_(nor, aidx)].mean(1).mean()
        d_anch = d_real - (anc_m - anc_n)

        for j in np.where(ok)[0]:
            g = names[j]
            e = acc.setdefault(g, {"abund": [], "real": [], "null": [], "anch": []})
            e["abund"].append(float(mean_all[j]))
            e["real"].append(float(d_real[j]))
            e["null"].append(float(d_null[j]))
            e["anch"].append(float(d_anch[j]))
        log("  %s：惡性 %d／非惡性 %d｜可分析基因 %d" % (s, int(mal.sum()),
                                                      int(nor.sum()), int(ok.sum())))
        del A, X

    rows = []
    for g, e in acc.items():
        if len(e["real"]) < 10:          # 至少在 10 個樣本裡出現
            continue
        rows.append(dict(gene=g, n_samples=len(e["real"]),
                         abundance=float(np.median(e["abund"])),
                         delta_real=float(np.median(e["real"])),
                         delta_null=float(np.median(e["null"])),
                         delta_anchored=float(np.median(e["anch"]))))
    D = pd.DataFrame(rows)
    D.to_csv(f"{RES}/248_gene_delta_vs_abundance.csv.gz", index=False,
             compression="gzip")
    log("\n可分析基因 %d（在 ≥10 個樣本、≥%.0f%% 細胞中偵測到）"
        % (len(D), MIN_DETECT * 100))

    out = {"n_genes": int(len(D)), "min_detect_frac": MIN_DETECT}

    # --------------------------------------------------------- T2 ---
    r2 = spearmanr(D.abundance, D.delta_null)
    t2 = bool(abs(r2.statistic) < T2_MAX_R)
    out["T2_null_control"] = {
        "rule": "隨機半切的 delta 與表現量相關 |r| < %.2f" % T2_MAX_R,
        "spearman_r": float(r2.statistic), "pvalue": float(r2.pvalue), "pass": t2}
    log("\n=== T2 虛無對照（同一組惡性細胞隨機半切）===")
    log("  delta vs 表現量：Spearman r = %+.4f (p = %.3g) → %s"
        % (r2.statistic, r2.pvalue, "過" if t2 else "**不過，整支作廢**"))
    if not t2:
        out["verdict"] = "VOID_pipeline_artefact"
        json.dump(out, open(f"{RES}/248_abundance_tilt.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # --------------------------------------------------------- T1 ---
    r1 = spearmanr(D.abundance, D.delta_real)
    t1 = bool(r1.statistic > T1_MIN_R and r1.pvalue < 1e-10)
    out["T1_abundance_tilt"] = {
        "rule": "真實對比的 delta 與表現量 Spearman r > %.1f 且 p < 1e-10" % T1_MIN_R,
        "spearman_r": float(r1.statistic), "pvalue": float(r1.pvalue), "pass": t1}
    log("\n=== T1 主要假設：delta 隨表現量傾斜 ===")
    log("  真實對比：Spearman r = **%+.4f** (p = %.3g) → %s"
        % (r1.statistic, r1.pvalue, "過" if t1 else "不過"))

    # --------------------------------------------------------- T3 ---
    D["dec"] = pd.qcut(D.abundance, 10, labels=False, duplicates="drop")
    t3 = D.groupby("dec").agg(n=("gene", "size"),
                              abund=("abundance", "median"),
                              real=("delta_real", "median"),
                              null=("delta_null", "median"),
                              anch=("delta_anchored", "median")).reset_index()
    out["T3_by_decile"] = t3.to_dict(orient="records")
    log("\n=== T3 按表現量十分位 ===")
    log("%4s %7s %10s %12s %12s %12s" % ("十分位", "基因數", "表現量中位",
                                         "真實 delta", "虛無 delta", "錨點後 delta"))
    for _, r in t3.iterrows():
        log("%4d %7d %10.4f %12.4f %12.4f %12.4f"
            % (r.dec, r.n, r.abund, r.real, r.null, r.anch))

    # --------------------------------------------------------- T4 ---
    r4 = spearmanr(D.abundance, D.delta_anchored)
    t4 = bool(r4.statistic < 0)
    out["T4_anchoring_overcorrects"] = {
        "rule": "錨點正規化（全用高表現基因）後，delta 與表現量的相關應變負",
        "spearman_r": float(r4.statistic), "pvalue": float(r4.pvalue), "pass": t4}
    log("\n=== T4 錨點正規化是否過度校正 ===")
    log("  錨點後：Spearman r = %+.4f (p = %.3g) → %s"
        % (r4.statistic, r4.pvalue,
           "是，過度校正（與 243 的保留驗證集一致）" if t4 else "否"))

    out["verdict"] = ("abundance_tilt_confirmed" if (t1 and t2) else
                      "no_tilt" if t2 else "VOID_pipeline_artefact")
    log("\n*** 判定：%s ***" % out["verdict"])
    if out["verdict"] == "abundance_tilt_confirmed":
        log("    242／243 留下的「沒有機制」現在有機制了：**偏移隨表現量傾斜**。")
        log("    這不是單一尺度因子，所以深度等化與錨點正規化都修不掉 ——")
        log("    兩者失敗的方式（242 幾乎沒變、243 正負分裂）都是這個傾斜的直接後果。")

    json.dump(out, open(f"{RES}/248_abundance_tilt.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/248_abundance_tilt.json、248_gene_delta_vs_abundance.csv.gz")
    return 0


if __name__ == "__main__":
    sys.exit(main())
