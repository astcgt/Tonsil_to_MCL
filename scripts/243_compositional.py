#!/usr/bin/env python
"""步驟 243：步驟 242 的守門失敗了，而失敗的方式推翻了步驟 231 的診斷。

步驟 242 發生了什麼
-------------------
把每顆細胞降抽樣到**完全相同**的 800 UMI（實測惡性 800 vs 非惡性 800），
五個無所不在的基因的偏移**幾乎沒有改變**：
    `RPL13A` +0.4283 → +0.4238（剩 0.99）、`TMSB4X` +0.5550 → +0.5506（0.99）、
    `ACTB` +0.3841 → +0.4246（1.11）、`RPS6` 0.86、`GAPDH` 0.60
事先寫的 G0 門檻要求掉到 50% 以下 → **未通過，整支作廢，不解讀任何結果**。
我事先預測 G0「會過」，**判錯**。

這個失敗的方式本身就是答案
--------------------------
深度已經被構造性地消除了，偏移還在 → **它從來就不是深度假象**。
步驟 231 量到的「深度差 1.456 倍」與「假訊號大小」的相關（Spearman 0.705）是真的，
但那是**相關而非機制** —— 深度差與真正的原因共變，消除深度並不會消除原因。

真正的候選機制是**組成性**：CP10K 量的是「這個基因佔整個轉錄體的比例」。
如果惡性細胞把較大比例的轉錄體分配給高表現基因，那麼**每一個高表現基因都會讀起來偏高**，
而這與深度無關，降抽樣也不會動到它。CP10K 在原理上分不開
「這個基因上升」與「其他東西下降」。

本支要做兩件事
--------------
M1 **檢驗機制（不是斷言）**：在**相同深度**下比較兩組的轉錄體集中度 ——
   前 50 個基因佔總 count 的比例，以及 count 分布的 Shannon 熵。
   預測：惡性細胞**更集中**（前 50 佔比更高、熵更低）。
   成立 → 組成性機制得到支持；不成立 → 我連第二個解釋也錯了，必須如實記錄。
M2 **換一個對組成性偏移不敏感的統計量**：以一組參考基因的幾何平均當內部錨點，
       delta = [log1p(g) − mean_anchor log1p] 在惡性與非惡性之間的差。
   全域性的乘法偏移會同時作用在基因與錨點上，相減即消去。

門檻（事先寫死，在任何 243 數字落地之前）
-----------------------------------------
錨點集（用來正規化）：`RPL13A`、`RPS6`、`ACTB`、`GAPDH`、`TMSB4X`
**保留驗證集（不參與正規化，純粹用來判斷有沒有校正成功）**：
   `EEF1A1`、`RPLP0`、`PPIA`、`HPRT1`、`YWHAZ`
   —— 刻意全部避開免疫與 MHC 相關基因。

G0' **校正有效性（守門）**：**保留驗證集**的 median delta 必須
   五個都 |delta| < 0.10，且不得五個全部同向。
   用保留集而不是錨點集，是因為錨點集在構造上必然歸零，拿它當門檻是循環論證。
G1 **`CIITA` 可偵測性（守門）**：同步驟 242（≥ 10/19 樣本、≥ 2% 惡性細胞）。
   步驟 242 實測偵測率中位數約 0.066，所以這一關預期會過。
R1 **陽性對照**：`CCND1` 仍須顯著為正。
R2 **主要判定**：`CIITA` median delta < 0、≥ 15/19 同向為負、padj < 0.05。
R3 **結構基因**：`HLA-DRA`／`CD74`／`HLA-DRB1` 至少兩個不再顯著為正。
R4 **身分對照**：`EBF1`／`MEF2C` 維持為負。

事先預測（記入誠實清單）
- M1 **成立**（惡性是純系群體，轉錄體較集中）—— 我給八成。
- G0' **會過**。這是本支的關鍵風險：若保留集仍偏移，表示連錨點正規化也修不掉，
  那麼這個對比在任何正規化下都不可解讀，而那本身是一個要寫進報告的結論。
- R2 **會過，而且比未校正更強** —— 因為組成性偏誤是把所有基因往上推，
  `CIITA` 是逆著偏誤下降的。
- R3 會過。

輸出 results/243_*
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
from scipy.stats import wilcoxon, mannwhitneyu

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
EXT = f"{BASE}/data/external_mcl/GSE303064"
RES = f"{BASE}/results"
sc.settings.n_jobs = 16

TARGET_UMI = 800
BCELL = ["CD79A", "CD79B", "MS4A1", "CD19", "BANK1", "PAX5"]
TCELL = ["CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD247", "TRBC2"]
MYE = ["LYZ", "CST3", "AIF1", "FCN1", "S100A8", "S100A9", "ITGAM", "CD14"]

ANCHOR = ["RPL13A", "RPS6", "ACTB", "GAPDH", "TMSB4X"]
HELDOUT = ["EEF1A1", "RPLP0", "PPIA", "HPRT1", "YWHAZ"]
MASTER = ["CIITA", "RFX5", "RFXAP", "RFXANK", "NLRC5"]
STRUCT = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1",
          "CD74", "HLA-DMB"]
IDENTITY = ["EBF1", "MEF2C", "PAX5", "POU2F2", "SPIB"]
POS = ["CCND1", "SOX11"]
GENES = sorted(set(ANCHOR + HELDOUT + MASTER + STRUCT + IDENTITY + POS))
G1_MIN_FRAC, G1_MIN_SAMPLES, R2_MIN_NEG = 0.02, 10, 15
G0_MAX_ABS = 0.10


def log(*a):
    print("[243]", *a, flush=True)


def downsample(C, target, rng):
    C = C.tocsr().astype(np.int64)
    out = C.copy()
    tot = np.asarray(C.sum(1)).ravel()
    for i in range(C.shape[0]):
        if tot[i] <= target:
            continue
        s, e = C.indptr[i], C.indptr[i + 1]
        out.data[s:e] = rng.multivariate_hypergeometric(
            C.data[s:e].astype(np.int64), int(target))
    out.eliminate_zeros()
    return out


def main():
    rng = np.random.default_rng(0)
    rows, det, conc = [], [], []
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
        raw = A.X.copy()
        B0 = A.copy()
        sc.pp.normalize_total(B0, target_sum=1e4); sc.pp.log1p(B0)
        for nm, gl in [("B", BCELL), ("T", TCELL), ("My", MYE)]:
            sc.tl.score_genes(B0, [x for x in gl if x in B0.var_names],
                              score_name=nm + "_s")
        keep = ((B0.obs.B_s > 0.15) & (B0.obs.T_s < 0.1)
                & (B0.obs.My_s < 0.1)).to_numpy()
        if keep.sum() < 150 or "CCND1" not in A.var_names:
            continue
        gi = {k: i for i, k in enumerate(A.var_names)}
        X0 = B0.X[keep]
        X0 = X0.toarray() if sp.issparse(X0) else np.asarray(X0)
        cc = X0[:, gi["CCND1"]]
        mal, nor = cc > 0.5, cc == 0
        if mal.sum() < 100 or nor.sum() < 50:
            continue
        del B0, X0

        Cds = downsample(sp.csr_matrix(raw[keep]), TARGET_UMI, rng)
        CD = Cds.toarray().astype(np.float64)

        # ---------------- M1 集中度（相同深度下）----------------
        srt = -np.sort(-CD, axis=1)
        top50 = srt[:, :50].sum(1) / np.maximum(CD.sum(1), 1)
        P = CD / np.maximum(CD.sum(1, keepdims=True), 1)
        with np.errstate(divide="ignore", invalid="ignore"):
            ent = -np.nansum(np.where(P > 0, P * np.log(P), 0.0), axis=1)
        conc.append(dict(sample=s,
                         top50_mal=float(np.median(top50[mal])),
                         top50_nor=float(np.median(top50[nor])),
                         entropy_mal=float(np.median(ent[mal])),
                         entropy_nor=float(np.median(ent[nor])),
                         p_top50=float(mannwhitneyu(top50[mal], top50[nor],
                                                    alternative="greater").pvalue)))

        # ---------------- M2 錨點正規化 ----------------
        L = np.log1p(CD)
        aidx = [gi[g] for g in ANCHOR if g in gi]
        anc = L[:, aidx].mean(1, keepdims=True)
        Lr = L - anc

        rec = dict(sample=s, n_mal=int(mal.sum()), n_nor=int(nor.sum()))
        drec = dict(sample=s)
        for g in GENES:
            if g in gi:
                rec[g] = float(Lr[mal, gi[g]].mean() - Lr[nor, gi[g]].mean())
                drec[g] = float((CD[mal, gi[g]] > 0).mean())
            else:
                rec[g] = drec[g] = np.nan
        rows.append(rec); det.append(drec)
        log("  %s：惡性 %d／非惡性 %d｜前50佔比 %.3f vs %.3f｜熵 %.3f vs %.3f｜"
            "CIITA delta %+.4f"
            % (s, rec["n_mal"], rec["n_nor"], conc[-1]["top50_mal"],
               conc[-1]["top50_nor"], conc[-1]["entropy_mal"],
               conc[-1]["entropy_nor"], rec["CIITA"]))
        del A, CD, L, Lr

    df = pd.DataFrame(rows); dd = pd.DataFrame(det); cc_df = pd.DataFrame(conc)
    df.to_csv(f"{RES}/243_anchor_delta.csv", index=False)
    cc_df.to_csv(f"{RES}/243_concentration.csv", index=False)
    n = len(df)
    log("\n可用樣本 %d" % n)
    out = {"n_samples": int(n), "target_umi": TARGET_UMI,
           "anchor_genes": ANCHOR, "heldout_genes": HELDOUT}

    # ---------------------------------------------------- M1 ---
    d_top = cc_df.top50_mal - cc_df.top50_nor
    d_ent = cc_df.entropy_mal - cc_df.entropy_nor
    m1 = bool((d_top > 0).sum() >= 15 and (d_ent < 0).sum() >= 15)
    out["M1_compositional_mechanism"] = {
        "rule": "相同深度下，惡性細胞的前 50 基因佔比更高、熵更低，各 ≥ 15/19 樣本",
        "median_top50_diff": float(d_top.median()),
        "n_samples_top50_higher": int((d_top > 0).sum()),
        "median_entropy_diff": float(d_ent.median()),
        "n_samples_entropy_lower": int((d_ent < 0).sum()),
        "pass": m1}
    log("\n=== M1 機制檢驗：惡性細胞的轉錄體在相同深度下更集中嗎 ===")
    log("  前 50 基因佔比差（惡性−非惡性）中位 %+.4f，%d/%d 樣本為正"
        % (d_top.median(), (d_top > 0).sum(), n))
    log("  Shannon 熵差 中位 %+.4f，%d/%d 樣本為負" % (d_ent.median(), (d_ent < 0).sum(), n))
    log("  M1 %s" % ("成立 → 組成性機制得到支持" if m1 else "**不成立 → 我第二個解釋也錯了**"))

    res = []
    for g in GENES:
        v = df[g].dropna().to_numpy()
        if len(v) < 5:
            continue
        try:
            p = float(wilcoxon(v).pvalue)
        except Exception:
            p = float("nan")
        res.append(dict(gene=g, median_delta=float(np.median(v)),
                        n_neg=int((v < 0).sum()), n_pos=int((v > 0).sum()),
                        n=len(v), pvalue=p,
                        det_median=float(np.median(dd[g].dropna()))))
    R = pd.DataFrame(res)
    R["padj"] = np.minimum(1.0, R.pvalue * len(R))
    R.to_csv(f"{RES}/243_gene_stats.csv", index=False)
    out["stats"] = R.to_dict(orient="records")

    def row(g):
        m = R[R.gene == g]
        return None if m.empty else m.iloc[0]

    # ---------------------------------------------------- G0' ---
    log("\n=== G0' 校正有效性（**保留**驗證集，未參與正規化）===")
    ok, same = [], 0
    for g in HELDOUT:
        q = row(g)
        if q is None:
            log("  %-8s 不在資料裡" % g); continue
        good = bool(abs(q["median_delta"]) < G0_MAX_ABS)
        ok.append(good)
        same += int(q["n_pos"] == n or q["n_neg"] == n)
        log("  %-8s median delta %+8.4f｜%2d/%d 正｜padj %.3g %s"
            % (g, q["median_delta"], q["n_pos"], n, q["padj"],
               "" if good else "← 超過 ±0.10"))
    g0 = bool(ok and all(ok) and same < len(ok))
    out["G0_heldout_control"] = {
        "rule": "保留驗證集五個基因 |median delta| 都 < %.2f 且不得全部同向" % G0_MAX_ABS,
        "n_all_same_direction": same, "pass": g0}
    log("  G0' %s" % ("通過 → 組成性偏移已被錨點消除" if g0
                      else "**未通過 → 這個對比在任何正規化下都不可解讀**"))
    if not g0:
        out["verdict"] = "VOID_contrast_uninterpretable"
        json.dump(out, open(f"{RES}/243_compositional.json", "w"),
                  indent=2, ensure_ascii=False)
        log("\n*** 判定：VOID_contrast_uninterpretable ***")
        log("    這不是「沒做出來」，而是一個結論：")
        log("    `CCND1`==0 當對照的這個對比，組成性偏移修不掉，任何方向的 delta 都不可採信。")
        return 1

    # ---------------------------------------------------- G1 / R ---
    nok = int((dd["CIITA"] >= G1_MIN_FRAC).sum())
    g1 = bool(nok >= G1_MIN_SAMPLES)
    out["G1_ciita_detectable"] = {"n_samples_passing": nok, "pass": g1}
    qc, qi = row("CCND1"), row("CIITA")
    r1 = bool(qc is not None and qc["median_delta"] > 0 and qc["padj"] < 0.05)
    r2 = bool(qi is not None and qi["median_delta"] < 0
              and qi["n_neg"] >= R2_MIN_NEG and qi["padj"] < 0.05)
    s3 = [g for g in ["HLA-DRA", "CD74", "HLA-DRB1"]
          if row(g) is not None and not (row(g)["median_delta"] > 0
                                         and row(g)["padj"] < 0.05)]
    r3 = bool(len(s3) >= 2)
    r4 = bool(all(row(g) is not None and row(g)["median_delta"] < 0
                  for g in ["EBF1", "MEF2C"]))
    out["R1_positive_control"] = {"median_delta": float(qc["median_delta"]),
                                  "padj": float(qc["padj"]), "pass": r1}
    out["R2_ciita_down"] = {"median_delta": float(qi["median_delta"]),
                            "n_neg": int(qi["n_neg"]), "padj": float(qi["padj"]),
                            "pass": r2}
    out["R3_structural_not_up"] = {"genes_not_significantly_up": s3, "pass": r3}
    out["R4_identity_control"] = {"pass": r4}

    log("\n=== 錨點正規化後的全盤 ===")
    cls = {**{g: "主控" for g in MASTER}, **{g: "結構" for g in STRUCT},
           **{g: "身分" for g in IDENTITY}, **{g: "錨點" for g in ANCHOR},
           **{g: "保留對照" for g in HELDOUT}, **{g: "陽對" for g in POS}}
    log("%-9s %12s %10s %9s %s" % ("gene", "median_delta", "padj", "負/總", "分類"))
    for _, q in R.sort_values("median_delta").iterrows():
        log("%-9s %+12.4f %10.3g %6d/%-3d %s"
            % (q.gene, q.median_delta, q.padj, q.n_neg, q.n, cls.get(q.gene, "")))

    log("\n=== 判定 ===")
    log("  G1 `CIITA` 可偵測 %d/%d → %s" % (nok, n, "過" if g1 else "不過"))
    log("  R1 `CCND1` %+.4f, padj %.3g → %s" % (qc["median_delta"], qc["padj"],
                                                "過" if r1 else "不過"))
    log("  R2 `CIITA` %+.4f, %d/%d 負, padj %.3g → %s"
        % (qi["median_delta"], qi["n_neg"], n, qi["padj"], "過" if r2 else "不過"))
    log("  R3 結構基因不再顯著為正 %d/3 → %s" % (len(s3), "過" if r3 else "不過"))
    log("  R4 身分對照仍為負 → %s" % ("過" if r4 else "不過"))

    if not r1:
        v = "VOID_positive_control_failed"
    elif not g1:
        v = "no_power_for_CIITA"
    elif r2 and r3:
        v = "regulatory_silencing_confirmed"
    elif r2:
        v = "ciita_down_structural_unresolved"
    else:
        v = "ciita_decrease_does_not_survive"
    out["verdict"] = v
    log("\n*** 判定：%s ***" % v)
    json.dump(out, open(f"{RES}/243_compositional.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/243_compositional.json、243_gene_stats.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
