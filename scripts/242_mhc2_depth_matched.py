#!/usr/bin/env python
"""步驟 242：把外部世代的對比用**深度配對**重做，專問第二類抗原呈現。

為什麼這一支是新主線的 keystone
--------------------------------
步驟 238 顯示我們兩位病人最大的調控事件不是 MARE 軸，而是第二類抗原呈現的整套機器崩塌
（`RFX5` −3.26／−2.65，第 99.9 百分位，量級是軸線最大變化的 4–6 倍）。
而外部 19 個樣本的既有結果（步驟 41）在同一件事上是**自相矛盾**的：

| 基因 | 未校正 median delta | 同向 | padj |
|---|---|---|---|
| `CIITA`（主控因子） | **−0.0563** | 17/19 **負** | 0.0049 |
| `HLA-DRA`（結構） | +0.1520 | 3/19 負 | 0.0131 |
| `CD74`（結構） | +0.2270 | 5/19 負 | 0.0788 |
| `HLA-DRB1`（結構） | +0.1487 | 5/19 負 | 0.3687 |

步驟 231 已經證明這個對比有**定序深度混淆**，而且偏誤方向是**把每個基因都往上推**
（五個無所不在的基因 +0.350～+0.555，全部 19/19 同向，p = 3.8×10⁻⁶）。
所以上表讀起來是：主控因子**逆著偏誤**下降（保守、可信），
而結構基因那 +0.15～+0.23 **小於混淆本身的量級**（不可解讀）。
步驟 41 原本「抗原呈現無一致趨勢」的結論，很可能是把一個真實的主控因子下降
和一個假象的結構基因上升混在一起。

這一支把混淆移除後重判。**如果成立，它的意義很大**：丟掉主控因子、留下結構基因
是**可逆沉默**的特徵（原理上可用 IFN-γ／HDAC 抑制劑／CIITA 再表現打開），
而不是結構性刪除 —— 這直接接到淋巴癌的免疫治療反應。

校正方法與為什麼選它
--------------------
對**每一顆**細胞的原始 count 降抽樣到共同深度 **T = 800 UMI**。
選 800 是因為那正是 QC 下限（`total_counts >= 800`），所以**沒有任何細胞被丟掉** ——
若改用較高的 T，被丟掉的會以較淺的非惡性細胞為主，那等於用另一種方式改變組成。
惡性／非惡性的**分組仍在未降抽樣的資料上判定**（`CCND1` > 0.5 / == 0），
所以組成與步驟 41／230 完全相同，唯一改變的是測量。

事先寫死的門檻與預測（在任何 242 數字落地之前寫完）
----------------------------------------------------
G0 **校正有效性（守門，最重要）**：五個無所不在的基因（`RPL13A`、`RPS6`、`ACTB`、
   `GAPDH`、`TMSB4X`）的 median delta 必須**降到未校正值的 50% 以下**，
   且不得再出現「五個全部 19/19 同向為正」。
   不過 → 降抽樣沒有移除混淆，**不得解讀任何結果**。
G1 **`CIITA` 可偵測性（守門）**：降抽樣後 `CIITA` 仍須在 ≥ 10/19 個樣本裡、
   於 ≥ 2% 的惡性細胞中被偵測到。不過 → 判 `no_power`，**不得寫成陰性**。
   （門檻設 2% 而非 230 的 5%，因為 800 UMI 很淺，而 `CIITA` 是低表現轉錄因子；
   這個放寬是事先決定並寫明的，不是看到結果才調的。）
R1 **陽性對照**：`CCND1` 必須仍顯著為正（它是 t(11;14) 的定義性事件）。
R2 **主要判定**：`CIITA` median delta < 0、≥ 15/19 樣本同向為負、padj < 0.05。
R3 **結構基因**：`HLA-DRA`／`CD74`／`HLA-DRB1` 的 median delta 必須
   **降到未校正值的 50% 以下，或翻成負值**。
R4 **身分對照**：`EBF1`／`MEF2C` 應維持為負（它們本來就是逆著偏誤成立的）。

事先預測（會記入誠實清單，不論對錯）
- G0 **會過**（降抽樣到固定深度在構造上就移除了深度差）。
- G1 我給**七成**過 —— 這是本支真正的風險，800 UMI 很淺。
- R2 **會過**，而且比未校正時更強。
- R3 **會過**，三個結構基因至少兩個掉到一半以下。
- R4 會過。

輸出 results/242_*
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

TARGET_UMI = 800
BCELL = ["CD79A", "CD79B", "MS4A1", "CD19", "BANK1", "PAX5"]
TCELL = ["CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD247", "TRBC2"]
MYE = ["LYZ", "CST3", "AIF1", "FCN1", "S100A8", "S100A9", "ITGAM", "CD14"]

MASTER = ["CIITA", "RFX5", "RFXAP", "RFXANK", "NLRC5"]
STRUCT = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1",
          "CD74", "HLA-DMB"]
IDENTITY = ["EBF1", "MEF2C", "PAX5", "POU2F2", "SPIB"]
UBIQ = ["RPL13A", "RPS6", "ACTB", "GAPDH", "TMSB4X"]
POS = ["CCND1", "SOX11"]
GENES = MASTER + STRUCT + IDENTITY + UBIQ + POS

# 未校正的參考值（步驟 41 與 231 的既有輸出，寫死以便判定可重現）
UNCORR = {"RPL13A": 0.4283, "RPS6": 0.4122, "ACTB": 0.3841, "GAPDH": 0.3504,
          "TMSB4X": 0.5550, "CIITA": -0.0563, "HLA-DRA": 0.1520, "CD74": 0.2270,
          "HLA-DRB1": 0.1487, "EBF1": -0.1851, "MEF2C": -0.0897, "CCND1": 2.1814,
          "SOX11": 0.0902}
G1_MIN_FRAC, G1_MIN_SAMPLES, R2_MIN_NEG = 0.02, 10, 15


def log(*a):
    print("[242]", *a, flush=True)


def downsample(C, target, rng):
    """把每一列（細胞）的 count 降抽樣到 target 總數。低於 target 的保持原樣。"""
    C = C.tocsr().astype(np.int64)
    out = C.copy()
    tot = np.asarray(C.sum(1)).ravel()
    for i in range(C.shape[0]):
        t = tot[i]
        if t <= target:
            continue
        s, e = C.indptr[i], C.indptr[i + 1]
        vals = C.data[s:e]
        # 多變量超幾何：把 target 個分子分配到各基因
        picked = rng.multivariate_hypergeometric(vals.astype(np.int64), int(target))
        out.data[s:e] = picked
    out.eliminate_zeros()
    return out


def main():
    rng = np.random.default_rng(0)
    rows, det = [], []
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
        # --- 分組仍用未降抽樣的資料判定，與步驟 41／230 完全一致 ---
        B0 = A.copy()
        sc.pp.normalize_total(B0, target_sum=1e4)
        sc.pp.log1p(B0)
        for nm, gl in [("B", BCELL), ("T", TCELL), ("My", MYE)]:
            sc.tl.score_genes(B0, [x for x in gl if x in B0.var_names],
                              score_name=nm + "_s")
        keep = ((B0.obs.B_s > 0.15) & (B0.obs.T_s < 0.1)
                & (B0.obs.My_s < 0.1)).to_numpy()
        if keep.sum() < 150 or "CCND1" not in A.var_names:
            log("  %s：B 細胞 %d 顆 → 跳過" % (s, int(keep.sum())))
            continue
        gi = {k: i for i, k in enumerate(A.var_names)}
        X0 = B0.X[keep]
        X0 = X0.toarray() if sp.issparse(X0) else np.asarray(X0)
        cc = X0[:, gi["CCND1"]]
        mal, nor = cc > 0.5, cc == 0
        if mal.sum() < 100 or nor.sum() < 50:
            log("  %s：惡性 %d / 非惡性 %d → 跳過" % (s, int(mal.sum()), int(nor.sum())))
            continue
        del B0, X0

        # --- 降抽樣到共同深度，然後重新正規化 ---
        Craw = raw[keep]
        Cds = downsample(sp.csr_matrix(Craw), TARGET_UMI, rng)
        D = sc.AnnData(Cds, var=A.var.iloc[:, :0].copy())
        D.var_names = A.var_names
        counts = Cds.copy()
        sc.pp.normalize_total(D, target_sum=1e4)
        sc.pp.log1p(D)
        XD = D.X.toarray() if sp.issparse(D.X) else np.asarray(D.X)
        CD = counts.toarray() if sp.issparse(counts) else np.asarray(counts)

        rec = dict(sample=s, n_mal=int(mal.sum()), n_nor=int(nor.sum()),
                   umi_mal=float(np.median(np.asarray(Cds[mal].sum(1)).ravel())),
                   umi_nor=float(np.median(np.asarray(Cds[nor].sum(1)).ravel())))
        drec = dict(sample=s)
        for g in GENES:
            if g in gi:
                rec[g] = float(XD[mal, gi[g]].mean() - XD[nor, gi[g]].mean())
                drec[g] = float((CD[mal, gi[g]] > 0).mean())
            else:
                rec[g] = drec[g] = np.nan
        rows.append(rec); det.append(drec)
        log("  %s：惡性 %d／非惡性 %d｜降抽樣後 UMI 中位 %.0f vs %.0f｜"
            "CIITA delta %+.4f（偵測率 %.3f）"
            % (s, rec["n_mal"], rec["n_nor"], rec["umi_mal"], rec["umi_nor"],
               rec["CIITA"], drec["CIITA"]))
        del A, D, XD, CD

    df = pd.DataFrame(rows); dd = pd.DataFrame(det)
    df.to_csv(f"{RES}/242_depth_matched_delta.csv", index=False)
    dd.to_csv(f"{RES}/242_detection.csv", index=False)
    n = len(df)
    log("\n可用樣本 %d" % n)
    if n < 5:
        json.dump({"verdict": "VOID_too_few_samples", "n": n},
                  open(f"{RES}/242_mhc2.json", "w"), indent=2, ensure_ascii=False)
        return 1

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
    R["uncorrected"] = R.gene.map(UNCORR)
    R["frac_of_uncorrected"] = R.median_delta / R.uncorrected
    R.to_csv(f"{RES}/242_gene_stats.csv", index=False)

    def row(g):
        m = R[R.gene == g]
        return None if m.empty else m.iloc[0]

    out = {"n_samples": int(n), "target_umi": TARGET_UMI,
           "prereg": "本檔 docstring（commit 於結果之前）",
           "stats": R.to_dict(orient="records")}

    # ---------------------------------------------------- G0 ---
    log("\n=== G0 校正有效性（五個無所不在的基因必須掉到未校正值的 50% 以下）===")
    log("%-9s %12s %14s %8s %8s" % ("gene", "校正後", "未校正", "剩餘比", "同向"))
    g0_ok, allpos = [], 0
    for g in UBIQ:
        q = row(g)
        if q is None:
            continue
        frac = q["frac_of_uncorrected"]
        ok = bool(frac < 0.5)
        g0_ok.append(ok)
        allpos += int(q["n_pos"] == n)
        log("%-9s %+12.4f %+14.4f %8.2f %6d/%d %s"
            % (g, q["median_delta"], q["uncorrected"], frac, q["n_pos"], n,
               "" if ok else "← 未達標"))
    g0 = bool(all(g0_ok) and allpos < len(UBIQ))
    out["G0_correction_worked"] = {
        "rule": "五個無所不在的基因 median delta 都 < 未校正值的 50%，"
                "且不得五個全部 19/19 同向為正",
        "n_all_positive": allpos, "pass": g0}
    log("  G0 %s" % ("通過 → 混淆已移除" if g0 else "**未通過 → 不得解讀任何結果**"))
    if not g0:
        out["verdict"] = "VOID_correction_failed"
        json.dump(out, open(f"{RES}/242_mhc2.json", "w"), indent=2, ensure_ascii=False)
        log("\n*** 判定：VOID_correction_failed ***")
        return 1

    # ---------------------------------------------------- G1 ---
    nok = int((dd["CIITA"] >= G1_MIN_FRAC).sum())
    g1 = bool(nok >= G1_MIN_SAMPLES)
    out["G1_ciita_detectable"] = {
        "rule": "CIITA 在 ≥ %d/%d 樣本裡、≥ %.0f%% 惡性細胞中被偵測到"
                % (G1_MIN_SAMPLES, n, G1_MIN_FRAC * 100),
        "n_samples_passing": nok,
        "detection_median": float(np.median(dd["CIITA"].dropna())), "pass": g1}
    log("\n=== G1 `CIITA` 可偵測性 ===")
    log("  達標樣本 %d/%d｜偵測率中位 %.4f → %s"
        % (nok, n, np.median(dd["CIITA"].dropna()),
           "通過" if g1 else "未通過 → 判 no_power，不得寫成陰性"))

    # ---------------------------------------------------- 全盤 ---
    log("\n=== 深度配對後的全盤（降抽樣至 %d UMI）===" % TARGET_UMI)
    log("%-9s %12s %12s %8s %10s %9s %s"
        % ("gene", "校正後", "未校正", "剩餘比", "padj", "負/總", "分類"))
    cls = {**{g: "主控" for g in MASTER}, **{g: "結構" for g in STRUCT},
           **{g: "身分" for g in IDENTITY}, **{g: "無所不在" for g in UBIQ},
           **{g: "陽對" for g in POS}}
    for _, q in R.sort_values("median_delta").iterrows():
        log("%-9s %+12.4f %12s %8s %10.3g %6d/%-3d %s"
            % (q.gene, q.median_delta,
               ("%+.4f" % q.uncorrected) if pd.notna(q.uncorrected) else "—",
               ("%.2f" % q.frac_of_uncorrected) if pd.notna(q.frac_of_uncorrected) else "—",
               q.padj, q.n_neg, q.n, cls.get(q.gene, "")))

    # ---------------------------------------------------- R1–R4 ---
    qc = row("CCND1")
    r1 = bool(qc is not None and qc["median_delta"] > 0 and qc["padj"] < 0.05)
    out["R1_positive_control"] = {"median_delta": float(qc["median_delta"]),
                                  "padj": float(qc["padj"]), "pass": r1}
    qi = row("CIITA")
    r2 = bool(qi is not None and qi["median_delta"] < 0
              and qi["n_neg"] >= R2_MIN_NEG and qi["padj"] < 0.05)
    out["R2_ciita_down"] = {
        "rule": "median delta < 0、≥ %d/%d 同向為負、padj < 0.05" % (R2_MIN_NEG, n),
        "median_delta": float(qi["median_delta"]), "n_neg": int(qi["n_neg"]),
        "padj": float(qi["padj"]), "pass": r2}
    struct3 = ["HLA-DRA", "CD74", "HLA-DRB1"]
    s_ok, s_det = [], {}
    for g in struct3:
        q = row(g)
        ok = bool(q is not None and (q["median_delta"] < 0
                                     or q["frac_of_uncorrected"] < 0.5))
        s_ok.append(ok)
        s_det[g] = {"median_delta": float(q["median_delta"]),
                    "uncorrected": float(q["uncorrected"]),
                    "frac": float(q["frac_of_uncorrected"]), "pass": ok}
    r3 = bool(sum(s_ok) >= 2)
    out["R3_structural_collapse_of_artefact"] = {
        "rule": "三個結構基因至少兩個掉到未校正值 50% 以下或翻負", "per_gene": s_det,
        "n_passing": int(sum(s_ok)), "pass": r3}
    r4 = bool(all(row(g) is not None and row(g)["median_delta"] < 0
                  for g in ["EBF1", "MEF2C"]))
    out["R4_identity_control"] = {
        "values": {g: float(row(g)["median_delta"]) for g in ["EBF1", "MEF2C"]
                   if row(g) is not None}, "pass": r4}

    log("\n=== 判定 ===")
    log("  R1 陽性對照 `CCND1` %+.4f, padj %.3g → %s"
        % (qc["median_delta"], qc["padj"], "過" if r1 else "不過"))
    log("  R2 `CIITA` 下降 %+.4f, %d/%d 負, padj %.3g → %s"
        % (qi["median_delta"], qi["n_neg"], n, qi["padj"], "過" if r2 else "不過"))
    log("  R3 結構基因的假象消失 %d/3 → %s" % (sum(s_ok), "過" if r3 else "不過"))
    log("  R4 身分對照 `EBF1`／`MEF2C` 仍為負 → %s" % ("過" if r4 else "不過"))

    if not r1:
        v = "VOID_positive_control_failed"
    elif not g1:
        v = "no_power_for_CIITA"
    elif r2 and r3:
        v = "regulatory_silencing_confirmed"
    elif r2:
        v = "ciita_down_but_structural_artefact_persists"
    else:
        v = "ciita_decrease_does_not_survive_correction"
    out["verdict"] = v
    log("\n*** 判定：%s ***" % v)
    if v == "regulatory_silencing_confirmed":
        log("    主控因子在 19 個可用樣本中下降、結構基因的上升是深度假象 ——")
        log("    這是**可逆沉默**的特徵（丟掉調控、留下結構），不是結構性刪除。")
        log("    步驟 41 的「抗原呈現無一致趨勢」據此更正。")
    elif v == "ciita_decrease_does_not_survive_correction":
        log("    `CIITA` 的下降撐不過深度校正 → 新主線的 keystone 不成立，必須如實記錄。")

    json.dump(out, open(f"{RES}/242_mhc2.json", "w"), indent=2, ensure_ascii=False)
    log("\n→ results/242_mhc2.json、242_gene_stats.csv、242_depth_matched_delta.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
