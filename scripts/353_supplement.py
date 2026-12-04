#!/usr/bin/env python
"""步驟 353 的事後補充（標明為事後，只可能削弱，不可能加強）。

預先註冊：results/353_PREREGISTRATION.md 的「事後補充」段（commit 6897682）
**不改 353 的判定 `DEPTH_CONFOUND_NOT_EXCLUDED`。**

S1  假對照 P 對 N 的深度平衡（353 沒輸出，所以「z 是深度配對的對比」目前未被驗證）
S2  真實資料上的 LOFO **尾端**比例（中位數是恆等式，不可當關卡）
     —— 先用刻意失準的合成集合證明尾端比例抓得到

只做主臂（近鄰 50）。五分位臂已依 353 的結果退役。

用法：env/tonsilmcl/bin/python -I scripts/353_supplement.py
輸出：results/353_supplement.json
"""
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import decoupler as dc

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
PROC = f"{B}/data/processed"
sys.path.insert(0, f"{B}/scripts")
from importlib import import_module
_m349 = import_module("349_matched_null")
_p351 = import_module("351_pseudobulk_glm")
_c353 = import_module("353_ulm_calibration")
dense, depth_weights = _m349.dense, _c353.depth_weights

N_NULL = 1000
N_FAKE = 2000
N_BINS = 30


def log(*a):
    print("[353s]", *a, flush=True)


def lofo_tail(dfake, ir, inull, n_lofo=None):
    """留一假對比：以其餘假對比為中心算 z，回 REAL 在虛無 z 之中的排名百分位序列。

    n_lofo：只拿前 n_lofo 個假對比當「被留出的那一個」（參考集仍用全部其餘）。
    這只影響解析度（1/n_lofo），不影響估計量本身。
    """
    F = dfake.shape[0]
    G = F if n_lofo is None else min(n_lofo, F)
    out = np.empty(G)
    for g in range(G):
        rest = np.delete(dfake, g, axis=0)
        med = np.median(rest, axis=0)
        mad = 1.4826 * np.median(np.abs(rest - med[None, :]), axis=0)
        z = (dfake[g] - med) / np.where(mad > 0, mad, np.nan)
        zn = z[inull]
        zn = zn[np.isfinite(zn)]
        out[g] = 100.0 * float((zn < z[ir]).mean()) if np.isfinite(z[ir]) else np.nan
    return out


def main():
    out = {"step": "353-supplement", "status": "事後補充，不改 353 的判定",
           "verdict_of_353": "DEPTH_CONFOUND_NOT_EXCLUDED",
           "prereg": "results/353_PREREGISTRATION.md（事後補充段）",
           "arm": "n50", "n_fake": N_FAKE, "n_lofo": 500}

    # ---------------- S2 的前置：合成失準集合必須先被抓到 ----------------
    rng0 = np.random.default_rng(23)
    F, S = 400, 201
    base = rng0.standard_normal((F, S)) * 0.3
    tail_ok = lofo_tail(base, 0, list(range(1, S)))
    bad = base.copy()
    bad[:, 0] = rng0.standard_normal(F) * 0.9          # 真集的假對比離散度是虛無的 3 倍
    tail_bad = lofo_tail(bad, 0, list(range(1, S)))
    out["S2_synthetic_check"] = {
        "calibrated_median": float(np.nanmedian(tail_ok)),
        "calibrated_tail_lt1": float(np.nanmean(tail_ok < 1)),
        "miscalibrated_median": float(np.nanmedian(tail_bad)),
        "miscalibrated_tail_lt1": float(np.nanmean(tail_bad < 1)),
        "can_detect": bool(np.nanmean(tail_bad < 1) > 3 * max(np.nanmean(tail_ok < 1), 0.005)),
        "note": "中位數在兩種情形都該接近 50（恆等式），尾端才有資訊"}
    log("S2 合成檢查:", out["S2_synthetic_check"])
    do_s2 = out["S2_synthetic_check"]["can_detect"]
    if not do_s2:
        # 依事先寫定的規則：抓不到就不報 S2。**這件事本身是一個發現**：
        # z 把每個集合自己的假對比尺度除掉，所以「尺度被誇大」這種失準
        # 在構造上就被 z 吸收掉，留一檢查驗證不了它。
        out["S2_lofo_tail"] = {
            "reported": False,
            "reason": "合成的刻意失準集合（假對比離散度是虛無的 3 倍）"
                      "在尾端比例上與校準正確的情形分不開"
                      "（%.4f 對 %.4f），依預先註冊不報。"
                      % (out["S2_synthetic_check"]["miscalibrated_tail_lt1"],
                         out["S2_synthetic_check"]["calibrated_tail_lt1"]),
            "implication": "z 的排名對「逐集合的尺度差異」在構造上不敏感——"
                           "這正是重新標準化的目的，但也表示**這個設計裡沒有"
                           "自我驗證 z 校準的辦法**。353 的 z 讀數因此依賴"
                           "「重新標準化是正確的修法」這個未被驗證的前提。"}

    # ---------------- 讀資料、建 n50 net ----------------
    netq = pd.read_csv(f"{RES}/349_null_sets.csv")
    w43 = netq[netq.source == "REAL"].weight.values.astype(float)
    nq = ["NULL%04d" % i for i in range(N_NULL)]
    n50 = pd.read_csv(f"{RES}/352_null_sets_n50.csv")
    rows = []
    for _, r in n50.iterrows():
        for t, ww in zip(r.targets.split(";"), w43):
            rows.append({"source": r.source, "target": t, "weight": ww})
    netn = pd.DataFrame(rows)

    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names).values.astype(bool)
    don = lab.obs.donor_id.reindex(A.obs_names).values.astype(str)
    lib = lab.obs.total_counts.reindex(A.obs_names).values.astype(float)
    Ao = ad.AnnData(X=dense(A.X), obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                    var=A.var.copy())
    del A
    log("跑 ULM（observed, n50）")
    dc.mt.ulm(Ao, net=netn, tmin=5, verbose=False)
    so = Ao.obsm["score_ulm"]
    log("跑 ULM（expected, n50）")
    dc.mt.ulm(Ae, net=netn, tmin=5, verbose=False)
    se = Ae.obsm["score_ulm"]
    c = so.columns.intersection(se.columns)
    D = (so[c].values - se[c].values).astype(np.float64)
    cols = list(c)
    ir = cols.index("REAL")
    inull = [cols.index(s) for s in nq if s in cols]
    del Ao, Ae
    log("分數矩陣:", D.shape)

    rng = np.random.default_rng(11)          # 與 353 同一個種子與順序
    out["S1_depth_balance"] = {}
    if do_s2:
        out["S2_lofo_tail"] = {}
    for pk, dd in (("A", "M102"), ("B", "M413")):
        iT = np.where((don == dd) & tum)[0]
        iN = np.where((don == dd) & ~tum)[0]
        k, nT = len(iN), len(iT)
        pw = depth_weights(lib[iT], lib[iN])
        picks = [rng.choice(nT, k, replace=False, p=pw) for _ in range(N_FAKE)]

        # ---- S1 深度平衡 ----
        lN = np.log2(lib[iN])
        mN, sN = float(lN.mean()), float(lN.std(ddof=1))
        mp = np.array([float(np.log2(lib[iT[p]]).mean()) for p in picks])
        sp = np.array([float(np.log2(lib[iT[p]]).std(ddof=1)) for p in picks])
        smd = (mp - mN) / np.sqrt((sp ** 2 + sN ** 2) / 2.0)
        # 共同支撐：N 落在「沒有腫瘤細胞」的深度箱裡的細胞數
        lo = min(np.log(lib[iT]).min(), np.log(lib[iN]).min())
        hi = max(np.log(lib[iT]).max(), np.log(lib[iN]).max())
        edges = np.linspace(lo, hi + 1e-9, N_BINS + 1)
        bT = np.clip(np.digitize(np.log(lib[iT]), edges) - 1, 0, N_BINS - 1)
        bN = np.clip(np.digitize(np.log(lib[iN]), edges) - 1, 0, N_BINS - 1)
        hT = np.bincount(bT, minlength=N_BINS)
        gap = int(sum(1 for b in bN if hT[b] == 0))
        # 腫瘤整體（未配對）的 SMD，當對照
        lT = np.log2(lib[iT])
        smd_raw = (lT.mean() - mN) / np.sqrt((lT.std(ddof=1) ** 2 + sN ** 2) / 2.0)
        out["S1_depth_balance"][pk] = {
            "N_mean_log2_lib": mN, "N_sd_log2_lib": sN,
            "P_mean_log2_lib_median_over_draws": float(np.median(mp)),
            "P_mean_log2_lib_range": [float(mp.min()), float(mp.max())],
            "SMD_P_vs_N_median": float(np.median(smd)),
            "SMD_P_vs_N_range": [float(smd.min()), float(smd.max())],
            "SMD_all_tumour_vs_N_unmatched": float(smd_raw),
            "N_cells_in_bins_with_no_tumour": gap, "n_N": int(k),
            "balanced": bool(abs(np.median(smd)) < 0.1 and gap == 0),
            "criterion": "|SMD| < 0.1 且共同支撐無缺口（Cohen 的常用門檻）"}
        log("S1 %s:" % pk, out["S1_depth_balance"][pk])

        # ---- S2 LOFO 尾端 ----
        sumT = D[iT].sum(axis=0)
        dfake = np.empty((N_FAKE, D.shape[1]))
        for f, p in enumerate(picks):
            sc = D[iT[p]].sum(axis=0)
            dfake[f] = (sumT - sc) / (nT - k) - sc / k
        if do_s2:
            tail = lofo_tail(dfake, ir, inull, n_lofo=500)
            out["S2_lofo_tail"][pk] = {
                "median_rank_percentile": float(np.nanmedian(tail)),
                "tail_lt1": float(np.nanmean(tail < 1)),
                "tail_lt5": float(np.nanmean(tail < 5)),
                "nominal_lt1": 0.01, "nominal_lt5": 0.05,
                "inflation_lt1": float(np.nanmean(tail < 1) / 0.01),
                "note": "中位數接近 50 是恆等式，不是證據；看尾端"}
            log("S2 %s:" % pk, out["S2_lofo_tail"][pk])

    out["reading"] = {
        "S1": ("深度平衡成立 → T5 的「z ≈ 深度配對的腫瘤 − 自己的非腫瘤」這句話站得住；"
               "不成立 → 353 的 z 讀數要連帶降級"),
        "S2": ("尾端比例遠高於名目 → 即使逐集合標準化過，z 的排名在沒有真效應時也偏；"
               "接近名目 → z 的排名在這一軸上沒有被抓到偏誤")}
    json.dump(out, open(f"{RES}/353_supplement.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p351._jd)
    log("DONE（不改 353 的判定）")


if __name__ == "__main__":
    main()
