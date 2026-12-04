#!/usr/bin/env python
"""步驟 351：抗原呈現的訊號在**計數層**（pseudobulk ＋ 文庫大小 offset）還在嗎？

預先註冊：results/351_PREREGISTRATION.md（commit de40ce2，修訂 59c3d5a）
A = M102，B = M413。κ = 0.5 加在計數上（修訂 5）。

用法：env/tonsilmcl/bin/python -I scripts/351_pseudobulk_glm.py
輸出：results/351_pseudobulk_glm.json、results/351_per_gene.csv、results/351_null_stats.csv
"""
import argparse
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
PROC = f"{B}/data/processed"
sys.path.insert(0, f"{B}/scripts")
from importlib import import_module
_gv = import_module("306_gate_validator")

SET_RFX = ["ANKRA2", "ATP9A", "CIITA", "COL1A1", "COL1A2", "CR2", "CREBBP", "FASLG",
           "HDAC2", "HLA-A", "HLA-B", "HLA-C", "HLA-DMA", "HLA-DMB", "HLA-DOA",
           "HLA-DOB", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQA2", "HLA-DQB1",
           "HLA-DQB2", "HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-E", "HLA-F", "HLA-G",
           "IFNG", "IL4", "IRF1", "IRF2", "MMP9", "PLXNA1", "PSMC5", "RAB4B", "RFX5",
           "S100A4", "SIN3B", "SIRT1", "SLC26A3", "SMARCA4", "STAT1"]
CLASS_I = ["HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G"]
CLASS_II = [g for g in SET_RFX if g.startswith("HLA-D")]

K = 0.5                 # 偽計數，加在計數上（修訂 5）
N_NULL = 1000
KNN = 50                # S1 近鄰配對的候選數（修訂 7）
PLANT = 0.7             # G3 的植入倍率（修訂 3）
PLANT_SET = "NULL0000"  # 事先指定
FLOOR = 10              # S2 的計數下限（修訂 8）
# G1a 要重現的已申報數字（修訂 1）
REF_N = {"A_T": 10001, "A_N": 29, "B_T": 9974, "B_N": 790}
REF_MED = {"A_T": 3819.0, "A_N": 2888.0, "B_T": 3573.5, "B_N": 4297.0}


def log(*a):
    print("[351]", *a, flush=True)


def _jd(o):
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def dump(out, tag=""):
    json.dump(out, open(f"{RES}/351_pseudobulk_glm.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_jd)
    if tag:
        log("已寫出 JSON（%s）" % tag)


def void(out, code, msg):
    out["verdict"] = code
    dump(out, code)
    raise SystemExit("%s → 作廢：%s" % (code, msg))


# ---------------------------------------------------------------- 統計量
def lfc_vec(cT, cN, LT, LN):
    """計數層 log2 倍率，文庫大小以 offset 進入（修訂 5 的式子）。"""
    return np.log2((cT + K) / (cN + K)) - np.log2(LT / LN)


def stat_E1(lfc, idx, w):
    """帶號集合平均（349 的統計量有 5 個負權重，修訂 6）。idx: (n_sets, m)"""
    return (lfc[idx] * w).mean(axis=1)


def stat_E2(cT, cN, idx, LT, LN):
    """meta-gene：把集合當一個基因（修訂 8），不帶權重。"""
    return np.log2((cT[idx] + K).sum(axis=1) / (cN[idx] + K).sum(axis=1)) - np.log2(LT / LN)


def pct_in_null(real, nulls):
    """真集在虛無裡的單尾百分位（越小越負越極端）。"""
    return 100.0 * float((np.asarray(nulls) < real).mean())


def pct_self(vals, i):
    """第 i 組在其餘各組裡的百分位（留一，給 G3 用）。"""
    o = np.delete(np.asarray(vals), i)
    return 100.0 * float((o < vals[i]).mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-fake", type=int, default=300)
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()

    out = {"step": 351, "prereg": "results/351_PREREGISTRATION.md",
           "prereg_commit": "de40ce2 + 修訂 59c3d5a",
           "kappa": K, "n_null": N_NULL, "n_fake": args.n_fake, "n_boot": args.n_boot,
           "plant": PLANT, "plant_set": PLANT_SET, "knn": KNN, "floor": FLOOR}

    # ---------------------------------------------------------------- 讀資料
    log("讀 obs 與基因宇宙")
    W = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad", backed="r")
    cells = pd.Index(W.obs_names)
    universe = pd.Index(W.var_names)
    del W
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    o = lab.obs.reindex(cells)
    tum = (o.is_tumor.astype(str) == "True").values
    don = o.donor_id.astype(str).values

    log("讀原始計數 mcl_gex_raw.h5ad")
    raw = ad.read_h5ad(f"{PROC}/mcl_gex_raw.h5ad", backed="r")
    pos = pd.Index(raw.obs_names).get_indexer(cells)
    assert (pos >= 0).all(), "殘差檔有細胞不在原始計數檔裡"
    gpos = pd.Index(raw.var_names).get_indexer(universe)
    assert (gpos >= 0).all(), "測試基因宇宙有基因不在原始計數檔裡"
    order = np.argsort(pos)
    chunks, full_rowsum = [], np.zeros(len(cells))
    for s in range(0, len(order), 2000):
        sel = np.sort(pos[order[s:s + 2000]])
        X = raw.X[sel]
        X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
        full_rowsum[order[s:s + 2000]] = np.asarray(X.sum(axis=1)).ravel()
        chunks.append(X[:, gpos])
    Mall = sp.vstack(chunks, format="csr")
    inv = np.empty(len(order), dtype=int)
    inv[order] = np.arange(len(order))
    Mall = Mall[inv]                      # 回到 cells 的順序
    del chunks
    log("計數矩陣:", Mall.shape, "nnz=%.3g" % Mall.nnz)

    GRP = {"A_T": (don == "M102") & tum, "A_N": (don == "M102") & ~tum,
           "B_T": (don == "M413") & tum, "B_N": (don == "M413") & ~tum}
    MAT = {k: Mall[v] for k, v in GRP.items()}
    # 轉成 genes x cells 的 CSR，給 bootstrap／假對比的矩陣乘用
    MTC = {k: MAT[k].T.tocsr() for k in MAT}

    # ---------------------------------------------------------------- G1a 重現關卡
    g1a = {"n_cells": {}, "median_full_universe": {}, "total_test_universe": {},
           "total_full_universe": {}, "mean_per_cell": {}}
    for k, v in GRP.items():
        g1a["n_cells"][k] = int(v.sum())
        g1a["median_full_universe"][k] = float(np.median(full_rowsum[v]))
        g1a["total_full_universe"][k] = float(full_rowsum[v].sum())
        g1a["mean_per_cell"][k] = float(full_rowsum[v].mean())
    okn = all(g1a["n_cells"][k] == REF_N[k] for k in REF_N)
    okm = all(abs(g1a["median_full_universe"][k] - REF_MED[k]) <= 1.0 for k in REF_MED)
    g1a["requirement"] = ("細胞數 == %s 且全宇宙逐列加總的中位數 == %s（±1）"
                          % (REF_N, REF_MED))
    g1a["pass"] = bool(okn and okm)
    out["G1a_reproduce_depth"] = g1a
    log("G1a:", g1a["pass"], g1a["n_cells"], g1a["median_full_universe"])
    if not g1a["pass"]:
        void(out, "VOID_wrong_grouping", "細胞數或深度中位數對不上已申報的值")

    # ---------------------------------------------------------------- pseudobulk
    C = {k: np.asarray(MAT[k].sum(axis=0)).ravel().astype(np.float64) for k in MAT}
    L = {k: float(C[k].sum()) for k in C}
    for k in C:
        g1a["total_test_universe"][k] = L[k]
    out["pseudobulk"] = {
        "L_test_universe": L,
        "size_factor_ratio_T_over_N": {"A": L["A_T"] / L["A_N"], "B": L["B_T"] / L["B_N"]},
        "quantum_cpm": {"A_N": 1e6 / L["A_N"], "B_N": 1e6 / L["B_N"],
                        "A_T": 1e6 / L["A_T"], "B_T": 1e6 / L["B_T"]},
        "note": "L 是測試基因宇宙（36591）上的總計數；全宇宙（36601）總計數另列在 G1a"}
    log("pseudobulk L:", {k: "%.4g" % v for k, v in L.items()})
    log("量子（CPM）:", {k: round(v, 2) for k, v in out["pseudobulk"]["quantum_cpm"].items()})

    # ---------------------------------------------------------------- G1b 真集與權重
    net = pd.read_csv(f"{RES}/349_null_sets.csv")
    realrows = net[net.source == "REAL"]
    real = list(realrows.target)
    w = realrows.weight.values.astype(float)
    pt = pd.read_csv(f"{RES}/349_per_target.csv")
    g1b = {"n_real": len(real), "set_matches_SET_RFX": sorted(real) == sorted(SET_RFX),
           "n_negative_weight": int((w < 0).sum()),
           "weights_match_349_per_target": bool(
               np.allclose(w, pt.set_index("gene").loc[real, "weight"].values)),
           "mean_weight": float(w.mean())}
    g1b["pass"] = bool(g1b["set_matches_SET_RFX"] and g1b["weights_match_349_per_target"]
                       and g1b["n_real"] == 43)
    out["G1b_real_set"] = g1b
    log("G1b:", g1b)
    if not g1b["pass"]:
        void(out, "VOID_set_mismatch", "真集或權重與 349 不符")

    # ---------------------------------------------------------------- G1c 虛無集身分
    try:
        vj = json.load(open(f"{RES}/351_verify.json", encoding="utf-8"))
    except Exception as e:
        void(out, "VOID_set_mismatch", "讀不到 results/351_verify.json：%s" % e)
    out["G1c_null_set_identity"] = {
        "from": "results/351_verify.json", "verdict": vj.get("verdict"),
        "max_diff": vj.get("G1c_null_set_identity", {}).get("max_over_sets"),
        "n_compared": vj.get("G1c_null_set_identity", {}).get("n_compared"),
        "pass": vj.get("verdict") == "SAME_NULL_SETS"}
    log("G1c:", out["G1c_null_set_identity"])
    if not out["G1c_null_set_identity"]["pass"]:
        void(out, "VOID_set_mismatch", "dump 出來的虛無集不是 349 用的那一組")

    # ---------------------------------------------------------------- 兩條配對臂的集合索引
    gi = pd.Series(np.arange(len(universe)), index=universe)
    idx_real = gi.loc[real].values

    nulls_q = [("NULL%04d" % i) for i in range(N_NULL)]
    piv = net[net.source != "REAL"].copy()
    piv["ord"] = piv.groupby("source").cumcount()
    wmat = piv.pivot(index="source", columns="ord", values="weight").loc[nulls_q].values
    assert np.allclose(wmat, w[None, :]), "虛無集的權重向量與真集不是逐位置對應"
    tq = piv.pivot(index="source", columns="ord", values="target").loc[nulls_q].values
    IDX = {"quintile": np.vstack([idx_real, gi.loc[tq.ravel()].values.reshape(tq.shape)])}

    er = pd.read_csv(f"{RES}/351_expr_rank.csv")
    assert list(er.gene) == list(universe), "351_expr_rank.csv 的基因順序與宇宙不符"
    srt = np.argsort(er["rank"].values)          # 排名由小到大的基因位置
    posr = np.empty(len(srt), dtype=int)
    posr[srt] = np.arange(len(srt))              # 基因位置 → 排名序位
    realset = set(idx_real.tolist())
    cand = []
    for gpos_i in idx_real:
        p = posr[gpos_i]
        lo, hi = max(0, p - KNN), min(len(srt), p + KNN + 1)
        c = [j for j in srt[lo:hi] if j not in realset]
        while len(c) < KNN and (lo > 0 or hi < len(srt)):
            lo, hi = max(0, lo - KNN), min(len(srt), hi + KNN)
            c = [j for j in srt[lo:hi] if j not in realset]
        cand.append(np.array(c[:KNN] if len(c) >= KNN else c))
    out["S1_candidate_pool"] = {"knn": KNN,
                                "min_pool": int(min(len(c) for c in cand)),
                                "max_pool": int(max(len(c) for c in cand))}
    rng = np.random.default_rng(0)
    rowsn = []
    for _ in range(N_NULL):
        used, row = set(), []
        for c in cand:
            p = int(c[rng.integers(len(c))])
            t = 0
            while p in used and t < 50:
                p = int(c[rng.integers(len(c))])
                t += 1
            used.add(p)
            row.append(p)
        rowsn.append(row)
    IDX["n50"] = np.vstack([idx_real, np.array(rowsn)])
    log("集合索引:", {k: v.shape for k, v in IDX.items()}, out["S1_candidate_pool"])

    # ---------------------------------------------------------------- R1 主讀數
    def all_stats(cT, cN, LT, LN, arm, w_=None):
        lf = lfc_vec(cT, cN, LT, LN)
        ww = w if w_ is None else w_
        return stat_E1(lf, IDX[arm], ww), stat_E2(cT, cN, IDX[arm], LT, LN), lf

    out["R1"] = {}
    LFC = {}
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        LFC[pk] = lfc_vec(C[kt], C[kn], L[kt], L[kn])
        out["R1"][pk] = {}
        for arm in IDX:
            e1, e2, _ = all_stats(C[kt], C[kn], L[kt], L[kn], arm)
            out["R1"][pk][arm] = {
                "E1_real": float(e1[0]), "E1_null_median": float(np.median(e1[1:])),
                "E1_null_sd": float(e1[1:].std(ddof=1)), "E1_null_min": float(e1[1:].min()),
                "E1_percentile": pct_in_null(e1[0], e1[1:]),
                "E1_z": float((e1[0] - e1[1:].mean()) / e1[1:].std(ddof=1)),
                "E2_real": float(e2[0]), "E2_null_median": float(np.median(e2[1:])),
                "E2_percentile": pct_in_null(e2[0], e2[1:]),
                "E2_z": float((e2[0] - e2[1:].mean()) / e2[1:].std(ddof=1))}
            if arm == "quintile":
                pd.DataFrame({"set": ["REAL"] + nulls_q, "E1": e1, "E2": e2}).to_csv(
                    f"{RES}/351_null_stats_%s.csv" % pk, index=False)
        log("R1 %s:" % pk, json.dumps({a: {k: round(v, 4) for k, v in d.items()}
                                       for a, d in out["R1"][pk].items()},
                                      ensure_ascii=False))
    dump(out, "R1")

    # ---------------------------------------------------------------- R3 不變性驗證
    out["R3_invariance"] = {"theorem": "每樣本一個尺寸因子只讓所有基因的 lfc 同加一個常數；"
                                       "各集合的 mean(w) 相同，故百分位精確不變（修訂 11）"}
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        base = out["R1"][pk]["quintile"]["E1_percentile"]
        # (a) 不除文庫
        e1a, _, _ = all_stats(C[kt], C[kn], 1.0, 1.0, "quintile")
        # (b) 中位數比值
        both = (C[kt] > 0) & (C[kn] > 0)
        lg = np.log(np.vstack([C[kt][both], C[kn][both]]))
        gm = lg.mean(axis=0)
        sfT, sfN = np.exp(np.median(lg[0] - gm)), np.exp(np.median(lg[1] - gm))
        e1b, _, _ = all_stats(C[kt], C[kn], sfT, sfN, "quintile")
        out["R3_invariance"][pk] = {
            "R1_percentile": base,
            "no_library_percentile": pct_in_null(e1a[0], e1a[1:]),
            "median_of_ratios_percentile": pct_in_null(e1b[0], e1b[1:]),
            "median_of_ratios_size_factors": {"T": float(sfT), "N": float(sfN)},
            "raw_stat_no_library": float(e1a[0]),
            "raw_stat_median_of_ratios": float(e1b[0]),
            "n_genes_both_positive": int(both.sum())}
        d = out["R3_invariance"][pk]
        d["pass"] = bool(d["no_library_percentile"] == base
                         and d["median_of_ratios_percentile"] == base)
        log("R3 %s:" % pk, d["pass"], base, d["no_library_percentile"],
            d["median_of_ratios_percentile"])
    out["R3_invariance"]["pass"] = all(out["R3_invariance"][p]["pass"] for p in ("A", "B"))

    # ---------------------------------------------------------------- G3 檢定力
    i0 = nulls_q.index(PLANT_SET) + 1       # IDX 的第 0 列是真集
    out["G3_power"] = {"requirement": "植入後 %s 的百分位 < 1，且未植入時 ≥ 1" % PLANT_SET,
                       "plant": PLANT}
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        e1, _, _ = all_stats(C[kt], C[kn], L[kt], L[kn], "quintile")
        unp = pct_self(e1[1:], i0 - 1)
        cTp = C[kt].copy()
        cTp[IDX["quintile"][i0]] *= PLANT
        Lp = float(cTp.sum())
        e1p, _, _ = all_stats(cTp, C[kn], Lp, L[kn], "quintile")
        pl = pct_self(e1p[1:], i0 - 1)
        out["G3_power"][pk] = {"unplanted_stat": float(e1[i0]), "unplanted_percentile": unp,
                               "planted_stat": float(e1p[i0]), "planted_percentile": pl,
                               "delta_stat": float(e1p[i0] - e1[i0]),
                               "pass": bool(pl < 1 and unp >= 1)}
        log("G3 %s:" % pk, out["G3_power"][pk])
    out["G3_power"]["pass"] = all(out["G3_power"][p]["pass"] for p in ("A", "B"))
    if not out["G3_power"]["pass"]:
        void(out, "VOID_no_power", "植入的真效應沒被抓到，或 %s 本來就極端" % PLANT_SET)
    dump(out, "G3")

    # ---------------------------------------------------------------- G2' 假對比校準
    out["G2p_fake_contrast"] = {
        "requirement": "300 個深度配對的「腫瘤對腫瘤」假對比裡，真集百分位 < 5 的比例 "
                        "落在 [0.0123, 0.0877]（名目 0.05 的 ±3 SE）",
        "scope": "測的是深度不對稱與集合自身相關結構造成的校準偏差；"
                 "不測細胞狀態差異（那是圖譜扣除與 349 的殘差設計在處理）"}
    rngf = np.random.default_rng(1)
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        dT = np.asarray(MAT[kt].sum(axis=1)).ravel().astype(float)
        dN = np.asarray(MAT[kn].sum(axis=1)).ravel().astype(float)
        pool = []
        for x in dN:
            pool.append(np.argsort(np.abs(np.log(dT + 1) - np.log(x + 1)))[:20])
        res = {a: [] for a in IDX}
        for _ in range(args.n_fake):
            used, pick = set(), []
            for c in pool:
                p = int(c[rngf.integers(len(c))])
                t = 0
                while p in used and t < 50:
                    p = int(c[rngf.integers(len(c))])
                    t += 1
                used.add(p)
                pick.append(p)
            wv = np.zeros(MAT[kt].shape[0])
            wv[np.array(pick)] = 1.0
            cC = MTC[kt].dot(wv)                      # 假對照（深度配對）
            cF = C[kt] - cC                           # 假腫瘤 = 總和減去假對照（精確）
            LF, LC = float(cF.sum()), float(cC.sum())
            for a in IDX:
                e1, _, _ = all_stats(cF, cC, LF, LC, a)
                res[a].append(pct_in_null(e1[0], e1[1:]))
        d = {}
        for a in IDX:
            v = np.array(res[a])
            srt_v = np.sort(v) / 100.0
            n = len(v)
            ks = float(np.max(np.abs(srt_v - (np.arange(1, n + 1) - 0.5) / n)))
            d[a] = {"frac_lt_5": float((v < 5).mean()), "frac_lt_1": float((v < 1).mean()),
                    "frac_gt_95": float((v > 95).mean()), "ks_vs_uniform": ks,
                    "median_percentile": float(np.median(v)),
                    "pass": bool(0.0123 <= (v < 5).mean() <= 0.0877)}
            log("G2' %s %s:" % (pk, a), d[a])
        out["G2p_fake_contrast"][pk] = d
    out["G2p_fake_contrast"]["pass"] = all(
        out["G2p_fake_contrast"][p][a]["pass"] for p in ("A", "B") for a in IDX)
    dump(out, "G2p")
    if not out["G2p_fake_contrast"]["pass"]:
        void(out, "VOID_null_is_not_null", "沒有真效應時百分位就已經不均勻")

    # ---------------------------------------------------------------- R2 細胞 bootstrap
    out["R2_bootstrap"] = {"n_boot": args.n_boot,
                           "note": "兩組細胞各自可重抽；虛無集同步重算"}
    rngb = np.random.default_rng(2)
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        nT, nN = MAT[kt].shape[0], MAT[kn].shape[0]
        acc = {a: {"stat": [], "pct": []} for a in IDX}
        for _ in range(args.n_boot):
            wT = np.bincount(rngb.integers(0, nT, nT), minlength=nT).astype(float)
            wN = np.bincount(rngb.integers(0, nN, nN), minlength=nN).astype(float)
            cT, cN = MTC[kt].dot(wT), MTC[kn].dot(wN)
            LT, LN = float(cT.sum()), float(cN.sum())
            for a in IDX:
                e1, _, _ = all_stats(cT, cN, LT, LN, a)
                acc[a]["stat"].append(float(e1[0]))
                acc[a]["pct"].append(pct_in_null(e1[0], e1[1:]))
        d = {}
        for a in IDX:
            s = np.array(acc[a]["stat"]); p = np.array(acc[a]["pct"])
            d[a] = {"stat_ci95": [float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))],
                    "pct_ci95": [float(np.percentile(p, 2.5)), float(np.percentile(p, 97.5))],
                    "frac_pct_lt_5": float((p < 5).mean()),
                    "stat_median": float(np.median(s))}
            log("R2 %s %s:" % (pk, a), d[a])
        out["R2_bootstrap"][pk] = d
    dump(out, "R2")

    # ---------------------------------------------------------------- 敏感度臂
    out["S"] = {}
    # S2 計數下限
    keepg = np.ones(len(universe), dtype=bool)
    for k in C:
        keepg &= C[k] >= FLOOR
    s2 = {"floor": FLOOR, "n_genes_pass_floor": int(keepg.sum())}
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        lf = LFC[pk]
        d = {}
        for a in IDX:
            m = keepg[IDX[a]]
            nkeep = m.sum(axis=1)
            vals = np.where(m, lf[IDX[a]] * w[None, :], 0.0).sum(axis=1) / np.maximum(nkeep, 1)
            vals = np.where(nkeep > 0, vals, np.nan)
            ok = ~np.isnan(vals[1:])
            d[a] = {"real_n_kept": int(nkeep[0]),
                    "null_n_kept_median": float(np.median(nkeep[1:])),
                    "null_sets_usable": int(ok.sum()),
                    "percentile": (pct_in_null(vals[0], vals[1:][ok])
                                   if (ok.sum() > 0 and nkeep[0] > 0) else None)}
        s2[pk] = d
        log("S2 %s:" % pk, d)
    out["S"]["S2_count_floor"] = s2
    # S3 舊偽計數（p 加在已除文庫的值上）
    s3 = {"p": 1e-6}
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        lf = np.log2((C[kt] / L[kt] + 1e-6) / (C[kn] / L[kn] + 1e-6))
        e1 = stat_E1(lf, IDX["quintile"], w)
        s3[pk] = {"real": float(e1[0]), "percentile": pct_in_null(e1[0], e1[1:])}
    out["S"]["S3_old_pseudocount"] = s3
    log("S3:", s3)
    # S4 不加權
    s4 = {}
    for pk, (kt, kn) in (("A", ("A_T", "A_N")), ("B", ("B_T", "B_N"))):
        s4[pk] = {}
        for a in IDX:
            e1, _, _ = all_stats(C[kt], C[kn], L[kt], L[kn], a, w_=np.ones_like(w))
            s4[pk][a] = {"real": float(e1[0]), "percentile": pct_in_null(e1[0], e1[1:])}
    out["S"]["S4_unweighted"] = s4
    log("S4:", s4)

    # ---------------------------------------------------------------- 退化檢查（修訂 4）
    zr = {k: int((C[k][idx_real] == 0).sum()) for k in C}
    znull = {k: float(np.median((C[k][IDX["quintile"][1:]] == 0).sum(axis=1))) for k in C}
    out["degeneracy"] = {"real_set_zero_counts_per_group": zr,
                         "null_set_zero_counts_median_per_group": znull,
                         "A_N_quantum_cpm": out["pseudobulk"]["quantum_cpm"]["A_N"]}
    log("退化:", out["degeneracy"])

    # ---------------------------------------------------------------- R4 NB GLM（附帶）
    import statsmodels.api as sm
    y = np.vstack([C["A_T"][idx_real], C["A_N"][idx_real],
                   C["B_T"][idx_real], C["B_N"][idx_real]])          # 4 x 43
    off = np.log([L["A_T"], L["A_N"], L["B_T"], L["B_N"]])
    X = sm.add_constant(np.c_[[1, 0, 1, 0], [0, 0, 1, 1]].astype(float))
    mu = []
    for j in range(y.shape[1]):
        try:
            mu.append(sm.GLM(y[:, j], X, family=sm.families.Poisson(),
                             offset=off).fit().mu)
        except Exception:
            mu.append(np.full(4, np.nan))
    mu = np.array(mu).T
    num = np.nanmean((y - mu) ** 2 - mu)
    den = np.nanmean(mu ** 2)
    alpha = float(max(num / den, 1e-8))
    coef, se = [], []
    for j in range(y.shape[1]):
        try:
            r = sm.GLM(y[:, j], X, family=sm.families.NegativeBinomial(alpha=alpha),
                       offset=off).fit()
            coef.append(float(r.params[1])); se.append(float(r.bse[1]))
        except Exception:
            coef.append(np.nan); se.append(np.nan)
    coef = np.array(coef)
    out["R4_nb_glm"] = {
        "alpha_estimator": "動差法 α̂ = mean((y-μ)²-μ)/mean(μ²)，μ 取 Poisson 擬合值",
        "alpha": alpha, "residual_df": 1,
        "design": "~ is_tumour + donor，offset = log(L)",
        "coef_is_tumour_median": float(np.nanmedian(coef)),
        "coef_is_tumour_iqr": [float(np.nanpercentile(coef, 25)),
                               float(np.nanpercentile(coef, 75))],
        "n_genes_negative": int(np.nansum(coef < 0)), "n_genes": int(len(coef)),
        "caveat": "殘差自由度 1（4 個 pseudobulk 樣本、3 個參數），不是主要證據"}
    log("R4:", out["R4_nb_glm"])

    # ---------------------------------------------------------------- 逐基因表
    pg = pd.DataFrame({"gene": real, "weight": w,
                       "stratum": pt.set_index("gene").loc[real, "stratum"].values,
                       "mean_expr": pt.set_index("gene").loc[real, "mean_expr"].values,
                       "nb_coef": coef, "nb_se": se})
    for pk in ("A", "B"):
        pg["lfc_%s" % pk] = LFC[pk][idx_real]
    for k in C:
        pg["count_%s" % k] = C[k][idx_real]
    pg.to_csv(f"{RES}/351_per_gene.csv", index=False)
    out["R2_per_gene"] = {"file": "results/351_per_gene.csv"}
    cls = {}
    for pk in ("A", "B"):
        s = pg.set_index("gene")["lfc_%s" % pk]
        cls[pk] = {"class_I_median_lfc": float(s.loc[[g for g in CLASS_I if g in s.index]].median()),
                   "class_II_median_lfc": float(s.loc[[g for g in CLASS_II if g in s.index]].median()),
                   "all_median_lfc": float(s.median())}
    out["R2_class_split"] = cls
    log("class split:", cls)

    # ---------------------------------------------------------------- V3 形狀
    v3 = {}
    for pk in ("A", "B"):
        v3[pk] = {}
        for a in IDX:
            e1, _, _ = all_stats(C["%s_T" % pk], C["%s_N" % pk],
                                 L["%s_T" % pk], L["%s_N" % pk], a)
            s = _gv.shape(e1[1:])
            v3[pk][a] = {k: s[k] for k in ("n", "sd", "gap", "main_sd", "main_n", "ratio",
                                           "crit", "suspected_multimodal", "note")
                         if k in s}
    out["V3_null_shape"] = v3
    log("V3:", json.dumps(v3, ensure_ascii=False, default=_jd))

    # ---------------------------------------------------------------- V7 尺度對比
    v7 = {}
    for pk in ("A", "B"):
        eff = abs(out["R1"][pk]["quintile"]["E1_real"])
        det = abs(out["G3_power"][pk]["delta_stat"])
        v7[pk] = {"effect": eff, "known_detectable": det,
                  "ratio": eff / det if det > 0 else None,
                  "pass": bool(det > 0 and 0.10 <= eff / det <= 5)}
    v7["pass"] = all(v7[p]["pass"] for p in ("A", "B"))
    out["V7_scale_contrast"] = v7
    log("V7:", v7)

    # ---------------------------------------------------------------- 判定
    pq = {p: out["R1"][p]["quintile"]["E1_percentile"] for p in ("A", "B")}
    pn = {p: out["R1"][p]["n50"]["E1_percentile"] for p in ("A", "B")}
    multim = any(v3[p][a].get("suspected_multimodal") for p in ("A", "B") for a in IDX)
    both_q = all(pq[p] < 1 for p in ("A", "B"))
    both_n = all(pn[p] < 1 for p in ("A", "B"))
    if multim:
        v = "INCONCLUSIVE"
    elif both_q and both_n:
        v = "CONFIRMED_AT_COUNT_LEVEL"
    elif both_q:
        v = "CONFIRMED_COARSE_MATCH_ONLY"
    elif sum(pq[p] < 1 for p in ("A", "B")) == 1:
        v = "ONE_PATIENT_ONLY"
    elif all(pq[p] >= 5 for p in ("A", "B")):
        v = "NOT_CONFIRMED_AT_COUNT_LEVEL"
    else:
        v = "INCONCLUSIVE"
    out["verdict"] = v
    out["verdict_inputs"] = {"percentile_quintile": pq, "percentile_n50": pn,
                             "null_multimodal": multim}
    out["selftest"] = {k: out[k]["pass"] for k in
                       ("G1a_reproduce_depth", "G1b_real_set", "G1c_null_set_identity",
                        "G3_power", "G2p_fake_contrast", "R3_invariance",
                        "V7_scale_contrast")}
    dump(out, "final")
    log("DONE 判定:", v, "| selftest:", out["selftest"])


if __name__ == "__main__":
    main()
