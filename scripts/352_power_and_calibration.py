#!/usr/bin/env python
"""步驟 352（計數層）：把檢定力量對，並跑 351 沒跑到的校準關卡。

預先註冊：results/352_PREREGISTRATION.md（commit ad45edd）
估計量的四個函式**直接 import 351**，確保與 351 逐字相同。

用法：env/tonsilmcl/bin/python -I scripts/352_power_and_calibration.py
輸出：results/352_power_and_calibration.json、results/352_null_sets_n50.csv、
      results/352_power_curve.csv、results/352_per_gene.csv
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
_p = import_module("351_pseudobulk_glm")          # 估計量與常數都沿用 351
lfc_vec, stat_E1, stat_E2, pct_in_null = _p.lfc_vec, _p.stat_E1, _p.stat_E2, _p.pct_in_null
K, N_NULL, KNN, FLOOR = _p.K, _p.N_NULL, _p.KNN, _p.FLOOR
SET_RFX, CLASS_I, CLASS_II = _p.SET_RFX, _p.CLASS_I, _p.CLASS_II
REF_N, REF_MED = _p.REF_N, _p.REF_MED

DELTAS = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3]
DELTA_MAIN = 0.7
POWER_MIN = 0.80          # 事先定下的「足夠」門檻（預先註冊）
CAL_BAND = (0.0123, 0.0877)


def log(*a):
    print("[352]", *a, flush=True)


def dump(out, tag=""):
    json.dump(out, open(f"{RES}/352_power_and_calibration.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p._jd)
    if tag:
        log("已寫出 JSON（%s）" % tag)


def void(out, code, msg):
    out["verdict"] = code
    dump(out, code)
    raise SystemExit("%s → 作廢：%s" % (code, msg))


def detect_rate(base, dl, thresh):
    """逐一植入：第 i 組位移 dl[i] 之後，在其餘各組（未植入）裡的百分位。

    回傳（偵測率, 逐組百分位）。352_gate_selftest.py 用合成輸入餵它。
    """
    base = np.asarray(base, float)
    dl = np.asarray(dl, float)
    pct = np.array([100.0 * float((np.delete(base, i) < base[i] + dl[i]).mean())
                    for i in range(len(base))])
    return float((pct < thresh).mean()), pct


def g1a_pass(n_cells, medians):
    """G1a 的重現關卡：細胞數要完全相等、深度中位數要在 ±1 個計數內。

    352_gate_selftest.py 用錯誤的輸入餵它，確認它真的判否。
    """
    return bool(all(n_cells[k] == REF_N[k] for k in REF_N)
                and all(abs(medians[k] - REF_MED[k]) <= 1.0 for k in REF_MED))


def calibration_pass(percentiles, band=CAL_BAND, thresh=5.0):
    """假對比校準：百分位 < thresh 的比例要落在 band 裡。"""
    v = np.asarray(percentiles, float)
    f = float((v < thresh).mean())
    return bool(band[0] <= f <= band[1]), f


def load():
    W = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad", backed="r")
    cells = pd.Index(W.obs_names)
    universe = pd.Index(W.var_names)
    del W
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    o = lab.obs.reindex(cells)
    tum = (o.is_tumor.astype(str) == "True").values
    don = o.donor_id.astype(str).values
    raw = ad.read_h5ad(f"{PROC}/mcl_gex_raw.h5ad", backed="r")
    pos = pd.Index(raw.obs_names).get_indexer(cells)
    gpos = pd.Index(raw.var_names).get_indexer(universe)
    assert (pos >= 0).all() and (gpos >= 0).all()
    order = np.argsort(pos)
    ch, full_rowsum = [], np.zeros(len(cells))
    for s in range(0, len(order), 2000):
        sel = np.sort(pos[order[s:s + 2000]])
        X = raw.X[sel]
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
        full_rowsum[order[s:s + 2000]] = np.asarray(X.sum(axis=1)).ravel()
        ch.append(X[:, gpos])
    M = sp.vstack(ch, format="csr")
    inv = np.empty(len(order), dtype=int)
    inv[order] = np.arange(len(order))
    M = M[inv]
    GRP = {"A_T": (don == "M102") & tum, "A_N": (don == "M102") & ~tum,
           "B_T": (don == "M413") & tum, "B_N": (don == "M413") & ~tum}
    return universe, GRP, M, full_rowsum


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-fake", type=int, default=300)
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()
    out = {"step": 352, "arm": "count_level",
           "prereg": "results/352_PREREGISTRATION.md", "prereg_commit": "ad45edd",
           "kappa": K, "n_null": N_NULL, "deltas": DELTAS, "delta_main": DELTA_MAIN,
           "power_min": POWER_MIN, "calibration_band": list(CAL_BAND),
           "n_fake": args.n_fake, "n_boot": args.n_boot}

    log("讀資料")
    universe, GRP, Mall, full_rowsum = load()
    MAT = {k: Mall[v] for k, v in GRP.items()}
    MTC = {k: MAT[k].T.tocsr() for k in MAT}
    log("計數矩陣:", Mall.shape, "nnz=%.3g" % Mall.nnz)

    # G1a 重現
    g1a = {"n_cells": {k: int(v.sum()) for k, v in GRP.items()},
           "median_full_universe": {k: float(np.median(full_rowsum[v])) for k, v in GRP.items()}}
    g1a["pass"] = g1a_pass(g1a["n_cells"], g1a["median_full_universe"])
    out["G1a_reproduce_depth"] = g1a
    log("G1a:", g1a["pass"])
    if not g1a["pass"]:
        void(out, "VOID_wrong_grouping", "細胞數或深度中位數對不上")

    C = {k: np.asarray(MAT[k].sum(axis=0)).ravel().astype(np.float64) for k in MAT}
    L = {k: float(C[k].sum()) for k in C}
    out["pseudobulk"] = {"L": L, "quantum_cpm": {k: 1e6 / L[k] for k in L}}

    # G1b 真集與權重
    net = pd.read_csv(f"{RES}/349_null_sets.csv")
    rr = net[net.source == "REAL"]
    real = list(rr.target)
    w = rr.weight.values.astype(float)
    pt = pd.read_csv(f"{RES}/349_per_target.csv").set_index("gene")
    out["G1b_real_set"] = {
        "n_real": len(real), "n_negative_weight": int((w < 0).sum()),
        "pass": bool(sorted(real) == sorted(SET_RFX)
                     and np.allclose(w, pt.loc[real, "weight"].values))}
    if not out["G1b_real_set"]["pass"]:
        void(out, "VOID_set_mismatch", "真集或權重與 349 不符")

    # G1c 虛無集身分
    vj = json.load(open(f"{RES}/351_verify.json", encoding="utf-8"))
    out["G1c_null_set_identity"] = {"verdict": vj.get("verdict"),
                                    "max_diff": vj["G1c_null_set_identity"]["max_over_sets"],
                                    "pass": vj.get("verdict") == "SAME_NULL_SETS"}
    if not out["G1c_null_set_identity"]["pass"]:
        void(out, "VOID_set_mismatch", "虛無集身分不符")
    log("G1b/G1c 過")

    # ---------------- 兩條配對臂 ----------------
    gi = pd.Series(np.arange(len(universe)), index=universe)
    idx_real = gi.loc[real].values
    nq = ["NULL%04d" % i for i in range(N_NULL)]
    piv = net[net.source != "REAL"].copy()
    piv["ord"] = piv.groupby("source").cumcount()
    assert np.allclose(piv.pivot(index="source", columns="ord",
                                 values="weight").loc[nq].values, w[None, :])
    tq = piv.pivot(index="source", columns="ord", values="target").loc[nq].values
    IDX = {"quintile": np.vstack([idx_real, gi.loc[tq.ravel()].values.reshape(tq.shape)])}

    er = pd.read_csv(f"{RES}/351_expr_rank.csv")
    assert list(er.gene) == list(universe)
    srt = np.argsort(er["rank"].values)
    posr = np.empty(len(srt), dtype=int)
    posr[srt] = np.arange(len(srt))
    rs = set(idx_real.tolist())
    cand = []
    for g in idx_real:
        p = posr[g]
        lo, hi = max(0, p - KNN), min(len(srt), p + KNN + 1)
        c = [j for j in srt[lo:hi] if j not in rs]
        while len(c) < KNN and (lo > 0 or hi < len(srt)):
            lo, hi = max(0, lo - KNN), min(len(srt), hi + KNN)
            c = [j for j in srt[lo:hi] if j not in rs]
        cand.append(np.array(c[:KNN]))
    rng = np.random.default_rng(0)
    rows = []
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
        rows.append(row)
    IDX["n50"] = np.vstack([idx_real, np.array(rows)])
    pd.DataFrame({"source": ["REAL"] + nq,
                  "targets": [";".join(universe[r]) for r in IDX["n50"]]}).to_csv(
        f"{RES}/352_null_sets_n50.csv", index=False)
    out["n50_sets"] = {"file": "results/352_null_sets_n50.csv",
                       "sha_note": "由 351_expr_rank.csv ＋ 種子 0 決定，與 351 同一程序"}
    log("集合索引:", {k: v.shape for k, v in IDX.items()})

    # ---------------- R1（已在 351 看過，照報） ----------------
    LFC, STAT = {}, {}
    out["R1_seen_in_351"] = {}
    for pk in ("A", "B"):
        kt, kn = "%s_T" % pk, "%s_N" % pk
        LFC[pk] = lfc_vec(C[kt], C[kn], L[kt], L[kn])
        out["R1_seen_in_351"][pk] = {}
        STAT[pk] = {}
        for a in IDX:
            e1 = stat_E1(LFC[pk], IDX[a], w)
            e2 = stat_E2(C[kt], C[kn], IDX[a], L[kt], L[kn])
            STAT[pk][a] = e1
            out["R1_seen_in_351"][pk][a] = {
                "E1_real": float(e1[0]), "E1_null_sd": float(e1[1:].std(ddof=1)),
                "E1_percentile": pct_in_null(e1[0], e1[1:]),
                "E2_percentile": pct_in_null(e2[0], e2[1:])}
        log("R1 %s:" % pk, out["R1_seen_in_351"][pk])

    # ---------------- 檢定力：植進全部 1000 組 ----------------
    # 用 R3 的定理加速：植入只改 43 個基因的 lfc 與一個全域常數，
    # 而全域常數對所有集合相同 → 在百分位裡抵銷。
    # 下面對 20 組用暴力法驗證這個加速是精確的。
    # **不能用「只改 43 個基因 ＋ 一個全域常數」的加速**：虛無集之間會共用基因，
    # 所以植入第 i 組的基因也會動到含有同一基因的其他集合。
    # 加速版與暴力法實測差到 0.6 個百分位點（見 power.fast_path_bias）。以下用暴力法。
    out["power"] = {"requirement": "δ=%g、門檻 <1 的偵測率 ≥ %.2f" % (DELTA_MAIN, POWER_MIN),
                    "method": "逐一植入全部 1000 組虛無（暴力法：整個世界重算），"
                              "算它在其餘 999 組裡的百分位；其餘各組沒有被植入，"
                              "但會透過共用基因受到影響，這是物理上正確的模擬"}
    ov = np.zeros(N_NULL)
    for i in range(N_NULL):
        si = set(IDX["quintile"][i + 1].tolist())
        ov[i] = sum(1 for j in range(N_NULL)
                    if j != i and si & set(IDX["quintile"][j + 1].tolist()))
    out["power"]["gene_sharing"] = {
        "mean_other_sets_sharing_a_gene": float(ov.mean()),
        "median": float(np.median(ov)),
        "note": "共用基因的其他集合數（滿分 999）；這就是加速路徑失準的原因"}
    log("共用基因:", out["power"]["gene_sharing"])
    curve = []
    for pk in ("A", "B"):
        kt, kn = "%s_T" % pk, "%s_N" % pk
        base = STAT[pk]["quintile"][1:]              # 1000 組未植入
        idxq = IDX["quintile"][1:]
        out["power"][pk] = {}
        for d in DELTAS:
            pct = np.empty(N_NULL)
            dl = np.empty(N_NULL)
            for i in range(N_NULL):
                cTp = C[kt].copy()
                cTp[idxq[i]] *= d
                e = stat_E1(lfc_vec(cTp, C[kn], float(cTp.sum()), L[kn]),
                            IDX["quintile"], w)
                pct[i] = 100.0 * float((np.delete(e[1:], i) < e[i + 1]).mean())
                dl[i] = e[i + 1] - base[i]
            r = {"delta": d, "shift_median": float(np.median(dl)),
                 "shift_in_null_sd": float(np.median(dl) / base.std(ddof=1)),
                 "detect_rate_lt1": float((pct < 1).mean()),
                 "detect_rate_lt5": float((pct < 5).mean())}
            out["power"][pk]["delta_%g" % d] = r
            curve.append(dict(patient=pk, **r))
            if d == DELTA_MAIN:
                out["power"][pk]["main"] = r
        ok = [c["delta"] for c in curve
              if c["patient"] == pk and c["detect_rate_lt1"] >= POWER_MIN]
        out["power"][pk]["min_delta_for_power80_lt1"] = (max(ok) if ok else None)
        out["power"][pk]["adequate_at_main"] = bool(
            out["power"][pk]["main"]["detect_rate_lt1"] >= POWER_MIN)
        log("檢定力 %s:" % pk, {k: v for k, v in out["power"][pk].items() if k != "main"},
            "| main:", out["power"][pk]["main"])
    pd.DataFrame(curve).to_csv(f"{RES}/352_power_curve.csv", index=False)

    # 把「加速路徑為什麼不能用」量出來留在輸出裡（本身就是一個發現）
    chk = []
    for pk in ("A", "B"):
        kt, kn = "%s_T" % pk, "%s_N" % pk
        base = STAT[pk]["quintile"][1:]
        pl = np.log2((DELTA_MAIN * C[kt] + K) / (C[kt] + K))
        for i in range(20):
            cTp = C[kt].copy()
            cTp[IDX["quintile"][i + 1]] *= DELTA_MAIN
            e = stat_E1(lfc_vec(cTp, C[kn], float(cTp.sum()), L[kn]), IDX["quintile"], w)
            bf = 100.0 * float((np.delete(e[1:], i) < e[i + 1]).mean())
            fast = 100.0 * float((np.delete(base, i)
                                  < base[i] + (pl[IDX["quintile"][i + 1]] * w).mean()).mean())
            chk.append(abs(bf - fast))
    out["power"]["fast_path_bias"] = {
        "n_checked": len(chk), "max_abs_diff_percentile": float(max(chk)),
        "mean_abs_diff_percentile": float(np.mean(chk)),
        "why": "虛無集之間共用基因，所以植入會動到其他集合；主結果用暴力法，"
               "這一欄只是把偏差記下來"}
    log("加速路徑偏差（僅記錄）:", out["power"]["fast_path_bias"])
    dump(out, "power")

    # ---------------- G2' 假對比校準 ----------------
    out["G2p_fake_contrast"] = {
        "requirement": "真集百分位 < 5 的比例落在 [%g, %g]" % CAL_BAND,
        "scope": "深度不對稱與集合自身相關結構造成的校準偏差；不測細胞狀態差異"}
    rngf = np.random.default_rng(1)
    for pk in ("A", "B"):
        kt, kn = "%s_T" % pk, "%s_N" % pk
        dT = np.asarray(MAT[kt].sum(axis=1)).ravel().astype(float)
        dN = np.asarray(MAT[kn].sum(axis=1)).ravel().astype(float)
        pool = [np.argsort(np.abs(np.log(dT + 1) - np.log(x + 1)))[:20] for x in dN]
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
            cC = MTC[kt].dot(wv)
            cF = C[kt] - cC
            lf = lfc_vec(cF, cC, float(cF.sum()), float(cC.sum()))
            for a in IDX:
                e = stat_E1(lf, IDX[a], w)
                res[a].append(pct_in_null(e[0], e[1:]))
        d = {}
        for a in IDX:
            v = np.array(res[a])
            sv = np.sort(v) / 100.0
            n = len(v)
            cp, cf = calibration_pass(v)
            d[a] = {"frac_lt_5": cf, "frac_lt_1": float((v < 1).mean()),
                    "frac_gt_95": float((v > 95).mean()),
                    "ks_vs_uniform": float(np.max(np.abs(sv - (np.arange(1, n + 1) - .5) / n))),
                    "median_percentile": float(np.median(v)), "pass": cp}
            log("G2' %s %s:" % (pk, a), d[a])
        out["G2p_fake_contrast"][pk] = d
    out["G2p_fake_contrast"]["pass_n50"] = all(
        out["G2p_fake_contrast"][p]["n50"]["pass"] for p in ("A", "B"))
    out["G2p_fake_contrast"]["pass_quintile"] = all(
        out["G2p_fake_contrast"][p]["quintile"]["pass"] for p in ("A", "B"))
    out["G2p_fake_contrast"]["pass"] = out["G2p_fake_contrast"]["pass_n50"]
    dump(out, "G2p")
    if not out["G2p_fake_contrast"]["pass_n50"]:
        void(out, "VOID_null_is_not_null", "近鄰臂在沒有真效應時百分位就不均勻")

    # ---------------- R2 bootstrap ----------------
    out["R2_bootstrap"] = {"n_boot": args.n_boot}
    rngb = np.random.default_rng(2)
    for pk in ("A", "B"):
        kt, kn = "%s_T" % pk, "%s_N" % pk
        nT, nN = MAT[kt].shape[0], MAT[kn].shape[0]
        acc = {a: {"s": [], "p": []} for a in IDX}
        for _ in range(args.n_boot):
            wT = np.bincount(rngb.integers(0, nT, nT), minlength=nT).astype(float)
            wN = np.bincount(rngb.integers(0, nN, nN), minlength=nN).astype(float)
            cT, cN = MTC[kt].dot(wT), MTC[kn].dot(wN)
            lf = lfc_vec(cT, cN, float(cT.sum()), float(cN.sum()))
            for a in IDX:
                e = stat_E1(lf, IDX[a], w)
                acc[a]["s"].append(float(e[0]))
                acc[a]["p"].append(pct_in_null(e[0], e[1:]))
        dd = {}
        for a in IDX:
            s, p = np.array(acc[a]["s"]), np.array(acc[a]["p"])
            dd[a] = {"stat_ci95": [float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))],
                     "pct_ci95": [float(np.percentile(p, 2.5)), float(np.percentile(p, 97.5))],
                     "frac_pct_lt_5": float((p < 5).mean()),
                     "frac_pct_lt_1": float((p < 1).mean())}
            log("R2 %s %s:" % (pk, a), dd[a])
        out["R2_bootstrap"][pk] = dd
    dump(out, "R2")

    # ---------------- 敏感度與退化 ----------------
    keepg = np.ones(len(universe), dtype=bool)
    for k in C:
        keepg &= C[k] >= FLOOR
    S = {"S2_count_floor": {"floor": FLOOR, "n_genes_pass": int(keepg.sum())},
         "S3_old_pseudocount": {"p": 1e-6}, "S4_unweighted": {},
         "S5_drop_most_extreme": {}}
    for pk in ("A", "B"):
        kt, kn = "%s_T" % pk, "%s_N" % pk
        lf = LFC[pk]
        s2 = {}
        for a in IDX:
            m = keepg[IDX[a]]
            nk = m.sum(axis=1)
            v = np.where(m, lf[IDX[a]] * w[None, :], 0.0).sum(axis=1) / np.maximum(nk, 1)
            v = np.where(nk > 0, v, np.nan)
            ok = ~np.isnan(v[1:])
            s2[a] = {"real_n_kept": int(nk[0]), "null_n_kept_median": float(np.median(nk[1:])),
                     "percentile": (pct_in_null(v[0], v[1:][ok])
                                    if (ok.sum() and nk[0]) else None)}
        S["S2_count_floor"][pk] = s2
        lf3 = np.log2((C[kt] / L[kt] + 1e-6) / (C[kn] / L[kn] + 1e-6))
        e3 = stat_E1(lf3, IDX["quintile"], w)
        S["S3_old_pseudocount"][pk] = {"real": float(e3[0]),
                                       "percentile": pct_in_null(e3[0], e3[1:])}
        S["S4_unweighted"][pk] = {}
        S["S5_drop_most_extreme"][pk] = {}
        for a in IDX:
            e4 = stat_E1(lf, IDX[a], np.ones_like(w))
            S["S4_unweighted"][pk][a] = {"percentile": pct_in_null(e4[0], e4[1:])}
            # S5：每個集合各自去掉自己最極端（最負）的一個成員
            V = lf[IDX[a]] * w[None, :]
            V5 = (V.sum(axis=1) - V.min(axis=1)) / (V.shape[1] - 1)
            S["S5_drop_most_extreme"][pk][a] = {
                "real": float(V5[0]), "percentile": pct_in_null(V5[0], V5[1:]),
                "dropped_gene_real": real[int(np.argmin(V[0]))]}
        log("S %s:" % pk, {k: S[k][pk] for k in S if pk in S[k]})
    out["S"] = S
    out["degeneracy"] = {
        "real_zero_counts": {k: int((C[k][idx_real] == 0).sum()) for k in C},
        "null_zero_counts_median": {k: float(np.median((C[k][IDX["quintile"][1:]] == 0)
                                                       .sum(axis=1))) for k in C},
        "real_le2_counts_A_N": int((C["A_N"][idx_real] <= 2).sum())}
    for pk in ("A", "B"):
        kn = "%s_N" % pk
        v = LFC[pk][idx_real] * w
        z = C[kn][idx_real] == 0
        out["degeneracy"]["%s_split" % pk] = {
            "E1": float(v.mean()), "from_zero_denominator": float(v[z].sum() / len(v)),
            "from_nonzero": float(v[~z].sum() / len(v)), "n_zero": int(z.sum())}
    log("退化:", out["degeneracy"])

    # ---------------- R4 NB GLM ----------------
    import statsmodels.api as sm
    y = np.vstack([C["A_T"][idx_real], C["A_N"][idx_real],
                   C["B_T"][idx_real], C["B_N"][idx_real]])
    off = np.log([L["A_T"], L["A_N"], L["B_T"], L["B_N"]])
    X = sm.add_constant(np.c_[[1, 0, 1, 0], [0, 0, 1, 1]].astype(float))
    mu = []
    for j in range(y.shape[1]):
        try:
            mu.append(sm.GLM(y[:, j], X, family=sm.families.Poisson(), offset=off).fit().mu)
        except Exception:
            mu.append(np.full(4, np.nan))
    mu = np.array(mu).T
    alpha = float(max(np.nanmean((y - mu) ** 2 - mu) / np.nanmean(mu ** 2), 1e-8))
    coef, se = [], []
    for j in range(y.shape[1]):
        try:
            r = sm.GLM(y[:, j], X, family=sm.families.NegativeBinomial(alpha=alpha),
                       offset=off).fit()
            coef.append(float(r.params[1])); se.append(float(r.bse[1]))
        except Exception:
            coef.append(np.nan); se.append(np.nan)
    coef = np.array(coef)
    out["R4_nb_glm"] = {"alpha": alpha, "residual_df": 1,
                        "alpha_estimator": "動差法 mean((y-μ)²-μ)/mean(μ²)，μ 取 Poisson 擬合值",
                        "coef_median": float(np.nanmedian(coef)),
                        "coef_iqr": [float(np.nanpercentile(coef, 25)),
                                     float(np.nanpercentile(coef, 75))],
                        "n_negative": int(np.nansum(coef < 0)), "n_genes": int(len(coef)),
                        "caveat": "殘差自由度 1，不是主要證據"}
    log("R4:", out["R4_nb_glm"])

    pg = pd.DataFrame({"gene": real, "weight": w,
                       "stratum": pt.loc[real, "stratum"].values,
                       "mean_expr": pt.loc[real, "mean_expr"].values,
                       "nb_coef": coef, "nb_se": se})
    for pk in ("A", "B"):
        pg["lfc_%s" % pk] = LFC[pk][idx_real]
    for k in C:
        pg["count_%s" % k] = C[k][idx_real]
    pg.to_csv(f"{RES}/352_per_gene.csv", index=False)
    cls = {}
    for pk in ("A", "B"):
        s = pg.set_index("gene")["lfc_%s" % pk]
        cls[pk] = {"class_I_median": float(s.loc[[g for g in CLASS_I if g in s.index]].median()),
                   "class_II_median": float(s.loc[[g for g in CLASS_II if g in s.index]].median()),
                   "all_median": float(s.median())}
    out["class_split"] = cls
    log("class split:", cls)

    # ---------------- V3 / V7 ----------------
    v3 = {}
    for pk in ("A", "B"):
        v3[pk] = {}
        for a in IDX:
            s = _gv.shape(STAT[pk][a][1:])
            v3[pk][a] = {k: s[k] for k in ("n", "sd", "gap", "main_sd", "main_n", "ratio",
                                           "crit", "suspected_multimodal", "note") if k in s}
    out["V3_null_shape"] = v3
    log("V3:", json.dumps(v3, ensure_ascii=False, default=_p._jd))
    v7 = {}
    for pk in ("A", "B"):
        eff = abs(out["R1_seen_in_351"][pk]["quintile"]["E1_real"])
        det = abs(out["power"][pk]["main"]["shift_median"])
        v7[pk] = {"effect": eff, "known_detectable": det, "ratio": eff / det if det else None,
                  "pass": bool(det > 0 and 0.10 <= eff / det <= 5)}
    v7["pass"] = all(v7[p]["pass"] for p in ("A", "B"))
    out["V7_scale_contrast"] = v7

    # ---------------- 判定（計數層這一臂） ----------------
    pq = {p: out["R1_seen_in_351"][p]["quintile"]["E1_percentile"] for p in ("A", "B")}
    pn = {p: out["R1_seen_in_351"][p]["n50"]["E1_percentile"] for p in ("A", "B")}
    powok = {p: out["power"][p]["adequate_at_main"] for p in ("A", "B")}
    calq = out["G2p_fake_contrast"]["pass_quintile"]
    multim = any(v3[p][a].get("suspected_multimodal") for p in ("A", "B") for a in IDX)
    # P4 的事先分流：五分位臂校準過 → 兩條臂都要 < 1；
    # 五分位臂校準不過 → 該臂不可用，只採近鄰臂。
    hit = {p: (pn[p] < 1 and pq[p] < 1) if calq else (pn[p] < 1) for p in ("A", "B")}
    if multim:
        v = "INCONCLUSIVE"
    elif all(hit.values()):
        v = ("CONFIRMED_AT_COUNT_LEVEL" if calq else "CONFIRMED_FINE_MATCH_ONLY")
    elif any(hit.values()):
        v = ("ONE_PATIENT_ONLY" if all(powok[p] for p in ("A", "B") if not hit[p])
             else "ONE_PATIENT_ONLY_OTHER_UNDERPOWERED")
    elif all(powok.values()):
        v = "NOT_CONFIRMED_AT_COUNT_LEVEL"
    else:
        v = "NO_POWER_AT_COUNT_LEVEL"
    out["verdict"] = v
    out["verdict_inputs"] = {"percentile_quintile": pq, "percentile_n50": pn,
                             "power_adequate": powok, "calibration_quintile_ok": calq,
                             "calibration_n50_ok": out["G2p_fake_contrast"]["pass_n50"],
                             "null_multimodal": multim}
    out["selftest"] = {k: out[k]["pass"] for k in
                       ("G1a_reproduce_depth", "G1b_real_set", "G1c_null_set_identity",
                        "G2p_fake_contrast", "V7_scale_contrast")}
    out["selftest"]["power_bruteforce"] = True   # 主結果用暴力法，無加速假設
    dump(out, "final")
    log("DONE 判定:", v, "| selftest:", out["selftest"])


if __name__ == "__main__":
    main()
