#!/usr/bin/env python
"""步驟 346：同一個細胞核裡，染色質站在 naive 還是記憶那一邊？跟 RNA 一致嗎？

預先註冊：results/346_PREREGISTRATION.md（commit 094766e，先於任何運算）。

RNA 與 ATAC 用同一個構造：NBC vs ncsMBC 的差異特徵 → 分數 S → 以兩個參考校準成 t（0 像 NBC、1 像 ncsMBC）。
閘門：H1 保留捐贈者（不過該層作廢、不讀腫瘤）、H2 活化混淆、H3 平台轉移、H3b 小群尺、H4 留一染色體。
用法：env/tonsilmcl/bin/python -I scripts/346_modality_position.py
輸出：results/346_modality_position.json
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "24"

import json

import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PROC = f"{BASE}/data/processed"
RES = f"{BASE}/results"
NAIVE, MEM = "NBC", "ncsMBC"
K = {"atac": 2000, "rna": 200}
H1_MEAN, H1_MIN = 0.6, 0.4
H2_MAX = 0.5
H3_MIN = 0.5
LO, HI = 0.3, 0.7
NBOOT = 1000
IV = ["NBC", "NBC early activation", "NBC IFN-activated", "NBC CD229+", "Proliferative NBC",
      "Early GC-commited NBC", "GC-commited NBC", "preGC"]
MEMS = ["ncsMBC", "csMBC", "ncsMBC FCRL4/5+", "csMBC FCRL4/5+", "MBC FCRL5+", "Early MBC",
        "Precursor MBCs", "Reactivated proliferative MBCs"]
R5_STATES = ["NBC early activation", "GC-commited NBC", "Early GC-commited NBC", "csMBC"]
IG_PREFIX = ("IGHV", "IGKV", "IGLV", "IGHJ", "IGKJ", "IGLJ", "IGLC", "IGKC", "IGHA", "IGHG", "IGHM",
             "IGHD", "IGHE", "TRAV", "TRBV", "TRGV", "TRDV", "TRAC", "TRBC")


def log(*a):
    print("[346]", *a, flush=True)


# ------------------------------------------------------------------ 純函式（gatetest 也用）
def logcpm(v):
    v = np.asarray(v, dtype=np.float64).ravel()
    return np.log2(v / max(v.sum(), 1e-12) * 1e6 + 1)


def cpm(v):
    v = np.asarray(v, dtype=np.float64).ravel()
    return v / max(v.sum(), 1e-12) * 1e6


def select_features(pb_naive, pb_mem, k, allowed):
    """pb_*：list（每位訓練捐贈者一個計數向量）。回傳 (up_idx, dn_idx)。"""
    Ln = np.vstack([logcpm(v) for v in pb_naive])
    Lm = np.vstack([logcpm(v) for v in pb_mem])
    d = Lm - Ln
    fc = d.mean(0)
    same = (d > 0).all(0) | (d < 0).all(0)
    expr = (np.vstack([cpm(v) for v in pb_naive]).mean(0) >= 1) | (np.vstack([cpm(v) for v in pb_mem]).mean(0) >= 1)
    ok = same & expr & allowed
    cand = np.flatnonzero(ok)
    order = cand[np.argsort(fc[cand])]
    up = order[::-1][:k]
    up = up[fc[up] > 0]
    dn = order[:k]
    dn = dn[fc[dn] < 0]
    return up, dn


def score(v, up, dn, part="both"):
    L = logcpm(v)
    if part == "up":
        return L[up].mean()
    if part == "dn":
        return -L[dn].mean()
    return L[up].mean() - L[dn].mean()


def t_of(v, ref_n, ref_m, up, dn, part="both"):
    a, b = score(ref_n, up, dn, part), score(ref_m, up, dn, part)
    den = b - a
    if den <= 0:
        return np.nan
    return (score(v, up, dn, part) - a) / den


def h1(gaps):
    gaps = np.asarray(gaps, dtype=float)
    ok = np.isfinite(gaps).all() and gaps.mean() >= H1_MEAN and gaps.min() >= H1_MIN
    return {"pass": bool(ok), "mean_gap": float(np.nanmean(gaps)), "min_gap": float(np.nanmin(gaps)),
            "per_fold": [float(x) for x in gaps]}


def h2(t_act):
    m = float(np.nanmean(t_act))
    return {"pass": bool(m < H2_MAX), "mean_t_NBC_early_activation": m}


def h3(t_inmem):
    return {"pass": bool(t_inmem >= H3_MIN), "t_insample_memory": float(t_inmem)}


def category(t):
    if not np.isfinite(t):
        return "無法判定"
    return "記憶側" if t >= HI else ("naive 側" if t <= LO else "中間")


def h4(t_loco):
    cats = {category(t) for t in t_loco}
    return {"pass": len(cats) == 1, "categories": sorted(cats),
            "min": float(np.nanmin(t_loco)), "max": float(np.nanmax(t_loco))}


def boot_t(Xf, tot, up_pos, dn_pos, ref_n_f, ref_m_f, ref_tot_n, ref_tot_m, rng, nboot=NBOOT):
    """Xf：cells × (up+dn 特徵) 計數；tot：每顆細胞的總計數（CPM 分母）。重抽樣細胞。"""
    n = Xf.shape[0]
    out = []

    def sc_(vf, total):
        L = np.log2(vf / total * 1e6 + 1)
        return L[up_pos].mean() - L[dn_pos].mean()

    a, b = sc_(ref_n_f, ref_tot_n), sc_(ref_m_f, ref_tot_m)
    for _ in range(nboot):
        w = np.bincount(rng.integers(0, n, n), minlength=n).astype(np.float64)
        vf = np.asarray(Xf.T @ w).ravel()
        out.append((sc_(vf, float(w @ tot)) - a) / (b - a))
    return np.percentile(out, [2.5, 97.5]).tolist()


# ------------------------------------------------------------------ 主流程
def main():
    import anndata as ad
    from sklearn.mixture import GaussianMixture
    out = {"step": 346, "prereg": "results/346_PREREGISTRATION.md"}
    rng = np.random.default_rng(0)

    R = ad.read_h5ad(f"{PROC}/ref_normalB_multiome.h5ad")
    A = ad.read_h5ad(f"{PROC}/tonsil_multiome_atac_B.h5ad")
    assert (R.obs_names == A.obs_names).all()
    st = R.obs.annotation.astype(str).values
    dn_ = R.obs.donor_id.astype(str).values
    donors = sorted(set(dn_))
    Xa = A.X.tocsr().astype(np.float64)
    Xr = R.X.tocsr().astype(np.float64)
    Xr = sp.diags(1e4 / np.maximum(np.asarray(Xr.sum(1)).ravel(), 1)) @ Xr  # 每細胞 CP10K，與腫瘤側一致
    genes = np.array(R.var_names)
    allowed = {
        "atac": ~A.var.chrom.astype(str).isin(["chrX", "chrY", "chrM"]).values,
        "rna": np.array([not (g.upper().startswith(IG_PREFIX) or g.startswith("MT-") or g.startswith("RPL")
                              or g.startswith("RPS") or g in ("CCND1", "SOX11")) for g in genes]),
    }
    chrom_peak = A.var.chrom.astype(str).values
    X = {"atac": Xa, "rna": Xr}

    def pb(layer, mask):
        return np.asarray(X[layer][np.flatnonzero(mask)].sum(0)).ravel()

    # ---------------- H1／H2／R5：保留捐贈者
    folds = {"atac": [], "rna": []}
    for layer in ("atac", "rna"):
        gaps, tact, r5 = [], [], {s: [] for s in R5_STATES}
        for d in donors:
            tr = [x for x in donors if x != d]
            up, dn = select_features([pb(layer, (dn_ == x) & (st == NAIVE)) for x in tr],
                                     [pb(layer, (dn_ == x) & (st == MEM)) for x in tr], K[layer], allowed[layer])
            trm = np.isin(dn_, tr)
            rn, rm = pb(layer, trm & (st == NAIVE)), pb(layer, trm & (st == MEM))
            hn = t_of(pb(layer, (dn_ == d) & (st == NAIVE)), rn, rm, up, dn)
            hm = t_of(pb(layer, (dn_ == d) & (st == MEM)), rn, rm, up, dn)
            gaps.append(hm - hn)
            for s in R5_STATES:
                msk = (dn_ == d) & (st == s)
                r5[s].append(t_of(pb(layer, msk), rn, rm, up, dn) if msk.sum() >= 20 else np.nan)
            tact.append(r5["NBC early activation"][-1])
            folds[layer].append({"donor": d, "t_NBC": float(hn), "t_ncsMBC": float(hm), "n_up": int(len(up)),
                                 "n_dn": int(len(dn)), **{f"t_{s}": float(r5[s][-1]) for s in R5_STATES}})
        out[f"H1_{layer}"] = h1(gaps)
        out[f"R5_{layer}"] = {s: float(np.nanmean(v)) for s, v in r5.items()}
        if layer == "atac":
            out["H2"] = h2(tact)
        log(layer, "H1", out[f"H1_{layer}"], "R5", out[f"R5_{layer}"])
    out["heldout_folds"] = folds

    # ---------------- 腫瘤與檢體內非腫瘤
    T = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad")
    o15 = pd.read_csv(f"{RES}/15_mcl_obs.csv", index_col=0)
    T.obs["is_tumor"] = T.obs.is_tumor.astype(str) == "True"
    T.obs["rna_label"] = o15.matched_normal_state.reindex(T.obs_names).astype(str).values
    # C1／C2（與步驟 110／345 相同的 GMM）
    T.obs["major"] = "N"
    for d in ("M102", "M413"):
        m = (T.obs.donor_id == d).values & T.obs.is_tumor.values
        x = T.obs.loc[m, "chrY_score"].to_numpy().reshape(-1, 1)
        g2 = GaussianMixture(2, random_state=0).fit(x)
        lo = int(np.argmin(g2.means_.ravel()))
        T.obs.loc[m, "major"] = np.where(g2.predict(x) == lo, "C2_chrYloss", "C1_chrYkept")
    Tx = T.X.tocsr().astype(np.float64)
    Tx.data = np.expm1(Tx.data)                          # 還原 CP10K
    gi = pd.Index(T.var_names).get_indexer(genes)        # 對到參考的基因順序
    mats, cells = [], []
    for d in ("M102", "M413"):
        mats.append(sp.load_npz(f"{PROC}/mcl_atac_atlaspeaks_{d}.npz"))
        cells += pd.read_csv(f"{PROC}/mcl_atac_atlaspeaks_{d}_cells.csv", header=None)[0].tolist()
    Ma = sp.vstack(mats).tocsr().astype(np.float64)
    ci = pd.Index(cells)
    keep = ci.isin(T.obs_names)
    Ma, ci = Ma[np.flatnonzero(keep)], ci[keep]
    obs = T.obs.loc[ci]
    Tr = Tx[pd.Index(T.obs_names).get_indexer(ci)]

    def to_ref_genes(M):
        """把腫瘤 RNA 的欄位對到參考基因順序（缺的基因填 0）。"""
        ok = gi >= 0
        Mk = M[:, gi[ok]]
        P = sp.csr_matrix((np.ones(ok.sum()), (np.arange(ok.sum()), np.flatnonzero(ok))), shape=(ok.sum(), len(genes)))
        return (Mk @ P).tocsr()

    Trg = to_ref_genes(Tr)
    Q = {"atac": Ma, "rna": Trg}

    out["tumour"] = {}
    for layer in ("atac", "rna"):
        if not out[f"H1_{layer}"]["pass"]:
            out["tumour"][layer] = "VOID_score_does_not_separate_in_heldout"
            log(layer, "H1 不過 → 該層作廢，不讀腫瘤")
            continue
        up, dn = select_features([pb(layer, (dn_ == x) & (st == NAIVE)) for x in donors],
                                 [pb(layer, (dn_ == x) & (st == MEM)) for x in donors], K[layer], allowed[layer])
        rn, rm = pb(layer, st == NAIVE), pb(layer, st == MEM)
        feat = np.concatenate([up, dn])
        up_pos, dn_pos = np.arange(len(up)), np.arange(len(up), len(feat))
        Ql = Q[layer]
        tot = np.asarray(Ql.sum(1)).ravel()
        res = {"n_up": int(len(up)), "n_dn": int(len(dn))}

        def grp(mask):
            return np.asarray(Ql[np.flatnonzero(mask)].sum(0)).ravel()

        for d in ("M102", "M413"):
            m = (obs.donor_id == d).values & obs.is_tumor.values
            v = grp(m)
            t = t_of(v, rn, rm, up, dn)
            ci95 = boot_t(Ql[np.flatnonzero(m)][:, feat], tot[m], up_pos, dn_pos, rn[feat], rm[feat],
                          rn.sum(), rm.sum(), rng)
            r = {"n_cells": int(m.sum()), "t": float(t), "ci95": ci95, "category": category(t),
                 "t_up_only": float(t_of(v, rn, rm, up, dn, "up")),
                 "t_dn_only": float(t_of(v, rn, rm, up, dn, "dn"))}
            if layer == "atac":   # H4：留一染色體
                loco = {}
                for c in sorted(set(chrom_peak[feat])):
                    u2, d2 = up[chrom_peak[up] != c], dn[chrom_peak[dn] != c]
                    loco[c] = float(t_of(v, rn, rm, u2, d2))
                r["R3_loco"] = loco
                r["H4"] = h4(list(loco.values()))
                if not r["H4"]["pass"]:
                    r["category"] = "受 CNA 影響，不判"
            for mj in ("C1_chrYkept", "C2_chrYloss"):
                mm = m & (obs.major == mj).values
                r[f"R6_{mj}"] = {"n": int(mm.sum()), "t": float(t_of(grp(mm), rn, rm, up, dn))}
            res[d] = r
            log(layer, d, {k: r[k] for k in ("t", "ci95", "category", "t_up_only", "t_dn_only")})
        # R4／H3：檢體內非腫瘤，依 RNA 標籤
        for d in ("M102", "M413"):
            base = (obs.donor_id == d).values & ~obs.is_tumor.values
            for nm, states in (("memory", MEMS), ("naive_side", IV)):
                mm = base & obs.rna_label.isin(states).values
                if mm.sum() == 0:
                    continue
                t = t_of(grp(mm), rn, rm, up, dn)
                ci95 = boot_t(Ql[np.flatnonzero(mm)][:, feat], tot[mm], up_pos, dn_pos, rn[feat], rm[feat],
                              rn.sum(), rm.sum(), rng) if mm.sum() >= 10 else None
                res.setdefault("R4_insample", {})[f"{d}_{nm}"] = {"n": int(mm.sum()), "t": float(t), "ci95": ci95}
        if layer == "atac":
            out["H3"] = h3(res["R4_insample"]["M413_memory"]["t"])
            # H3b：參考 NBC／ncsMBC 各抽 29 顆的 t 分布（小群尺）
            nsmall = res["R4_insample"].get("M413_naive_side", {}).get("n", 29)
            sm = {}
            for s in (NAIVE, MEM):
                idx = np.flatnonzero(st == s)
                ts = [t_of(np.asarray(X[layer][rng.choice(idx, nsmall, replace=False)].sum(0)).ravel(), rn, rm, up, dn)
                      for _ in range(200)]
                sm[s] = {"median": float(np.median(ts)), "p2.5": float(np.percentile(ts, 2.5)),
                         "p97.5": float(np.percentile(ts, 97.5))}
            out["H3b_small_pool_ruler"] = {"n": int(nsmall), **sm}
            log("H3", out["H3"], "H3b", out["H3b_small_pool_ruler"])
        out["tumour"][layer] = res

    # ---------------- 判定
    verdict = {}
    for d in ("M102", "M413"):
        ca = out["tumour"]["atac"][d]["category"] if isinstance(out["tumour"].get("atac"), dict) else "作廢"
        cr = out["tumour"]["rna"][d]["category"] if isinstance(out["tumour"].get("rna"), dict) else "作廢"
        if ca == "記憶側" and not out.get("H2", {}).get("pass", True):
            ca = "記憶或活化 naive 側"
        verdict[d] = {"atac": ca, "rna": cr, "agreement": "一致" if ca == cr else "分歧"}
    out["verdict"] = verdict
    out["patients_agree"] = verdict["M102"] == verdict["M413"]
    out["P1_rna_memory_both"] = all(verdict[d]["rna"] == "記憶側" for d in verdict)
    out["P2_atac_naive_or_middle_both"] = all(verdict[d]["atac"] in ("naive 側", "中間") for d in verdict)
    out["P3_H2_fails"] = not out["H2"]["pass"]
    out["P4_H1_atac_pass"] = out["H1_atac"]["pass"]
    log("判定", verdict)
    json.dump(out, open(f"{RES}/346_modality_position.json", "w", encoding="utf-8"), ensure_ascii=False,
              indent=1, default=float)
    log("DONE")


if __name__ == "__main__":
    main()
