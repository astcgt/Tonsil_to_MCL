#!/usr/bin/env python
"""步驟 346b（**未預先註冊的探索**）：MCL 檢體的細胞，在 t 尺上是否整批偏向記憶？

為什麼有這一步
--------------
步驟 346 跑完後發現：M413 檢體內被 RNA 標成「naive 側」的 29 顆非腫瘤細胞，ATAC 的 t = 0.788，
而參考 NBC 抽 29 顆的 t 中位數只有 0.06（97.5% 上限 0.18）。若 MCL 檢體整批偏向記憶，
腫瘤的 t（0.89–0.97）也會被墊高。本步驟用「同組成、同細胞數的參考細胞」預測檢體內兩組應有的 t，
與實測相減，估計位移。

**本步驟沒有預先註冊**，結果只能用來**削弱**步驟 346 的結論（寫進它的限制），不能用來支持任何新主張。

用法：env/tonsilmcl/bin/python -I scripts/346b_batch_shift.py
輸出：results/346b_batch_shift.json
"""
import importlib.util
import json
import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.dirname(HERE)
spec = importlib.util.spec_from_file_location("m346", os.path.join(HERE, "346_modality_position.py"))
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
NREP = 200


def main():
    R = ad.read_h5ad(f"{B}/data/processed/ref_normalB_multiome.h5ad")
    A = ad.read_h5ad(f"{B}/data/processed/tonsil_multiome_atac_B.h5ad")
    st = R.obs.annotation.astype(str).values
    dn = R.obs.donor_id.astype(str).values
    donors = sorted(set(dn))
    genes = np.array(R.var_names)
    Xr = R.X.tocsr().astype(np.float64)
    Xr = sp.diags(1e4 / np.maximum(np.asarray(Xr.sum(1)).ravel(), 1)) @ Xr
    X = {"atac": A.X.tocsr().astype(np.float64), "rna": Xr}
    allowed = {"atac": ~A.var.chrom.astype(str).isin(["chrX", "chrY", "chrM"]).values,
               "rna": np.array([not (g.upper().startswith(M.IG_PREFIX) or g.startswith(("MT-", "RPL", "RPS"))
                                     or g in ("CCND1", "SOX11")) for g in genes])}
    o = pd.read_csv(f"{B}/results/15_mcl_obs.csv", index_col=0)
    T = ad.read_h5ad(f"{B}/data/processed/mcl_tumor_labeled.h5ad")
    Tx = T.X.tocsr().astype(np.float64)
    Tx.data = np.expm1(Tx.data)
    gi = pd.Index(T.var_names).get_indexer(genes)
    mats, cells = [], []
    for d in ("M102", "M413"):
        mats.append(sp.load_npz(f"{B}/data/processed/mcl_atac_atlaspeaks_{d}.npz"))
        cells += pd.read_csv(f"{B}/data/processed/mcl_atac_atlaspeaks_{d}_cells.csv", header=None)[0].tolist()
    Ma = sp.vstack(mats).tocsr().astype(np.float64)
    ci = pd.Index(cells)
    oc = o.loc[ci]
    rng = np.random.default_rng(0)
    out = {"step": "346b", "preregistered": False,
           "note": "未預先註冊的探索；只能削弱步驟 346 的結論，不能支持新主張"}

    def q_pb(layer, cellnames):
        if layer == "atac":
            return np.asarray(Ma[ci.get_indexer(cellnames)].sum(0)).ravel()
        v = np.asarray(Tx[pd.Index(T.obs_names).get_indexer(cellnames)].sum(0)).ravel()
        z = np.zeros(len(genes))
        ok = gi >= 0
        z[ok] = v[gi[ok]]
        return z

    for layer in ("atac", "rna"):
        pb = lambda m: np.asarray(X[layer][np.flatnonzero(m)].sum(0)).ravel()  # noqa: E731
        up, dw = M.select_features([pb((dn == x) & (st == M.NAIVE)) for x in donors],
                                   [pb((dn == x) & (st == M.MEM)) for x in donors], M.K[layer], allowed[layer])
        rn, rm = pb(st == M.NAIVE), pb(st == M.MEM)
        res = {}
        for nm, states in (("memory", M.MEMS), ("naive_side", M.IV)):
            m = (oc.donor_id == "M413") & (~oc.is_tumor.astype(bool)) & oc.matched_normal_state.isin(states)
            comp = oc.matched_normal_state[m].value_counts()
            obs_t = M.t_of(q_pb(layer, oc.index[m]), rn, rm, up, dw)
            ts = []
            for _ in range(NREP):
                idx = np.concatenate([rng.choice(np.flatnonzero(st == s), c, replace=(st == s).sum() < c)
                                      for s, c in comp.items()])
                msk = np.zeros(len(st), bool)
                msk[idx] = True
                ts.append(M.t_of(pb(msk), rn, rm, up, dw))
            res[nm] = {"n": int(m.sum()), "composition": comp.to_dict(), "observed_t": float(obs_t),
                       "matched_reference_t_median": float(np.median(ts)),
                       "matched_reference_t_p2.5": float(np.percentile(ts, 2.5)),
                       "matched_reference_t_p97.5": float(np.percentile(ts, 97.5)),
                       "shift": float(obs_t - np.median(ts))}
        out[layer] = res
    # 污染檢查：naive 側 29 顆是不是被 CNV 標錯的腫瘤細胞
    m = ((oc.donor_id == "M413") & (~oc.is_tumor.astype(bool)) & oc.matched_normal_state.isin(M.IV)).values
    sub = T.obs.loc[ci[m]]
    t413 = T.obs[T.obs.donor_id == "M413"]
    tum = t413.is_tumor.astype(str) == "True"
    out["contamination_check"] = {
        "naive_side_CCND1_pos": float((sub.CCND1 > 0).mean()),
        "nontumour_all_CCND1_pos": float((t413[~tum].CCND1 > 0).mean()),
        "tumour_CCND1_pos": float((t413[tum].CCND1 > 0).mean()),
        "naive_side_SOX11_pos": float((sub.SOX11 > 0).mean()),
        "tumour_SOX11_pos": float((t413[tum].SOX11 > 0).mean()),
    }
    # 位移修正後的腫瘤位置（只做敏感度，不改 346 的判定）
    d346 = json.load(open(f"{B}/results/346_modality_position.json", encoding="utf-8"))
    out["tumour_t_after_shift"] = {
        layer: {p: {k: float(d346["tumour"][layer][p]["t"] - out[layer][k]["shift"]) for k in ("memory", "naive_side")}
                for p in ("M102", "M413")} for layer in ("atac", "rna")}
    json.dump(out, open(f"{B}/results/346b_batch_shift.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
