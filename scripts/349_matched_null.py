#!/usr/bin/env python
"""步驟 349：抗原呈現的訊號能不能通過「表現量配對虛無」？

預先註冊：results/349_PREREGISTRATION.md（commit ef62da1）
A = M102，B = M413。

用法：env/tonsilmcl/bin/python -I scripts/349_matched_null.py [--n-null 1000]
輸出：results/349_matched_null.json、results/349_null_deltas.csv、results/349_per_target.csv
"""
import argparse
import json
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import decoupler as dc
import scipy.sparse as sp

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
PROC = f"{B}/data/processed"

SET_RFX = ["ANKRA2", "ATP9A", "CIITA", "COL1A1", "COL1A2", "CR2", "CREBBP", "FASLG",
           "HDAC2", "HLA-A", "HLA-B", "HLA-C", "HLA-DMA", "HLA-DMB", "HLA-DOA",
           "HLA-DOB", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQA2", "HLA-DQB1",
           "HLA-DQB2", "HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-E", "HLA-F", "HLA-G",
           "IFNG", "IL4", "IRF1", "IRF2", "MMP9", "PLXNA1", "PSMC5", "RAB4B", "RFX5",
           "S100A4", "SIN3B", "SIRT1", "SLC26A3", "SMARCA4", "STAT1"]
ANCHOR = ["RPL13A", "RPS6", "ACTB", "GAPDH", "TMSB4X"]
HELDOUT = ["EEF1A1", "RPLP0", "PPIA", "HPRT1", "YWHAZ"]
N_STRATA = 5
PLANT = -0.5


def log(*a):
    print("[349]", *a, flush=True)


def dense(M):
    """稀疏或密集都回傳 2 維 ndarray（np.asarray 對稀疏會給 0 維物件陣列）"""
    return M.toarray() if sp.issparse(M) else np.asarray(M)


def per_patient_delta(score, don, tum, nt_rows=None):
    """score: cells x sources DataFrame。回傳 {病人: Series(sources)}"""
    out = {}
    for key, d in (("A", "M102"), ("B", "M413")):
        t = score[(don == d) & tum].mean(axis=0)
        sel = (don == d) & ~tum if nt_rows is None else nt_rows[key]
        n = score[sel].mean(axis=0)
        out[key] = t - n
    return out


def main():
    ap = argparse.ArgumentParser()
    # --net-only：純附加的旗標（步驟 351 修訂 10）。只建虛無集然後結束，
    # 不動預設路徑的任何行為。給 351 驗證「兩步用的是同一組虛無」。
    ap.add_argument("--net-only", default="")
    ap.add_argument("--n-null", type=int, default=1000)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    out = {"step": 349, "prereg": "results/349_PREREGISTRATION.md",
           "n_null": args.n_null, "n_boot": args.n_boot, "plant_shift": PLANT}

    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names).values.astype(bool)
    don = lab.obs.donor_id.reindex(A.obs_names).values.astype(str)
    genes = pd.Index(A.var_names)
    out["n_cells"] = {"A_tum": int(((don == "M102") & tum).sum()),
                      "A_non": int(((don == "M102") & ~tum).sum()),
                      "B_tum": int(((don == "M413") & tum).sum()),
                      "B_non": int(((don == "M413") & ~tum).sum())}
    log("細胞數:", out["n_cells"])

    real = [g for g in SET_RFX if g in genes]
    assert len(real) == len(SET_RFX), "標的集有基因不在矩陣裡：%s" % (set(SET_RFX) - set(genes))

    # ---------- G1：用原 net 重現 19 的 d_RFX5 ----------
    log("G1：用 CollecTRI 原 net 重現 RFX5")
    net0 = dc.op.collectri(organism="human")
    if args.net_only:
        # 跳過 G1 的兩次 ULM（純讀取、無隨機性、不改 A、不用 numpy 全域亂數），
        # 直接往下建虛無集。「dump 出來的虛無集與 349 實際用的同一組」不靠這個論證，
        # 而由 351 比對 NULL0000–0019 的 delta 與 349_null_deltas.csv 實證。
        log("net-only：跳過 G1 的 ULM")
    else:
        Ao = ad.AnnData(X=dense(A.X), obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
        Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                        var=A.var.copy())
        dc.mt.ulm(Ao, net=net0, tmin=5, verbose=False)
        dc.mt.ulm(Ae, net=net0, tmin=5, verbose=False)
        c0 = Ao.obsm["score_ulm"].columns.intersection(Ae.obsm["score_ulm"].columns)
        D0 = Ao.obsm["score_ulm"][c0].values - Ae.obsm["score_ulm"][c0].values
        s0 = pd.DataFrame({k: pd.Series(v, index=c0)
                           for k, v in per_patient_delta(D0, don, tum).items()}, index=c0)
        ref = pd.read_csv(f"{RES}/19_tf_ranking_paired.csv", index_col=0)
        g1 = {}
        for tf in ("RFX5", "RFXAP", "RFXANK", "CIITA"):
            g1[tf] = {"ours_A": float(s0.loc[tf, "A"]), "ref_A": float(ref.loc[tf, "d_M102"]),
                      "ours_B": float(s0.loc[tf, "B"]), "ref_B": float(ref.loc[tf, "d_M413"])}
            g1[tf]["maxdiff"] = max(abs(g1[tf]["ours_A"] - g1[tf]["ref_A"]),
                                    abs(g1[tf]["ours_B"] - g1[tf]["ref_B"]))
        out["G1_reproduce_19"] = {"requirement": "與 19_tf_ranking_paired.csv 相差 < 0.01",
                                  "per_tf": g1,
                                  "pass": all(v["maxdiff"] < 0.01 for v in g1.values())}
        log("G1:", out["G1_reproduce_19"]["pass"],
            {k: round(v["maxdiff"], 5) for k, v in g1.items()})
        if not out["G1_reproduce_19"]["pass"]:
            out["verdict"] = "VOID_cannot_reproduce_19"
            json.dump(out, open(f"{RES}/349_matched_null.json", "w", encoding="utf-8"),
                      ensure_ascii=False, indent=1)
            raise SystemExit("G1 不過 → 作廢")
        del Ao, Ae

    # ---------- 表現量分層（只用 MCL 的 B 細胞） ----------
    Xo = dense(A.X)
    expr = pd.Series(Xo.mean(axis=0), index=genes)
    out["expr_note"] = "平均 lognorm 表現量，只用 MCL 的 %d 顆 B 細胞" % A.n_obs
    rk = expr.rank(method="first")
    strata = pd.qcut(rk, N_STRATA, labels=False)
    wmap = net0[net0.source.isin(["RFX5", "RFXAP", "RFXANK", "CIITA"])].groupby("target").weight.mean()
    rw = [1.0 if wmap.get(g, 1.0) >= 0 else -1.0 for g in real]
    out["real_set"] = {"n": len(real), "n_negative_weight": int(sum(1 for w in rw if w < 0))}

    rng = np.random.default_rng(0)
    pool = {s: [g for g in genes[strata.values == s] if g not in set(real)] for s in range(N_STRATA)}
    n_sets = args.n_null + 20          # 1000 當虛無，另 20 給 G2
    rows = [{"source": "REAL", "target": g, "weight": w} for g, w in zip(real, rw)]
    for i in range(n_sets):
        used = set()
        for g, w in zip(real, rw):
            s = int(strata[g])
            cand = pool[s]
            pick = cand[rng.integers(len(cand))]
            tries = 0
            while pick in used and tries < 50:
                pick = cand[rng.integers(len(cand))]
                tries += 1
            used.add(pick)
            rows.append({"source": "NULL%04d" % i, "target": pick, "weight": w})
    net = pd.DataFrame(rows)
    log("net:", net.shape, "| sources:", net.source.nunique())

    if args.net_only:
        net.to_csv(args.net_only, index=False)
        log("net-only：已寫出", args.net_only, net.shape,
            "| strata 來源 expr n=", len(expr))
        raise SystemExit(0)

    # ---------- 真集與虛無走同一管線 ----------
    log("跑 ULM（observed）")
    Ao = ad.AnnData(X=Xo, obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    dc.mt.ulm(Ao, net=net, tmin=5, verbose=False)
    so = Ao.obsm["score_ulm"]
    log("跑 ULM（expected）")
    Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                    var=A.var.copy())
    dc.mt.ulm(Ae, net=net, tmin=5, verbose=False)
    se = Ae.obsm["score_ulm"]
    cols = so.columns.intersection(se.columns)
    SE_KEEP = se[cols].values.copy()      # G3 要用同一份 expected 分數
    D = pd.DataFrame(so[cols].values - SE_KEEP, index=A.obs_names, columns=cols)
    log("ΔULM:", D.shape)
    del Ao, Ae, so, se

    dd = {k: pd.Series(v, index=cols) for k, v in
          per_patient_delta(D.values, don, tum).items()}
    nulls = [c for c in cols if c.startswith("NULL")]
    use_null = sorted(nulls)[:args.n_null]
    g2_sets = sorted(nulls)[args.n_null:]
    assert "REAL" in cols, "真集被 tmin 濾掉了"

    def pct(val, pool_vals):
        pool_vals = np.asarray(pool_vals)
        return float((pool_vals <= val).sum()) / len(pool_vals) * 100.0

    out["R1_matched_null"] = {}
    for k in ("A", "B"):
        nv = dd[k][use_null].values
        out["R1_matched_null"][k] = {
            "real_delta": float(dd[k]["REAL"]),
            "null_median": float(np.median(nv)), "null_sd": float(np.std(nv, ddof=1)),
            "null_min": float(nv.min()), "null_max": float(nv.max()),
            "percentile": pct(dd[k]["REAL"], nv)}
    log("R1:", json.dumps(out["R1_matched_null"], ensure_ascii=False))

    # ---------- G2：配對隨機集當真集，不得顯著 ----------
    g2 = {}
    for k in ("A", "B"):
        nv = dd[k][use_null].values
        # 判定用：全部虛無的 leave-one-out 校準（預註冊 13:32 修訂）
        loo = []
        for i, c in enumerate(use_null):
            rest = np.delete(nv, i)
            loo.append(float((rest <= nv[i]).sum()) / len(rest) * 100.0)
        loo = np.asarray(loo)
        frac = float(((loo < 5) | (loo > 95)).mean())
        # 僅報告用：原稿那 20 組的點檢查
        ps = [pct(dd[k][c], nv) for c in g2_sets]
        g2[k] = {"loo_frac_outside_5_95": round(frac, 4),
                 "in_band": bool(0.0715 <= frac <= 0.1285),
                 "spot20_n_outside": int(sum(1 for p in ps if p < 5 or p > 95)),
                 "spot20_percentiles": [round(p, 2) for p in ps]}
    out["G2_null_is_null"] = {
        "requirement": "全部虛無的 leave-one-out 落在 5-95 之外的比例須在 [0.0715, 0.1285]",
        "per_patient": g2,
        "pass": all(v["in_band"] for v in g2.values())}
    log("G2:", {k: (v["loo_frac_outside_5_95"], v["in_band"]) for k, v in g2.items()},
        out["G2_null_is_null"]["pass"])

    # ---------- V3：虛無分布的形狀 ----------
    out["V3_null_shape"] = {}
    for k in ("A", "B"):
        nv = np.sort(dd[k][use_null].values)
        gaps = np.diff(nv)
        out["V3_null_shape"][k] = {"max_gap": float(gaps.max()),
                                   "sd": float(np.std(nv, ddof=1)),
                                   "max_gap_over_sd": float(gaps.max() / np.std(nv, ddof=1))}
    log("V3:", out["V3_null_shape"])

    # ---------- R2：bootstrap 非腫瘤那一臂 ----------
    log("R2：bootstrap")
    rng2 = np.random.default_rng(0)
    out["R2_bootstrap"] = {}
    for k, d in (("A", "M102"), ("B", "M413")):
        ti = np.flatnonzero((don == d) & tum)
        ni = np.flatnonzero((don == d) & ~tum)
        tmean = D.values[ti].mean(axis=0)
        nv_pool = D.values[ni]
        nullcols = [cols.get_loc(c) for c in use_null]
        ir = cols.get_loc("REAL")
        bd, bp = [], []
        for _ in range(args.n_boot):
            pick = rng2.integers(0, len(ni), len(ni))
            nm = nv_pool[pick].mean(axis=0)
            dl = tmean - nm
            bd.append(dl[ir])
            bp.append(float((dl[nullcols] <= dl[ir]).sum()) / len(nullcols) * 100.0)
        out["R2_bootstrap"][k] = {
            "n_nontumour": int(len(ni)),
            "delta_ci95": [float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))],
            "percentile_ci95": [float(np.percentile(bp, 2.5)), float(np.percentile(bp, 97.5))]}
    log("R2:", json.dumps(out["R2_bootstrap"], ensure_ascii=False))

    # ---------- G3：植入位移必須抓到 ----------
    log("G3：植入 %.1f 的位移" % PLANT)
    Xp = Xo.copy()
    ji = genes.get_indexer(real)
    Xp[np.ix_(np.flatnonzero(tum), ji)] += PLANT
    Ap = ad.AnnData(X=Xp, obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    dc.mt.ulm(Ap, net=net, tmin=5, verbose=False)
    # 植入版的 observed 減**同一份** expected（expected 沒有被植入，所以位移全落在 observed）
    Dp = pd.DataFrame(Ap.obsm["score_ulm"][cols].values - SE_KEEP, index=A.obs_names, columns=cols)
    ddp = {k: pd.Series(v, index=cols) for k, v in per_patient_delta(Dp.values, don, tum).items()}
    g3 = {}
    for k in ("A", "B"):
        nv = ddp[k][use_null].values
        g3[k] = {"real_delta": float(ddp[k]["REAL"]), "percentile": pct(ddp[k]["REAL"], nv)}
    out["G3_power"] = {"requirement": "植入 %.1f 後兩位病人的百分位都 < 1" % PLANT,
                       "per_patient": g3,
                       "pass": all(v["percentile"] < 1 for v in g3.values())}
    log("G3:", json.dumps(out["G3_power"], ensure_ascii=False))
    del Ap, Xp, Dp

    # ---------- R3：243 的保留參考基因關卡，套到我們自己的兩個對比 ----------
    Rz = dense(A.layers["residual"])
    r3 = {}
    for name, mat in (("atlas_referenced_residual", Rz), ("within_patient", None)):
        sub = {}
        for k, d in (("A", "M102"), ("B", "M413")):
            vals = {}
            for g in ANCHOR + HELDOUT:
                j = genes.get_loc(g)
                if mat is None:
                    v = float(Rz[(don == d) & tum, j].mean() - Rz[(don == d) & ~tum, j].mean())
                else:
                    v = float(mat[(don == d) & tum, j].mean())
                vals[g] = round(v, 4)
            ho = [vals[g] for g in HELDOUT]
            sub[k] = {"values": vals,
                      "heldout_all_same_direction": bool(all(v > 0 for v in ho) or all(v < 0 for v in ho)),
                      "heldout_max_abs": round(max(abs(v) for v in ho), 4),
                      "pass": max(abs(v) for v in ho) < 0.10 and not (
                          all(v > 0 for v in ho) or all(v < 0 for v in ho))}
        r3[name] = sub
    out["R3_heldout_gate_on_our_own_contrast"] = {
        "rule": "保留五基因 |median delta| < 0.10 且不得全部同向（沿用 243）", "per_contrast": r3}
    log("R3:", json.dumps({k: {kk: vv["pass"] for kk, vv in v.items()} for k, v in r3.items()},
                          ensure_ascii=False))

    # ---------- R4：逐標的 z（對表現量配對的對照基因） ----------
    r4 = []
    for g, w in zip(real, rw):
        j = genes.get_loc(g)
        s = int(strata[g])
        ctrl = pool[s]
        ci = genes.get_indexer(ctrl)
        row = {"gene": g, "weight": w, "stratum": s, "mean_expr": round(float(expr[g]), 4)}
        for k, d in (("A", "M102"), ("B", "M413")):
            dv = Rz[(don == d) & tum, j].mean() - Rz[(don == d) & ~tum, j].mean()
            cv = (Rz[np.ix_(np.flatnonzero((don == d) & tum), ci)].mean(axis=0)
                  - Rz[np.ix_(np.flatnonzero((don == d) & ~tum), ci)].mean(axis=0))
            row[f"d_{k}"] = round(float(dv), 4)
            row[f"z_{k}"] = round(float((dv - cv.mean()) / (cv.std(ddof=1) + 1e-12)), 3)
        r4.append(row)
    pd.DataFrame(r4).to_csv(f"{RES}/349_per_target.csv", index=False)
    cls2 = [r for r in r4 if r["gene"].startswith("HLA-D")]
    cls1 = [r for r in r4 if r["gene"] in ("HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G")]
    out["R4_per_target"] = {
        "n": len(r4), "file": "results/349_per_target.csv",
        "class_II_median_z": {k: round(float(np.median([r[f"z_{k}"] for r in cls2])), 3)
                              for k in ("A", "B")},
        "class_I_median_z": {k: round(float(np.median([r[f"z_{k}"] for r in cls1])), 3)
                             for k in ("A", "B")}}
    log("R4:", json.dumps(out["R4_per_target"], ensure_ascii=False))

    # ---------- 判定 ----------
    if not out["G2_null_is_null"]["pass"]:
        v = "VOID_null_is_not_null"
    elif not out["G3_power"]["pass"]:
        v = "VOID_no_power"
    elif any(out["V3_null_shape"][k]["max_gap_over_sd"] > 1.0 for k in ("A", "B")):
        v = "INCONCLUSIVE_multimodal_null"
    else:
        pa = out["R1_matched_null"]["A"]["percentile"]
        pb = out["R1_matched_null"]["B"]["percentile"]
        ca = out["R2_bootstrap"]["A"]["percentile_ci95"][1]
        cb = out["R2_bootstrap"]["B"]["percentile_ci95"][1]
        if pa < 1 and pb < 1 and ca < 5 and cb < 5:
            v = "SURVIVES_matched_null"
        elif (pa < 1) != (pb < 1):
            v = "ONE_PATIENT_ONLY"
        elif pa >= 5 and pb >= 5:
            v = "EXPLAINED_BY_EXPRESSION_MATCHED_NULL"
        else:
            v = "INCONCLUSIVE"
    out["verdict"] = v
    out["predictions"] = {
        "P1_survives_both": {"prediction": "兩位病人百分位都 < 1（信心 0.6）",
                             "pass": v == "SURVIVES_matched_null"},
        "P2_R3_fails": {"prediction": "我們自己的對比也不過保留關卡（信心 0.85）",
                        "observed": {k: {kk: vv["pass"] for kk, vv in val.items()}
                                     for k, val in r3.items()}},
        "P3_classII_more_negative": {
            "prediction": "class II 的 z 比 class I 更負（信心 0.7）",
            "pass": all(out["R4_per_target"]["class_II_median_z"][k]
                        < out["R4_per_target"]["class_I_median_z"][k] for k in ("A", "B"))}}
    out["cannot_claim"] = [
        "不能說「所有 MCL 病人」：只有兩位",
        "R1 只配對集合大小與表現量分層，不是全部混淆（見預註冊 V5）",
        "不能用「兩位同號」當證據（家務基因已否證）",
        "G3 的植入檢定力不是真效應的證據"]

    pd.DataFrame({f"null_delta_{k}": dd[k][use_null].values for k in ("A", "B")},
                 index=use_null).to_csv(f"{RES}/349_null_deltas.csv")
    json.dump(out, open(f"{RES}/349_matched_null.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    log("DONE 判定:", v)


if __name__ == "__main__":
    main()
