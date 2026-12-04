#!/usr/bin/env python
"""步驟 348：把逐細胞殘差按病人拆開 —— 哪些異常兩位病人都有？

預先註冊：results/348_PREREGISTRATION.md（commit 3a745de）
只拆既有的 residual 層，不重算模型、不改任何設定。
A = M102，B = M413。

用法：env/tonsilmcl/bin/python -I scripts/348_residual_by_patient.py
輸出：results/348_residual_by_patient.json、results/348_shared_genes.csv
"""
import json
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
TAU = 0.04867          # 220 的方法 A 雜訊底（既有數字）
FMIN = 0.05            # 正向的陽性細胞比例下限
GAP = 0.10             # G2 要求 rho_TT >= rho_TN + GAP
AXIS = ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GPX4", "AIFM2", "SCLY",
        "NAMPT", "MAFG", "MAFF", "MAFK", "NFE2L2", "BACH1", "FOS", "FOSL1",
        "FOSL2", "JUN", "JUNB", "JUND", "HMOX1"]
P3 = ["CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1"]


def log(*a):
    print("[348]", *a, flush=True)


def dense_mean(M, rows):
    sub = M[rows]
    return np.asarray(sub.mean(axis=0)).ravel() if sp.issparse(sub) else sub.mean(axis=0)


def main():
    out = {"step": 348, "prereg": "results/348_PREREGISTRATION.md",
           "tau": TAU, "f_min": FMIN, "g2_gap": GAP}

    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{B}/data/processed/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{B}/data/processed/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names)
    don = lab.obs.donor_id.reindex(A.obs_names)
    genes = np.asarray(A.var_names)
    R, E = A.layers["residual"], A.layers["expected"]

    masks = {"A": (don == "M102").values, "B": (don == "M413").values}
    tm = tum.values.astype(bool)
    rows = {k: np.flatnonzero(m & tm) for k, m in masks.items()}
    rows_nonB = np.flatnonzero(masks["B"] & ~tm)
    out["n_cells"] = {"A_tumour": len(rows["A"]), "B_tumour": len(rows["B"]),
                      "B_nontumour": int(len(rows_nonB)),
                      "pooled_tumour": int(tm.sum())}
    log("細胞數:", out["n_cells"])

    r = {k: dense_mean(R, v) for k, v in rows.items()}
    e = {k: dense_mean(E, v) for k, v in rows.items()}
    n_B = dense_mean(R, rows_nonB)
    r_pooled = dense_mean(R, np.flatnonzero(tm))

    # ---------- G1 可重現性 ----------
    j = int(np.flatnonzero(genes == "SLC7A11")[0])
    g1v = float(r_pooled[j])
    out["G1_reproduction"] = {
        "requirement": "合併腫瘤 SLC7A11 mean_residual 落在 0.2053 +/- 0.001，n = 19975 (A 10001, B 9974)",
        "value": g1v, "n_ok": out["n_cells"]["pooled_tumour"] == 19975
        and len(rows["A"]) == 10001 and len(rows["B"]) == 9974,
        "pass": abs(g1v - 0.2053) <= 0.001 and out["n_cells"]["pooled_tumour"] == 19975}
    log("G1:", out["G1_reproduction"])
    if not out["G1_reproduction"]["pass"]:
        out["verdict"] = "VOID_wrong_cells_or_layer"
        json.dump(out, open(f"{RES}/348_residual_by_patient.json", "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1)
        raise SystemExit("G1 不過 → 作廢")

    # ---------- 陽性率（原始 UMI） ----------
    log("讀 mcl_gex_raw.h5ad 算陽性率")
    raw = ad.read_h5ad(f"{B}/data/processed/mcl_gex_raw.h5ad")
    gi = pd.Index(raw.var_names).get_indexer(genes)
    assert (gi >= 0).all(), "有基因在 raw 裡找不到"
    ri = pd.Index(raw.obs_names).get_indexer(A.obs_names)
    assert (ri >= 0).all()
    Xr = raw.X.tocsr()
    f = {}
    for k, v in rows.items():
        sub = Xr[ri[v]][:, gi]
        f[k] = np.asarray((sub > 0).sum(axis=0)).ravel() / len(v)
    del Xr, raw

    # ---------- 守門有可能失敗嗎（合成資料） ----------
    rng = np.random.default_rng(0)
    fake_rB = rng.normal(0.0, float(np.std(r["B"])), size=r["B"].shape)
    n_fake = int((((r["A"] > TAU) & (fake_rB > TAU)) & (f["A"] >= FMIN) & (f["B"] >= FMIN)).sum())
    rho_tt_r = float(spearmanr(r["A"], r["B"]).statistic)
    rho_tn_r = float(spearmanr(r["A"], n_B).statistic)
    rho_tn_copy = float(spearmanr(r["A"], r["A"]).statistic)
    st = {"R1_with_B_noise": n_fake, "R1_noise_near_zero": n_fake < 50,
          "G2_when_TN_equals_TT": {"rho_TT": rho_tt_r, "rho_TN": rho_tn_copy,
                                   "would_pass": rho_tt_r >= rho_tn_copy + GAP},
          "pass": n_fake < 50 and not (rho_tt_r >= rho_tn_copy + GAP)}
    out["selftest"] = st
    log("自我檢定:", st)
    if not st["pass"]:
        out["verdict"] = "VOID_gate_cannot_fail"
        json.dump(out, open(f"{RES}/348_residual_by_patient.json", "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1)
        raise SystemExit("守門無法失敗 → 作廢")

    # ---------- G2 一致度對照 ----------
    # G2b（V5 的檢討要求）：把 B 的腫瘤抽成 790 顆，配對細胞數重算 rho_TT。
    # 只作為同時報告的敏感度，不改 G2 的判定。
    rng2 = np.random.default_rng(0)
    sub_rho = []
    for _ in range(20):
        pick = rng2.choice(rows["B"], size=len(rows_nonB), replace=False)
        sub_rho.append(float(spearmanr(r["A"], dense_mean(R, pick)).statistic))
    rho_tt_matched = float(np.median(sub_rho))

    out["G2_concordance_control"] = {
        "requirement": "rho_TT >= rho_TN + 0.10",
        "rho_TT_Atum_vs_Btum": rho_tt_r, "rho_TN_Atum_vs_Bnontum": rho_tn_r,
        "margin": rho_tt_r - rho_tn_r, "pass": rho_tt_r >= rho_tn_r + GAP}
    out["G2b_matched_n_sensitivity"] = {
        "note": "B 的腫瘤隨機抽 790 顆（種子 0，20 次）重算 rho_TT；只報告，不改判定",
        "n_per_draw": int(len(rows_nonB)), "rho_TT_matched_median": rho_tt_matched,
        "margin_matched": rho_tt_matched - rho_tn_r,
        "would_pass": rho_tt_matched >= rho_tn_r + GAP}
    log("G2:", out["G2_concordance_control"])
    log("G2b:", out["G2b_matched_n_sensitivity"])
    powered = out["G2_concordance_control"]["pass"]

    # ---------- R1 / R2 / R3 / R4 ----------
    up = (r["A"] > TAU) & (r["B"] > TAU) & (f["A"] >= FMIN) & (f["B"] >= FMIN)
    dn = (r["A"] < -TAU) & (r["B"] < -TAU) & (e["A"] > TAU) & (e["B"] > TAU)
    inner = ((up & (r["A"] > np.abs(n_B)) & (r["B"] > np.abs(n_B)))
             | (dn & (r["A"] < -np.abs(n_B)) & (r["B"] < -np.abs(n_B))))
    one_up = ((r["A"] > TAU) & (f["A"] >= FMIN)) ^ ((r["B"] > TAU) & (f["B"] >= FMIN))
    one_dn = (r["A"] < -TAU) ^ (r["B"] < -TAU)

    out["R1_shared_up"] = {"n": int(up.sum()),
                           "top20": [{"gene": g, "r_A": round(float(r['A'][i]), 4),
                                      "r_B": round(float(r['B'][i]), 4),
                                      "f_A": round(float(f['A'][i]), 4),
                                      "f_B": round(float(f['B'][i]), 4)}
                                     for i, g in sorted(
                                         [(i, genes[i]) for i in np.flatnonzero(up)],
                                         key=lambda t: -min(r["A"][t[0]], r["B"][t[0]]))[:20]]}
    out["R2_shared_down"] = {"n": int(dn.sum()),
                             "top20": [{"gene": g, "r_A": round(float(r['A'][i]), 4),
                                        "r_B": round(float(r['B'][i]), 4),
                                        "e_A": round(float(e['A'][i]), 4),
                                        "e_B": round(float(e['B'][i]), 4)}
                                       for i, g in sorted(
                                           [(i, genes[i]) for i in np.flatnonzero(dn)],
                                           key=lambda t: max(r["A"][t[0]], r["B"][t[0]]))[:20]]}
    out["R3_after_within_B_filter"] = {
        "n": int(inner.sum()),
        "note": "只有 B 有病人內那一臂；A 的 29 顆宣告無檢定力，所以這不是兩位病人都過濾"}
    out["R4_single_patient_only"] = {"up": int(one_up.sum()), "dn": int(one_dn.sum())}
    log("R1 共有上升:", out["R1_shared_up"]["n"], " R2 共有下降:", out["R2_shared_down"]["n"],
        " R3:", out["R3_after_within_B_filter"]["n"], " R4:", out["R4_single_patient_only"])

    # ---------- R5 軸線 21 個基因 ----------
    gidx = {g: i for i, g in enumerate(genes)}
    out["R5_axis_genes"] = {}
    for g in AXIS:
        if g not in gidx:
            out["R5_axis_genes"][g] = "基因不在矩陣裡"
            continue
        i = gidx[g]
        out["R5_axis_genes"][g] = {
            "r_A": round(float(r["A"][i]), 4), "r_B": round(float(r["B"][i]), 4),
            "f_A": round(float(f["A"][i]), 4), "f_B": round(float(f["B"][i]), 4),
            "in_R1": bool(up[i]), "in_R2": bool(dn[i])}

    # ---------- 事先預測 ----------
    i_slc = gidx["SLC7A11"]
    p3_hit = [g for g in P3 if g in gidx and dn[gidx[g]]]
    out["predictions"] = {
        "P1_SLC7A11_not_in_R1": {"prediction": "不在 R1", "in_R1": bool(up[i_slc]),
                                 "pass": not bool(up[i_slc]),
                                 "note": "已知，不算證據"},
        "P2_counts": {"prediction": "R1 在 50-2000 且 R2 > R1",
                      "R1": int(up.sum()), "R2": int(dn.sum()),
                      "pass": 50 <= int(up.sum()) <= 2000 and int(dn.sum()) > int(up.sum())},
        "P3_mhc2_in_R2": {"prediction": "CD74/HLA-DRA/HLA-DRB1/HLA-DPA1/HLA-DPB1 至少三個在 R2",
                          "hits": p3_hit, "pass": len(p3_hit) >= 3,
                          "note": "便宜的預測：來源是活性不是表現量殘差"},
        "P4_G2_pass": {"prediction": "G2 通過", "pass": powered}}
    log("預測:", json.dumps(out["predictions"], ensure_ascii=False))

    out["verdict"] = ("OK" if powered else "UNPOWERED_shared_is_shared_subtrahend")
    out["cannot_claim"] = [
        "不能說「所有 MCL 病人」：只有兩位，上限是「我們這兩位都有」",
        "不能說共有的部分已扣掉病人背景：被減數是另外六位捐贈者的扁桃體",
        "不能用 A 的 29 顆非腫瘤細胞說任何事",
        "R3 只有 B 做了病人內過濾，A 無檢定力"]

    pd.DataFrame({"gene": genes, "r_A": r["A"], "r_B": r["B"], "e_A": e["A"], "e_B": e["B"],
                  "f_A": f["A"], "f_B": f["B"], "r_nontumour_B": n_B,
                  "shared_up": up, "shared_down": dn, "after_within_B": inner}).to_csv(
        f"{RES}/348_shared_genes.csv", index=False)
    json.dump(out, open(f"{RES}/348_residual_by_patient.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    log("DONE 判定:", out["verdict"])


if __name__ == "__main__":
    main()
