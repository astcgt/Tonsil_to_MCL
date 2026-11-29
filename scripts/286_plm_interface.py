#!/usr/bin/env python
"""步驟 286：蛋白質語言模型看不看得見那個界面。

規則來自 `results/286_PREREGISTRATION.md`（在跑之前提交，commit 5c8bde2）。
方法沿用 Meier 等人 2021（遮罩邊際零樣本變異效應），不自創 —— 見預先註冊的文獻定位。
輸入：286_plm_scan.py 產生的逐變異分數；results/268_fosl1_contacts.csv 的接觸頻率。
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
SCAN = os.environ.get("PLM_SCAN", "/var/tmp/286_plm_scan.csv")

# 絕對不能動的六個殘基 —— 20 個結構裡接觸頻率都是 1.00（步驟 268）。
# 這組是**外部固定的**：它來自結構分析，與本步驟的語言模型完全無關。
DO_NOT_TOUCH = [8, 12, 15, 19, 22, 23]
# 八個事先固定的突變（步驟 269）
MUTS = {"M_R70A": [(70, "A")], "M_E67A": [(67, "A")], "M_R86A": [(86, "A")],
        "M_RRRtoAAA": [(86, "A"), (87, "A"), (88, "A")],
        "M_allArgA": [(70, "A"), (86, "A"), (87, "A"), (88, "A")],
        "M_R70E": [(70, "E")], "M_RRRtoEEE": [(86, "E"), (87, "E"), (88, "E")],
        "M_R70A_E67A": [(70, "A"), (67, "A")]}
FULL_PANEL_PASS = ["M_R70A"]
FOSL2_VIOLATORS = ["M_E67A", "M_RRRtoAAA", "M_allArgA", "M_RRRtoEEE",
                   "M_R70A_E67A"]
C0_MIN_TOP_FRAC = 0.25
C1_MAX_P = 0.05
H1_MAX_R = -0.30
H1_MAX_P = 0.05
H2_MIN_PCTL = 25.0


def log(*a):
    print("[286]", *a, flush=True)


def main():
    V = pd.read_csv(SCAN)
    C = pd.read_csv(f"{RES}/268_fosl1_contacts.csv")
    log("逐變異分數 %d 列｜接觸頻率 %d 個位置" % (len(V), len(C)))
    out = {"prereg": "results/286_PREREGISTRATION.md",
           "method": "ESM-2 650M masked marginals (Meier et al. 2021) —— 沿用，非自創",
           "n_variants": int(len(V)), "n_positions": int(V.resnum.nunique())}

    # ---- C0 模型健全性 ----
    top = V.groupby("resnum").agg(wt=("wt", "first"), plm_top=("plm_top", "first"))
    frac_top = float((top.wt == top.plm_top).mean())
    sd = float(V.score.std())
    c0 = bool(frac_top >= C0_MIN_TOP_FRAC and sd > 0)
    out["C0_model_sanity"] = {"frac_positions_wt_is_top": frac_top,
                              "score_sd": sd,
                              "rule": "原胺基酸為首選的位置比例 ≥ %.2f" % C0_MIN_TOP_FRAC,
                              "pass": c0}
    log("\nC0 原胺基酸是模型首選的位置：%.1f%%（門檻 ≥25%%）｜分數標準差 %.3f → %s"
        % (frac_top * 100, sd, "過" if c0 else "**否**"))
    if not c0:
        out["verdict"] = {"call": "VOID_plm_no_grip"}
        json.dump(out, open(f"{RES}/286_plm_interface.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_plm_no_grip ***")
        return 0

    # 每個位置的平均突變容忍度（越負 = 越不容忍）
    P = V.groupby("resnum").score.mean().rename("mean_score").reset_index()
    P = P.merge(C[["resnum", "resname", "freq_FOSL1", "keep_max", "selectivity"]],
                on="resnum", how="left")

    # ---- C1 外部對照 ----
    a = P[P.resnum.isin(DO_NOT_TOUCH)].mean_score.to_numpy()
    b = P[~P.resnum.isin(DO_NOT_TOUCH)].mean_score.to_numpy()
    p1 = float(mannwhitneyu(a, b, alternative="less").pvalue)
    c1 = bool(p1 < C1_MAX_P)
    out["C1_external_control"] = {
        "do_not_touch": DO_NOT_TOUCH, "n_dnt": int(len(a)), "n_rest": int(len(b)),
        "mean_dnt": float(a.mean()), "mean_rest": float(b.mean()),
        "p_one_sided": p1, "rule": "單側 p < %.2f（不能動的更負）" % C1_MAX_P,
        "pass": c1}
    log("C1 不能動的六個殘基 平均 %.3f vs 其餘 84 個 %.3f｜單側 p = %.4f → %s"
        % (a.mean(), b.mean(), p1, "過" if c1 else "**否**"))
    if not c1:
        out["verdict"] = {"call": "VOID_no_signal_on_designed_sequence",
                          "note": "語言模型在這條人工設計的序列上沒有可用訊號，"
                                  "H1／H2 不可解讀"}
        json.dump(out, open(f"{RES}/286_plm_interface.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_no_signal_on_designed_sequence ***")
        return 0

    # ---- H1 主要 ----
    log("\n=== H1 接觸頻率 vs 位置平均容忍度（預期**負**相關）===")
    h1 = {}
    for col in ["keep_max", "freq_FOSL1"]:
        d = P.dropna(subset=[col])
        r, p = spearmanr(d[col], d.mean_score)
        ok = bool(r < H1_MAX_R and p < H1_MAX_P)
        h1[col] = {"spearman_r": float(r), "p": float(p), "n": int(len(d)),
                   "rule": "r < %.2f 且 p < %.2f" % (H1_MAX_R, H1_MAX_P),
                   "confirmed": ok}
        log("  %-12s Spearman r = %+.3f（p = %.3g、n = %d）→ %s"
            % (col, r, p, len(d), "過" if ok else "否"))
    out["H1_interface_agreement"] = h1

    # ---- H2 八個突變的百分位 ----
    log("\n=== H2 八個事先固定的突變在 1,710 個變異中的百分位 ===")
    rows = []
    allscore = V.score.to_numpy()
    for nm, subs in MUTS.items():
        vals = []
        for pos, aa in subs:
            m = V[(V.resnum == pos) & (V.mut == aa)]
            if len(m):
                vals.append(float(m.score.iloc[0]))
        if not vals:
            continue
        sc = float(np.mean(vals))
        pctl = float((allscore < sc).mean() * 100)
        tag = ("**完整檢定盤通過**" if nm in FULL_PANEL_PASS
               else "FOSL2 違規" if nm in FOSL2_VIOLATORS else "S1–S4 失敗")
        rows.append(dict(mutant=nm, n_subs=len(subs), mean_score=sc,
                         percentile=pctl, outcome=tag))
        log("  %-14s 分數 %+7.3f  百分位 %5.1f   %s" % (nm, sc, pctl, tag))
    R = pd.DataFrame(rows)
    med = float(R.percentile.median())
    h2 = bool(med >= H2_MIN_PCTL)
    out["H2_chosen_mutations"] = {"rows": rows, "median_percentile": med,
                                  "rule": "中位百分位 ≥ %.0f" % H2_MIN_PCTL,
                                  "confirmed": h2}
    log("  → 中位百分位 %.1f（門檻 ≥%.0f）→ %s" % (med, H2_MIN_PCTL,
                                                  "過" if h2 else "否"))

    # ---- H3 描述性，明確不計分 ----
    w = R[R.mutant.isin(FULL_PANEL_PASS)].mean_score
    v = R[R.mutant.isin(FOSL2_VIOLATORS)].mean_score
    out["H3_descriptive_not_scored"] = {
        "winner_score": float(w.iloc[0]) if len(w) else None,
        "violators_median": float(v.median()) if len(v) else None,
        "n_winner": int(len(w)), "n_violators": int(len(v)),
        "note": "n = 1 對 %d，沒有檢定力，只記錄" % len(v)}
    if len(w) and len(v):
        log("\nH3（描述，**不計分**）通過者 %+.3f vs 五個違規者中位 %+.3f"
            % (w.iloc[0], v.median()))

    P.to_csv(f"{RES}/286_plm_interface.csv", index=False)
    ok1 = any(x["confirmed"] for x in h1.values())
    out["verdict"] = {
        "call": ("plm_sees_the_interface" if ok1
                 else "plm_does_not_see_the_interface"),
        "H1_any": ok1, "H2": h2,
        "scope": "驗證的是「序列模型同不同意結構導出的界面圖」，"
                 "不是「這個分子會不會黏住目標」"}
    json.dump(out, open(f"{RES}/286_plm_interface.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % out["verdict"]["call"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
