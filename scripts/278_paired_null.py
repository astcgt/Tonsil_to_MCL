#!/usr/bin/env python
"""步驟 278：配對虛無對照 —— 清單換人是傾斜造成的，還是 z 排序本身的性質？

規則來自 `results/278_PREREGISTRATION.md`（在跑之前提交，commit 93eb12e）。
A 分支零新運算（讀 275 的逐資料集表）；B 分支下載新的保留集資料集。
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
C1_MAX_P = 0.01
C2_MIN_FRAC = 16 / 19
H1_MAX_MEDIAN_J = 0.33
H2_MIN_MEDIAN_NULL_J = 0.5


def log(*a):
    print("[278]", *a, flush=True)


def judge(D, arm, out):
    """對一組已算好的逐資料集指標套用 C1′／C2′／H2′。"""
    U = D[D.G0 & D.G1].copy() if "G0" in D.columns else D.copy()
    out["n_total"] = int(len(D))
    out["n_usable"] = int(len(U))
    log("可用資料集 %d/%d（G0、G1 沿用 275 的逐資料集守門）" % (len(U), len(D)))
    if len(U) < 8:
        out["verdict"] = {"call": "underpowered", "n_usable": int(len(U))}
        return out

    jr = U.jaccard.to_numpy(dtype=float)
    jn = U.null_jaccard.to_numpy(dtype=float)
    d = jr - jn
    # 單側 Wilcoxon：真實的 Jaccard 更低
    try:
        st = wilcoxon(jr, jn, alternative="less")
        p, stat = float(st.pvalue), float(st.statistic)
    except Exception as e:
        out["verdict"] = {"call": "VOID_test_failed", "error": str(e)}
        return out
    frac = float((jr < jn).mean())
    c1 = bool(p < C1_MAX_P)
    c2 = bool(frac >= C2_MIN_FRAC)
    out["C1_paired"] = {"wilcoxon_statistic": stat, "p_one_sided": p,
                        "median_real": float(np.median(jr)),
                        "median_null": float(np.median(jn)),
                        "median_diff": float(np.median(d)),
                        "rule": "單側 p < %.2f" % C1_MAX_P, "pass": c1}
    out["C2_sign_consistency"] = {
        "n_real_lower": int((jr < jn).sum()), "n": int(len(U)),
        "fraction": frac, "rule": "≥ %.3f" % C2_MIN_FRAC, "pass": c2}
    h2 = bool(np.median(jn) > H2_MIN_MEDIAN_NULL_J)
    out["H2_null_not_rewritten"] = {
        "median_null_jaccard": float(np.median(jn)),
        "iqr": [float(np.percentile(jn, 25)), float(np.percentile(jn, 75))],
        "rule": "> %.1f" % H2_MIN_MEDIAN_NULL_J, "confirmed": h2}
    log("\nC1′ 配對 Wilcoxon（單側 J_real < J_null）：p = %.3g"
        "｜中位 真實 %.3f vs 虛無 %.3f（差 %+.3f）→ %s"
        % (p, np.median(jr), np.median(jn), np.median(d), "過" if c1 else "**否**"))
    log("C2′ 符號一致性：%d/%d（%.1f%%，門檻 ≥%.1f%%）→ %s"
        % ((jr < jn).sum(), len(U), frac * 100, C2_MIN_FRAC * 100,
           "過" if c2 else "**否**"))
    log("H2′ 虛無清單的 Jaccard 中位 = %.3f（門檻 >0.5）→ %s"
        % (np.median(jn), "過" if h2 else "**否**"))

    # 描述性（事先聲明不計分：真實 Jaccard 與核糖體比例我已看過）
    out["H1_descriptive"] = {
        "median_real_jaccard": float(np.median(jr)),
        "n_below_0.33": int((jr < H1_MAX_MEDIAN_J).sum()),
        "note": "不計分 —— 這些數值在註冊前已看過"}
    if "ribo_raw" in U.columns:
        out["H3_descriptive"] = {
            "median_ribo_raw": float(U.ribo_raw.median()),
            "median_ribo_z": float(U.ribo_z.median()),
            "median_null_ribo_raw": float(U.null_ribo_raw.median()),
            "note": "不計分"}
        log("H3′（描述）核糖體中位：真實 %.1f%%→%.1f%%｜虛無未校正 %.1f%%"
            % (U.ribo_raw.median() * 100, U.ribo_z.median() * 100,
               U.null_ribo_raw.median() * 100))

    out["verdict"] = {
        "call": ("rewriting_driven_by_tilt" if (c1 and c2)
                 else "partial" if (c1 or c2)
                 else "VOID_rewriting_is_property_of_z_ranking"),
        "C1": c1, "C2": c2, "H2": h2, "arm": arm}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", choices=["A", "B"], default="A")
    a = ap.parse_args()
    out = {"prereg": "results/278_PREREGISTRATION.md", "arm": a.arm,
           "blind": ["C1_paired", "C2_sign_consistency", "H2_null_not_rewritten"],
           "not_blind": ["H1_descriptive", "H3_descriptive"]}
    if a.arm == "A":
        src = f"{RES}/275_markers_heldout.csv"
        D = pd.read_csv(src)
        out["source"] = "results/275_markers_heldout.csv"
        log("A 分支：讀 %s（%d 列，零新運算）" % (os.path.basename(src), len(D)))
    else:
        raise SystemExit("B 分支由 scripts/280_paired_null_heldout.py 執行")
    out = judge(D, a.arm, out)
    cols = [c for c in ["dataset_id", "disease", "jaccard", "null_jaccard",
                        "ribo_raw", "ribo_z", "null_ribo_raw", "G0", "G1"]
            if c in D.columns]
    D[cols].to_csv(f"{RES}/278_paired_null.csv", index=False)
    json.dump(out, open(f"{RES}/278_paired_null.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定（%s 分支）：%s ***" % (a.arm, out["verdict"]["call"]))
    log("→ results/278_paired_null.json、278_paired_null.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
