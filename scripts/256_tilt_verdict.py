#!/usr/bin/env python
"""步驟 256：對保留集套用 `results/256_PREREGISTRATION.md` 的**幅度比**判準。

為什麼獨立成一支：步驟 255 的腳本裡寫的是它自己那一版（單調性）的門檻，
而那一版已經依自己的守門作廢。把新判準寫在新檔裡，`255_tilt_generality.py`
就保持為「當時實際跑了什麼」的誠實紀錄，不去追改它的歷史。

統計量 = 幅度比 R = |真實十分位幅度| ÷ |虛無十分位幅度|
門檻（事先寫死於 256_PREREGISTRATION.md，由宣告集訂出、保留集檢定）：
  C0 虛無健全性：真實幅度中位 ÷ 虛無幅度中位 > 2
  H1 主要：R > 5 的資料集 ≥ 12/20（宣告集為 14/20）
  H2 保留集 R 中位 > 5（宣告集 9.6）
  H3 虛無 |Spearman| 中位 > 0.5（重現「單調性沒有區辨力」）
"""
import json
import sys

import numpy as np
import pandas as pd

RES = "/raid/jupyter-alz.ee09/Tonsil_to_MCL/results"
H1_MIN_N, H1_MIN_R, H2_MIN_MED, H3_MIN_NULL, C0_MIN = 12, 5.0, 5.0, 0.5, 2.0


def log(*a):
    print("[256]", *a, flush=True)


def summarise(path, label):
    D = pd.read_csv(path)
    D["ar"] = D.spearman_real.abs()
    D["an"] = D.spearman_null.abs()
    D["rr"] = D.range_real.abs()
    D["rn"] = D.range_null.abs()
    D["R"] = D.rr / D.rn.replace(0, np.nan)
    log("%s：%d 個資料集" % (label, len(D)))
    return D


def main():
    H = summarise(f"{RES}/255_tilt_per_dataset_heldout.csv", "保留集")
    try:
        Dcl = summarise(f"{RES}/255_tilt_per_dataset.csv", "宣告集（僅供對照）")
    except Exception:
        Dcl = None

    n = len(H)
    out = {"n_heldout": int(n),
           "prereg": "results/256_PREREGISTRATION.md",
           "note": "宣告集（步驟 255 的 20 個）只用來訂統計量與門檻，不支持結論"}

    med_rr, med_rn = float(H.rr.median()), float(H.rn.median())
    c0 = bool(med_rn > 0 and med_rr / med_rn > C0_MIN)
    out["C0_null_sanity"] = {"rule": "真實幅度中位 ÷ 虛無幅度中位 > %.0f" % C0_MIN,
                             "median_range_real": med_rr,
                             "median_range_null": med_rn,
                             "ratio_of_medians": (med_rr / med_rn) if med_rn else None,
                             "pass": c0}
    log("\nC0 虛無健全性：真實幅度中位 %.4f ÷ 虛無 %.4f = **%.1f** → %s"
        % (med_rr, med_rn, (med_rr / med_rn) if med_rn else float("nan"),
           "過" if c0 else "**不過，作廢**"))
    if not c0:
        out["verdict"] = "VOID_not_separable_on_heldout"
        json.dump(out, open(f"{RES}/256_tilt_verdict.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    n_hi = int((H.R > H1_MIN_R).sum())
    h1 = bool(n_hi >= H1_MIN_N)
    med_R = float(H.R.median())
    h2 = bool(med_R > H2_MIN_MED)
    med_null_mono = float(H.an.median())
    h3 = bool(med_null_mono > H3_MIN_NULL)

    out["H1_most_datasets"] = {
        "rule": "R > %.0f 的資料集 ≥ %d/%d" % (H1_MIN_R, H1_MIN_N, n),
        "n_above": n_hi, "n_total": int(n), "confirmed": h1}
    out["H2_median_ratio"] = {
        "rule": "保留集 R 中位 > %.0f" % H2_MIN_MED,
        "median_R": med_R,
        "iqr": [float(H.R.quantile(.25)), float(H.R.quantile(.75))],
        "confirmed": h2}
    out["H3_monotonicity_useless"] = {
        "rule": "虛無 |Spearman| 中位 > %.1f（重現單調性沒有區辨力）" % H3_MIN_NULL,
        "median_null_abs_spearman": med_null_mono,
        "median_real_abs_spearman": float(H.ar.median()),
        "n_null_monotone_gt_08": int((H.an > 0.8).sum()),
        "n_real_monotone_gt_08": int((H.ar > 0.8).sum()),
        "confirmed": h3}

    log("\n=== 事先註冊的假設（保留集）===")
    log("  H1 R > %.0f 的資料集：**%d/%d**（門檻 ≥%d，我猜 12–16）→ %s"
        % (H1_MIN_R, n_hi, n, H1_MIN_N, "成立" if h1 else "判否"))
    log("  H2 R 中位 = **%.1f**（IQR %.1f–%.1f，門檻 >%.0f，宣告集 9.6）→ %s"
        % (med_R, H.R.quantile(.25), H.R.quantile(.75), H2_MIN_MED,
           "成立" if h2 else "判否"))
    log("  H3 虛無 |r| 中位 = **%.3f**（真實 %.3f）｜虛無 >0.8 者 %d/%d、真實 %d/%d → %s"
        % (med_null_mono, H.ar.median(), (H.an > 0.8).sum(), n,
           (H.ar > 0.8).sum(), n, "成立" if h3 else "判否"))

    log("\n=== 逐資料集（保留集）===")
    log("%-44s %8s %10s %10s %8s" % ("疾病", "真實|r|", "真實幅度", "虛無幅度", "R"))
    for _, r in H.sort_values("R", ascending=False).iterrows():
        log("%-44s %8.3f %10.4f %10.4f %8.1f"
            % (str(r.disease)[:44], r.ar, r.rr, r.rn, r.R))

    if Dcl is not None:
        out["declare_set_for_reference"] = {
            "n": int(len(Dcl)), "median_R": float(Dcl.R.median()),
            "n_R_gt_5": int((Dcl.R > H1_MIN_R).sum())}
        log("\n（宣告集對照：R 中位 %.1f、R>5 者 %d/%d）"
            % (Dcl.R.median(), (Dcl.R > H1_MIN_R).sum(), len(Dcl)))

    out["verdict"] = ("tilt_general_on_heldout" if (h1 and h2) else
                      "tilt_not_general" if not h1 else "partial")
    log("\n*** 判定：%s ***" % out["verdict"])
    if out["verdict"] == "tilt_general_on_heldout":
        log("    幅度比在保留集上成立 → 傾斜不是本專案的特例。")
        log("    而且 H3 同時證明：**自然會想用的單調性統計量沒有區辨力** ——")
        log("    真實與虛無的單調性幾乎一樣，差別只在幅度。")
    elif out["verdict"] == "tilt_not_general":
        log("    保留集上不成立 → 傾斜是本專案那個對比的特例。")
        log("    方法學故事線回到「一個便宜的篩檢工具」，傾斜那一節必須降級。")

    json.dump(out, open(f"{RES}/256_tilt_verdict.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/256_tilt_verdict.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
