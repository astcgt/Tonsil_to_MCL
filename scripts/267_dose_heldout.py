#!/usr/bin/env python
"""步驟 267：用修正後的估計量與判準，在**保留集**上重測劑量反應。

規則來自 `results/267_PREREGISTRATION.md`（在接觸保留集前提交，commit 05507dc）。
逐資料集的計算與步驟 265 完全相同（重用它的 process 路徑），只換資料與判定。
修正兩處：①斜率強制過原點（C0 實測 20/20 證實 cx=1 必須給 0）；
②判準改成「殘差分布有無系統性偏移」，不再用對預測值的相對容忍度。
"""
import json
import os
import sys

RES = "/raid/jupyter-alz.ee09/Tonsil_to_MCL/results"
H1_LO, H1_HI, H2_MAX, H3_MIN = 6, 14, 0.35, 0.5
C_MIN = 16


def log(*a):
    print("[267]", *a, flush=True)


def main():
    import glob
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr, binomtest

    cache = os.environ.get("DOSE_CACHE", "/var/tmp/cxg_dose_heldout_cache")
    files = sorted(glob.glob(f"{cache}/*.json"))
    rows, bad = [], 0
    for f in files:
        c = json.load(open(f))
        if not c.get("ok"):
            bad += 1
            continue
        r = c["res"]
        cur = [x for x in r["curve"] if x["cx"] > 1.0001]
        if len(cur) < 4:
            continue
        xs = np.array([np.log(x["cx"]) for x in cur])
        ys = np.array([x["range"] for x in cur])
        slope = float((xs @ ys) / (xs @ xs))          # **強制過原點**
        mx = max(abs(x["range"]) for x in cur)
        rs = spearmanr(xs, np.abs(ys))
        lx = np.log(max(r["real_cx"], 1e-6))
        pred = slope * lx
        rows.append({"disease": r["disease"], "cx": r["real_cx"],
                     "observed": r["real_range"], "predicted": pred,
                     "residual": r["real_range"] - pred,
                     "c0": bool(abs(r["random_range"]) <= 0.20 * mx),
                     "c1": bool(abs(rs.statistic) > 0.7),
                     "curve_spearman": float(rs.statistic),
                     "n_curve": len(cur)})
    D = pd.DataFrame(rows)
    n = len(D)
    log("保留集可用 %d 個資料集（讀取失敗 %d）" % (n, bad))
    if n < 12:
        json.dump({"verdict": "VOID_too_few", "n": n},
                  open(f"{RES}/267_dose_heldout.json", "w"),
                  indent=2, ensure_ascii=False)
        log("可用不足 12 → 作廢")
        return 1
    D.to_csv(f"{RES}/267_dose_heldout.csv", index=False)

    c0, c1 = int(D.c0.sum()), int(D.c1.sum())
    g = bool(c0 >= C_MIN and c1 >= C_MIN)
    out = {"n": n, "prereg": "results/267_PREREGISTRATION.md",
           "C0_random_flat": {"n_pass": c0, "rule": "≥%d/20" % C_MIN,
                              "pass": bool(c0 >= C_MIN)},
           "C1_curve_monotone": {"n_pass": c1, "rule": "≥%d/20" % C_MIN,
                                 "median_spearman": float(D.curve_spearman.median()),
                                 "pass": bool(c1 >= C_MIN)}}
    log("\nC0' 隨機切夠平：%d/%d → %s" % (c0, n, "過" if c0 >= C_MIN else "**不過**"))
    log("C1' 曲線單調：%d/%d（中位 %.3f）→ %s"
        % (c1, n, D.curve_spearman.median(), "過" if c1 >= C_MIN else "**不過**"))
    if not g:
        out["verdict"] = "VOID_design_invalid_on_heldout"
        log("\n*** 判定：VOID_design_invalid_on_heldout ***")
        json.dump(out, open(f"{RES}/267_dose_heldout.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    npos = int((D.residual > 0).sum())
    bt = binomtest(npos, n, 0.5)
    h1 = bool(H1_LO <= npos <= H1_HI and bt.pvalue > 0.05)
    med_res = float(D.residual.median())
    med_obs = float(D.observed.abs().median())
    ratio = abs(med_res) / med_obs if med_obs > 0 else float("inf")
    h2 = bool(ratio < H2_MAX)
    rs3 = spearmanr(D.observed.abs(), D.predicted.abs())
    h3 = bool(rs3.statistic > H3_MIN)

    out["H1_residual_centred"] = {
        "rule": "殘差為正者在 %d–%d 之間且符號檢定 p > 0.05" % (H1_LO, H1_HI),
        "n_positive": npos, "n": n, "binom_p": float(bt.pvalue), "confirmed": h1}
    out["H2_fraction_explained"] = {
        "rule": "|殘差中位| ÷ |觀測中位| < %.2f" % H2_MAX,
        "median_residual": med_res, "median_abs_observed": med_obs,
        "ratio": ratio, "fraction_explained": float(1 - ratio),
        "confirmed": h2}
    out["H3_correlation"] = {"spearman_r": float(rs3.statistic),
                             "pvalue": float(rs3.pvalue), "confirmed": h3}

    log("\n=== 事先註冊的假設（保留集）===")
    log("  H1 殘差無系統性偏移：為正 **%d/%d**，符號檢定 p = %.3f → %s"
        % (npos, n, bt.pvalue, "成立" if h1 else "判否"))
    log("  H2 複雜度解釋的比例：|殘差中位| %.4f ÷ |觀測中位| %.4f = **%.3f**"
        % (abs(med_res), med_obs, ratio))
    log("     → 解釋了 **%.0f%%**（門檻 >%.0f%%）→ %s"
        % ((1 - ratio) * 100, (1 - H2_MAX) * 100, "成立" if h2 else "判否"))
    log("  H3 |觀測| vs |預測| Spearman = **%+.3f**（p=%.3g）→ %s"
        % (rs3.statistic, rs3.pvalue, "成立" if h3 else "判否"))

    log("\n=== 逐資料集 ===")
    log("%-44s %7s %10s %10s %10s" % ("疾病", "cx", "觀測", "預測", "殘差"))
    for _, r in D.sort_values("cx").iterrows():
        log("%-44s %7.3f %+10.4f %+10.4f %+10.4f"
            % (str(r.disease)[:44], r.cx, r.observed, r.predicted, r.residual))

    out["verdict"] = ("tilt_explained_by_complexity" if (h1 and h2 and h3) else
                      "residual_needs_biology" if (not h2 and med_res > 0) else
                      "partial")
    log("\n*** 判定：%s ***" % out["verdict"])
    if out["verdict"] == "tilt_explained_by_complexity":
        log("    傾斜的量級主要由**複雜度差異**解釋，不需要生物學 ——")
        log("    估計量在宣告集訂定、在 20 個獨立保留資料集上檢定。")
    elif out["verdict"] == "residual_needs_biology":
        log("    殘差系統性為正 → 複雜度解釋不了全部，剩下的需要生物學。")
        log("    這是更重要也更難的結論，不是失敗。")
    json.dump(out, open(f"{RES}/267_dose_heldout.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/267_dose_heldout.json、267_dose_heldout.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
