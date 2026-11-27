#!/usr/bin/env python
"""步驟 246：`D1_best` 在 `FOSL1` 上超出天然夥伴的 +0.87，是真的還是 n=20 的雜訊？

為什麼先做這個而不是直接加取樣到 n=60
--------------------------------------
步驟 244 的判定讓 `D1_best` 只差一項：`FOSL1` 的 z 是 **10.61**，天然 NRF2 是 **9.74**，
超出 **+0.87**，是六個 AP-1 成員裡最小的違反。

而預先註冊的 S3 規則是 `z(設計品) ≤ z(天然 NRF2)` 在**同一個成員**上。
關鍵觀察：**兩個 z 共用同一個分母**（該 target 的打亂序列 `iptm_sd`），所以這條規則
**等價於** `mean_iptm(設計品) ≤ mean_iptm(天然 NRF2)`。
也就是說，這個判定可以直接用**既有的 20 vs 20 逐樣本分數**做兩樣本檢定 ——
不需要先花 GPU 加取樣，而且比「比較兩個點估計」嚴格得多。

加取樣只有在**現有資料不足以分辨**時才有意義，而那應該由資料決定，不是猜一個 n=60。
所以本支的輸出之一是「若要分辨這個效應量，需要多少取樣」的計算。

事先寫死的判準（在跑之前寫完）
------------------------------
P1 **陽性對照（守門）**：`D2_second` 在 `FOS` 上超出天然夥伴 **+8.71** z。
   這是全盤最大的違反，單側檢定必須**強烈顯著**（p < 0.001）。
   不過 → 這個檢定沒有檢定力，`FOSL1` 的結果不可解讀，整支作廢。
P2 **陰性對照（守門）**：`D1_best` 在 `JUND` 上**低於**天然夥伴 2.85 z。
   「設計品 > 天然」的單側檢定必須**不顯著**（p > 0.05）。
   不過 → 檢定會亂報，作廢。
P3 **主要判定**：`D1_best` vs 天然 NRF2 在 `FOSL1` 上，單側 Mann-Whitney
   （對立假設：設計品 > 天然）。另報 10,000 次 bootstrap 的平均差 95% 信賴區間。
   - p < 0.05 → 違反**是真的**，`D1_best` 確定不合格，必須改設計。
   - p ≥ 0.05 → 違反**無法與抽樣雜訊分辨**。此時**不得寫成「通過」**，
     只能寫成 `not_distinguishable_from_compliant`，並由 P4 決定要不要加取樣。
P4 **檢定力計算**：用實測的組內變異，算出要以 80% 檢定力偵測**實測的效應量**
   所需的每組取樣數。若所需 n 明顯大於 60，則加取樣到 60 也解決不了，
   應改用別的判準或直接改設計 —— 這一點要寫清楚，不能含糊地說「再多跑一點」。

事先預測（記入誠實清單）
- P1、P2 會過。
- P3 我預測 **p ≥ 0.05**（+0.87 z 以 20 個取樣而言很可能在雜訊內），
  也就是 `D1_best` 會變成「無法分辨」而不是「確定不合格」—— 我給**六成五**。
- P4 我預測所需 n 會落在 **30–120** 之間。

輸出 results/246_fosl1_stability.json
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
RAW = f"{RES}/150_chai_raw_n20.csv"
POSB, NEG = "CTRLPOS_NRF2", "CTRLNEG_scram"
N_BOOT = 10000
SEED = 0


def log(*a):
    print("[246]", *a, flush=True)


def vals(d, target, binder):
    return d[(d.target == target) & (d.binder == binder)]["iptm"].dropna().to_numpy()


def test_exceeds(d, target, binder):
    """單側檢定：binder 在 target 上的 iptm 是否**大於**天然 NRF2。"""
    a = vals(d, target, binder)
    b = vals(d, target, POSB)
    if len(a) < 5 or len(b) < 5:
        return None
    u = mannwhitneyu(a, b, alternative="greater")
    rng = np.random.default_rng(SEED)
    diffs = np.array([rng.choice(a, len(a), True).mean()
                      - rng.choice(b, len(b), True).mean() for _ in range(N_BOOT)])
    sd_pool = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
    return {"n_design": int(len(a)), "n_natural": int(len(b)),
            "mean_design": float(a.mean()), "mean_natural": float(b.mean()),
            "mean_diff": float(a.mean() - b.mean()),
            "ci95": [float(np.quantile(diffs, 0.025)),
                     float(np.quantile(diffs, 0.975))],
            "pooled_sd": float(sd_pool),
            "cohens_d": float((a.mean() - b.mean()) / sd_pool) if sd_pool > 0 else None,
            "mannwhitney_p_greater": float(u.pvalue)}


def n_for_power(d_eff, power=0.80, alpha=0.05):
    """單側兩樣本 t 檢定所需的每組 n（常態近似）。"""
    if d_eff is None or d_eff <= 0:
        return None
    za, zb = 1.6449, 0.8416          # z_{0.95}, z_{0.80}
    return int(np.ceil(2 * ((za + zb) / d_eff) ** 2))


def main():
    d = pd.read_csv(RAW)
    log("讀入 %s：%d 列" % (RAW.split("/")[-1], len(d)))
    out = {"source": RAW, "n_boot": N_BOOT,
           "rule": "S3 的 z(設計品) ≤ z(天然) 與兩個 z 共用分母，"
                   "因此等價於 mean_iptm(設計品) ≤ mean_iptm(天然)"}

    # ----------------------------------------------------- P1 ---
    p1r = test_exceeds(d, "FOS", "D2_second")
    p1 = bool(p1r and p1r["mannwhitney_p_greater"] < 0.001)
    out["P1_positive_control"] = {
        "rule": "D2_second 在 FOS 上（全盤最大違反 +8.71 z）必須 p < 0.001",
        "result": p1r, "pass": p1}
    log("\n=== P1 陽性對照：D2_second vs 天然 NRF2 在 FOS 上 ===")
    log("  平均 %.4f vs %.4f｜差 %+.4f（95%% CI %.4f–%.4f）｜Cohen's d %.2f｜p = %.3g"
        % (p1r["mean_design"], p1r["mean_natural"], p1r["mean_diff"],
           p1r["ci95"][0], p1r["ci95"][1], p1r["cohens_d"],
           p1r["mannwhitney_p_greater"]))
    log("  P1 %s" % ("過" if p1 else "**不過 → 檢定沒有檢定力，作廢**"))

    # ----------------------------------------------------- P2 ---
    p2r = test_exceeds(d, "JUND", "D1_best")
    p2 = bool(p2r and p2r["mannwhitney_p_greater"] > 0.05)
    out["P2_negative_control"] = {
        "rule": "D1_best 在 JUND 上（低於天然 2.85 z）的『超出』檢定必須不顯著",
        "result": p2r, "pass": p2}
    log("\n=== P2 陰性對照：D1_best vs 天然 NRF2 在 JUND 上 ===")
    log("  平均 %.4f vs %.4f｜差 %+.4f｜p（超出）= %.3g"
        % (p2r["mean_design"], p2r["mean_natural"], p2r["mean_diff"],
           p2r["mannwhitney_p_greater"]))
    log("  P2 %s" % ("過" if p2 else "**不過 → 檢定會亂報，作廢**"))

    if not (p1 and p2):
        out["verdict"] = "VOID_controls_failed"
        json.dump(out, open(f"{RES}/246_fosl1_stability.json", "w"),
                  indent=2, ensure_ascii=False)
        log("\n*** 判定：VOID_controls_failed ***")
        return 1

    # ----------------------------------------------------- P3 ---
    r = test_exceeds(d, "FOSL1", "D1_best")
    sig = bool(r["mannwhitney_p_greater"] < 0.05)
    out["P3_primary"] = {
        "rule": "D1_best vs 天然 NRF2 在 FOSL1 上的單側 Mann-Whitney",
        "result": r, "breach_is_real": sig}
    log("\n=== P3 主要判定：D1_best vs 天然 NRF2 在 FOSL1 上 ===")
    log("  設計品平均 iptm %.4f（n=%d）｜天然 %.4f（n=%d）"
        % (r["mean_design"], r["n_design"], r["mean_natural"], r["n_natural"]))
    log("  平均差 %+.4f，95%% bootstrap CI **%.4f – %.4f**"
        % (r["mean_diff"], r["ci95"][0], r["ci95"][1]))
    log("  組內合併 SD %.4f｜Cohen's d **%.3f**｜單側 p = **%.4f**"
        % (r["pooled_sd"], r["cohens_d"], r["mannwhitney_p_greater"]))
    log("  CI 是否包含 0：%s" % ("是" if r["ci95"][0] <= 0 <= r["ci95"][1] else "否"))

    # ----------------------------------------------------- P4 ---
    need = n_for_power(r["cohens_d"])
    out["P4_power"] = {
        "observed_cohens_d": r["cohens_d"],
        "n_per_group_for_80pct_power": need,
        "current_n": r["n_design"],
        "more_sampling_would_resolve": bool(need is not None and need <= 60)}
    log("\n=== P4 檢定力 ===")
    if need is None:
        log("  實測效應量 ≤ 0，加取樣沒有意義。")
    else:
        log("  以實測 Cohen's d = %.3f，要有 80%% 檢定力需要每組 **n ≈ %d**（目前 20）"
            % (r["cohens_d"], need))
        log("  加到 n=60 %s" % ("足夠分辨" if need <= 60 else "**仍然不夠**"))

    if sig:
        v = "breach_confirmed_redesign_required"
    elif need is not None and need <= 60:
        v = "not_distinguishable_more_sampling_would_resolve"
    else:
        v = "not_distinguishable_sampling_cannot_resolve"
    out["verdict"] = v
    log("\n*** 判定：%s ***" % v)
    if v == "breach_confirmed_redesign_required":
        log("    +0.87 不是雜訊 → `D1_best` 確定不合格，必須改設計。")
    elif v.startswith("not_distinguishable"):
        log("    +0.87 無法與抽樣雜訊分辨。**不得寫成「通過」** ——")
        log("    `D1_best` 的狀態是 `not_distinguishable_from_compliant`，不是合格。")
        if need is not None and need > 60:
            log("    而且加取樣到 60 解決不了（需要 n≈%d）→ 應改判準或直接改設計。" % need)

    json.dump(out, open(f"{RES}/246_fosl1_stability.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/246_fosl1_stability.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
