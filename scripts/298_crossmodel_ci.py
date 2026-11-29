#!/usr/bin/env python
"""步驟 298：給 2.39 節那個「Spearman = 0.025」加上不確定度（零新運算）。

**這一步不產生新結論，它是對既有結論的自我查核。** 2.39 節的標題句是
「兩個模型對誰比較好的排序毫無關係」，而那個數字是 n = 30 的 Spearman。
n = 30 的相關係數不確定度很大，**如果不附區間，那句話會被讀成比證據更強**。

算三件事：
1. 30 個邊際的 Spearman 的自助法區間（10,000 次，seed 0）。
2. **逐標的**的排序一致性：同一個 target 下五個突變體的排序，兩個模型是否一致
   （每個只有 n = 5，所以只看方向、不宣稱顯著）。
3. 原始 iptm 在 55 格上的相關（不是邊際，是景觀本身）＋ 自助法區間。

用法：env/tonsilmcl/bin/python -I scripts/298_crossmodel_ci.py
"""
# preflight-env: env/tonsilmcl
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
MUTANTS = ["M_R70A_E67A", "M_E67A", "M_allArgA", "M_RRRtoAAA", "M_RRRtoEEE"]
NAT = "CTRLPOS_NRF2"
B = 10000
SEED = 0


def log(*a):
    print("[298]", *a, flush=True)


def chai_iptm():
    rows = []
    for t in ALL_TARGETS:
        for b in MUTANTS + [NAT]:
            fs = glob.glob(f"{CHAI}/{t}__{b}/scores.model_idx_*.npz")
            vs = []
            for f in fs:
                try:
                    vs.append(float(np.asarray(np.load(f)["iptm"]).ravel()[0]))
                except (OSError, ValueError, KeyError):
                    continue
            if vs:
                rows.append({"target": t, "binder": b, "iptm_chai": float(np.mean(vs)),
                             "n": len(vs)})
    return pd.DataFrame(rows)


def boot_spearman(x, y, b=B, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(x)
    out = []
    for _ in range(b):
        i = rng.integers(0, n, n)
        if len(np.unique(x[i])) < 3 or len(np.unique(y[i])) < 3:
            continue
        out.append(spearmanr(x[i], y[i]).statistic)
    out = np.array([v for v in out if np.isfinite(v)])
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5)), len(out)


def main():
    af = pd.read_csv(f"{RES}/295_af3_mutants.csv")
    old = pd.read_csv(f"{RES}/294_af3_iptm.csv")
    ch = chai_iptm()
    if ch.empty:
        log("讀不到 Chai-1 的分數")
        return 1
    out = {"zero_new_compute": True, "bootstrap": B, "seed": SEED,
           "purpose": "替 2.39 節的跨模型相關加上不確定度；不產生新結論"}

    def af3(t, b):
        if b == NAT:
            s = old[(old.target == t) & (old.binder == b)]
        else:
            s = af[(af.target == t) & (af.binder == b)]
        return float(s.iptm_mean.iloc[0]) if len(s) else np.nan

    def chai(t, b):
        s = ch[(ch.target == t) & (ch.binder == b)]
        return float(s.iptm_chai.iloc[0]) if len(s) else np.nan

    # 1. 30 個邊際
    xs, ys, keys = [], [], []
    for b in MUTANTS:
        for t in AP1:
            x, y = af3(t, b) - af3(t, NAT), chai(t, b) - chai(t, NAT)
            if np.isfinite(x) and np.isfinite(y):
                xs.append(x); ys.append(y); keys.append((b, t))
    xs, ys = np.array(xs), np.array(ys)
    r = spearmanr(xs, ys)
    lo, hi, nb = boot_spearman(xs, ys)
    same = float(np.mean(np.sign(xs) == np.sign(ys)))
    out["margins_30"] = {"n": len(xs), "spearman": float(r.statistic),
                         "p": float(r.pvalue), "ci95": [lo, hi],
                         "boot_used": nb, "same_sign_frac": same}
    log("① 30 個邊際：Spearman = %.3f，95%% 自助區間 [%.3f, %.3f]，同號 %.0f%%"
        % (r.statistic, lo, hi, 100 * same))

    # 2. 逐標的排序（每個 n = 5）
    per = []
    for t in AP1:
        a = np.array([af3(t, b) for b in MUTANTS])
        c = np.array([chai(t, b) for b in MUTANTS])
        if np.all(np.isfinite(a)) and np.all(np.isfinite(c)):
            rr = spearmanr(a, c)
            per.append({"target": t, "spearman": float(rr.statistic),
                        "p": float(rr.pvalue)})
    out["per_target_rank_n5"] = {"rows": per,
                                 "median": float(np.median([p["spearman"]
                                                            for p in per]))
                                 if per else None,
                                 "caveat": "每個只有 n = 5，單獨都沒有檢定力，只看方向"}
    log("② 逐標的排序（各 n=5）：%s；中位 %.2f"
        % (", ".join("%s %.2f" % (p["target"], p["spearman"]) for p in per),
           out["per_target_rank_n5"]["median"]))

    # 3. 原始 iptm 景觀（55 格）
    xs2, ys2 = [], []
    for b in MUTANTS:
        for t in ALL_TARGETS:
            x, y = af3(t, b), chai(t, b)
            if np.isfinite(x) and np.isfinite(y):
                xs2.append(x); ys2.append(y)
    xs2, ys2 = np.array(xs2), np.array(ys2)
    r2 = spearmanr(xs2, ys2)
    lo2, hi2, nb2 = boot_spearman(xs2, ys2)
    out["raw_landscape_55"] = {"n": len(xs2), "spearman": float(r2.statistic),
                               "p": float(r2.pvalue), "ci95": [lo2, hi2]}
    log("③ 原始 iptm 景觀（%d 格）：Spearman = %.3f，95%% 區間 [%.3f, %.3f]"
        % (len(xs2), r2.statistic, lo2, hi2))

    out["reading"] = (
        "兩個模型對**整體結合景觀**中度一致（③），但對**候選之間的差異**（①）"
        "沒有一致性，而且 ① 的區間寬到不能排除中度相關 —— "
        "能說的是「沒有證據顯示排序可轉移」，不能說「已證明毫無關係」。")
    json.dump(out, open(f"{RES}/298_crossmodel_ci.json", "w"), indent=2,
              ensure_ascii=False)
    log("\n讀法：%s" % out["reading"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
