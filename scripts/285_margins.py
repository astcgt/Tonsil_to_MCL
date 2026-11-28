#!/usr/bin/env python
"""步驟 285：`M_R70A` 六個邊際的信賴區間 —— 零新運算。

規則來自 `results/285_PREREGISTRATION.md`（在跑之前提交，commit 7a5ca65）。
只讀既有的 npz 逐樣本分數，不重算任何結構。
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
OUT = f"{RES}/150_chai_mut"
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
CAND, REF, NATIVE = "M_R70A", "D1_best", "CTRLPOS_NRF2"
N_BOOT = 10000
MAX_N = 60
SEED = 0


def log(*a):
    print("[285]", *a, flush=True)


def samples(target, binder):
    v = []
    for f in sorted(glob.glob(f"{OUT}/{target}__{binder}/scores.model_idx_*.npz")):
        try:
            z = np.load(f)
            v.append(float(np.asarray(z["iptm"]).ravel()[0]))
        except Exception:
            continue
    return np.asarray(v)


def boot_ci(a, b, rng):
    """Δ = mean(a) − mean(b) 的 95% 自助信賴區間（兩組各自獨立重抽）。"""
    na, nb = len(a), len(b)
    d = np.empty(N_BOOT)
    for i in range(N_BOOT):
        d[i] = a[rng.integers(0, na, na)].mean() - b[rng.integers(0, nb, nb)].mean()
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


def need_n(a, b):
    """單側 α=0.05、power=0.8 所需的每組 n（用觀測到的 Cohen's d）。"""
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1))
                 / (len(a) + len(b) - 2))
    if sp <= 0:
        return None, float("inf")
    d = abs(a.mean() - b.mean()) / sp
    if d <= 0:
        return 0.0, float("inf")
    n = 2 * ((stats.norm.ppf(0.95) + stats.norm.ppf(0.8)) / d) ** 2
    return float(d), float(np.ceil(n))


def main():
    rng = np.random.default_rng(SEED)
    out = {"prereg": "results/285_PREREGISTRATION.md", "n_boot": N_BOOT,
           "candidate": CAND, "note": "信賴區間只處理抽樣誤差，不處理模型系統誤差"}

    # ---- C0 健全性：已知的缺口必須被確認 ----
    a, b = samples("FOSL1", REF), samples("FOSL1", NATIVE)
    if len(a) < 10 or len(b) < 10:
        raise SystemExit("C0 的樣本不足：%d / %d" % (len(a), len(b)))
    lo, hi = boot_ci(a, b, rng)
    d0 = float(a.mean() - b.mean())
    c0 = bool(d0 > 0 and lo > 0)
    out["C0_known_gap"] = {"delta": d0, "ci95": [lo, hi], "n": [len(a), len(b)],
                           "rule": "Δ > 0 且下界 > 0", "pass": c0}
    log("C0 `%s` 在 FOSL1 上的已知缺口：Δ = %+.4f，95%% CI [%+.4f, %+.4f]（n=%d/%d）→ %s"
        % (REF, d0, lo, hi, len(a), len(b), "過" if c0 else "**否**"))
    if not c0:
        out["verdict"] = {"call": "VOID_estimator_unusable"}
        json.dump(out, open(f"{RES}/285_margins.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_estimator_unusable ***")
        return 0

    # ---- H1 六個邊際 ----
    log("\n=== `%s` 的六個 AP-1 邊際（Δ = 候選 − 天然 NRF2；要求上界 < 0）===" % CAND)
    rows, bad = [], []
    for t in AP1:
        x, y = samples(t, CAND), samples(t, NATIVE)
        lo, hi = boot_ci(x, y, rng)
        delta = float(x.mean() - y.mean())
        d, n_need = need_n(x, y)
        ok = bool(hi < 0)
        if not ok:
            bad.append(t)
        rows.append(dict(target=t, n_cand=len(x), n_native=len(y),
                         delta=delta, ci_lo=lo, ci_hi=hi,
                         sd_cand=float(x.std(ddof=1)),
                         sd_native=float(y.std(ddof=1)),
                         cohens_d=d, n_for_80pct_power=n_need, ci_excludes_zero=ok))
        log("  %-7s Δ = %+.4f  CI [%+.4f, %+.4f]  d = %5.2f  80%% 檢定力需 n = %s  %s"
            % (t, delta, lo, hi, d if d else float("nan"),
               ("%.0f" % n_need) if np.isfinite(n_need) else "∞",
               "**上界 ≥ 0**" if not ok else ""))
    pd.DataFrame(rows).to_csv(f"{RES}/285_margins.csv", index=False)
    h1 = not bad
    out["H1_margins"] = {"rows": rows, "n_excluding_zero": len(AP1) - len(bad),
                         "failing": bad, "confirmed": h1}

    # ---- H2 事先寫死的後續動作 ----
    plan = []
    for r in rows:
        if not r["ci_excludes_zero"]:
            n = r["n_for_80pct_power"]
            plan.append({"target": r["target"],
                         "n_target": int(min(MAX_N, max(40, n))
                                         if np.isfinite(n) else MAX_N),
                         "reason": "上界 ≥ 0；所需 n = %s"
                                   % (("%.0f" % n) if np.isfinite(n) else "∞")})
    out["H2_followup_plan"] = {"max_n": MAX_N, "targets": plan,
                               "rule": "只對上界 ≥ 0 的 target 加大 n，不重跑已確認的"}
    log("\nH1 六個邊際的上界全部 < 0？→ %s" % ("**是**" if h1 else "否：%s" % bad))
    if plan:
        log("H2 事先寫死的後續：只加大 %s（上限 n=%d）"
            % ("、".join(p["target"] for p in plan), MAX_N))
    out["verdict"] = {"call": ("all_margins_exclude_zero" if h1
                               else "some_margins_need_more_samples"),
                      "failing": bad}
    json.dump(out, open(f"{RES}/285_margins.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
