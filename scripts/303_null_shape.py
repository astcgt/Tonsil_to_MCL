#!/usr/bin/env python
"""步驟 303：本專案所有 z 分數的分母（打亂對照的 sd）形狀稽核（零新運算）。

**為什麼要查**：步驟 301 的閘門 G3 用「幾個打亂對照標準差」當尺，
而抽查時發現 Chai-1 的打亂對照樣本**不是單峰**（`MAFF` 的 `D1_best` 是
6 個在 0.33、14 個在 0.415）。如果分母是混合分布，那麼本專案從步驟 150
以來所有 `z = (值 − 打亂平均) / 打亂 sd` 的意義都要重新說明。

**描述性，不改任何既有判定**；它只量「分母的形狀」與「偏誤的方向」。

判定非單峰的規則（事先寫死、簡單、可複製）：
把 n 個樣本排序，取最大相鄰間隔 `gap`。若 `gap > 整體 sd`，記為**疑似多峰**
（單峰常態分布在 n=20 時，最大相鄰間隔通常遠小於 sd）。
主峰定義為間隔兩側樣本數較多的那一側。

用法：env/protdes/bin/python -I scripts/303_null_shape.py
"""
# preflight-env: env/protdes
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI_DIRS = {"150_chai_mut": f"{RES}/150_chai_mut",
             "150_chai_redesign": f"{RES}/150_chai_redesign",
             "150_chai_nls": f"{RES}/150_chai_nls"}
AF3_OUT = "/var/tmp/af3_290/out"
TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
           "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
NEG = "CTRLNEG_scram"
N_MIN = 10


def log(*a):
    print("[303]", *a, flush=True)


def shape(v):
    """回傳分布形狀摘要。v 已是 numpy 陣列。"""
    v = np.sort(np.asarray(v, float))
    n = len(v)
    if n < N_MIN:
        return None
    sd = float(v.std(ddof=1))
    d = np.diff(v)
    i = int(np.argmax(d))
    gap = float(d[i])
    lo, hi = v[:i + 1], v[i + 1:]
    main = lo if len(lo) >= len(hi) else hi
    msd = float(main.std(ddof=1)) if len(main) > 2 else float("nan")
    return {"n": n, "mean": float(v.mean()), "sd": sd, "max_gap": gap,
            "gap_over_sd": gap / sd if sd else float("nan"),
            "main_n": int(len(main)), "main_mean": float(main.mean()),
            "main_sd": msd,
            "sd_inflation": sd / msd if msd and np.isfinite(msd) else float("nan"),
            "suspected_multimodal": bool(gap > sd)}


def chai_vals(root, t, b):
    out = []
    for f in glob.glob(f"{root}/{t}__{b}/scores.model_idx_*.npz"):
        try:
            out.append(float(np.asarray(np.load(f)["iptm"]).ravel()[0]))
        except (OSError, ValueError, KeyError):
            continue
    return np.array(out)


def af3_pick(name):
    ds = [d for d in glob.glob(f"{AF3_OUT}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= 20:
            return d
    return ds[0] if ds else None


def af3_vals(t, b, key):
    d = af3_pick(f"{t}__{b}")
    if d is None:
        return np.array([])
    out = []
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/"
                              f"*_summary_confidences.json")):
        try:
            j = json.load(open(f))
        except (OSError, ValueError):
            continue
        if key in j:
            out.append(float(j[key]))
    return np.array(out)


def main():
    rows, out = [], {"zero_new_compute": True, "descriptive_only": True,
                     "rule": ("排序後最大相鄰間隔 > 整體 sd → 疑似多峰；"
                              "主峰 = 間隔兩側樣本較多的一側")}
    for tag, root in CHAI_DIRS.items():
        if not os.path.isdir(root):
            continue
        for t in TARGETS:
            s = shape(chai_vals(root, t, NEG))
            if s:
                s.update({"source": tag, "model": "chai", "metric": "iptm",
                          "target": t})
                rows.append(s)
    for t in TARGETS:
        for key in ("iptm", "ranking_score"):
            s = shape(af3_vals(t, NEG, key))
            if s:
                s.update({"source": "af3_290", "model": "af3", "metric": key,
                          "target": t})
                rows.append(s)
    if not rows:
        log("沒有可稽核的資料")
        return 1
    df = pd.DataFrame(rows)
    df.to_csv(f"{RES}/303_null_shape.csv", index=False)

    log("打亂對照（z 的分母）形狀稽核")
    for (src, met), g in df.groupby(["source", "metric"]):
        n_bad = int(g.suspected_multimodal.sum())
        log("  %-18s %-14s %2d/%2d 個標的疑似多峰；sd 膨脹倍數中位 %.1f"
            % (src, met, n_bad, len(g), g.sd_inflation.median()))
    out["summary"] = [
        {"source": src, "metric": met, "n_targets": int(len(g)),
         "n_suspected_multimodal": int(g.suspected_multimodal.sum()),
         "median_sd_inflation": float(g.sd_inflation.median())}
        for (src, met), g in df.groupby(["source", "metric"])]

    # --- 對既有判定的敏感度：AF3 的 A1（步驟 290 判 VOID 的那一關）---
    nat = af3_vals("MAFG", "CTRLPOS_NRF2", "ranking_score")
    neg = af3_vals("MAFG", NEG, "ranking_score")
    if len(nat) >= 10 and len(neg) >= 10:
        s = shape(neg)
        z_all = (nat.mean() - s["mean"]) / s["sd"]
        z_main = ((nat.mean() - s["main_mean"]) / s["main_sd"]
                  if s["main_sd"] and np.isfinite(s["main_sd"]) else float("nan"))
        out["sensitivity_step290_A1"] = {
            "metric": "ranking_score", "threshold": 2.0,
            "z_with_full_sd": float(z_all), "z_with_main_mode_sd": float(z_main),
            "null_suspected_multimodal": s["suspected_multimodal"],
            "note": ("步驟 290 用整體 sd 得 z = 1.8155 判 VOID。"
                     "這裡只是敏感度檢查，**不改判定** —— 290/294 的判定已定案，"
                     "而 294 的診斷（失序項佔 85% 變異）仍然成立")}
        log("\n敏感度檢查（**不改判定**）：步驟 290 的 A1，"
            "整體 sd 下 z = %.4f、主峰 sd 下 z = %.4f（門檻 2.0）"
            % (z_all, z_main))

    # --- 偏誤方向：對每一個用到打亂 sd 當分母的閘門 ---
    out["bias_direction"] = {
        "retained_end_z_gates": ("分母被混合分布放大 → z 偏小 → "
                                 "本專案「z ≥ 2」那一類保留端結論是**偏保守**的，"
                                 "也就是實際上比報告寫的更穩"),
        "step301_G3": ("G3 用「≥ 1 個打亂 sd」當門檻，分母偏大 → 門檻偏寬鬆。"
                       "Chai-1 在偏寬鬆的門檻下仍然判不過，"
                       "所以那個失敗結論只會更強，不會更弱"),
        "margins": ("六個 AP-1 邊際是直接相減（候選 − 天然），"
                    "沒有用到打亂 sd，所以不受本列影響")}
    log("\n偏誤方向：")
    for k, v in out["bias_direction"].items():
        log("  %s：%s" % (k, v))
    json.dump(out, open(f"{RES}/303_null_shape.json", "w"), indent=2,
              ensure_ascii=False)
    log("\n寫出 results/303_null_shape.{csv,json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
