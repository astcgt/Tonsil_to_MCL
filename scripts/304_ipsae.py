#!/usr/bin/env python
"""步驟 304：換成 ipSAE 再問同一個問題 —— 它看不看得見 4.6 kcal/mol 的破壞。

規則來自 `results/304_PREREGISTRATION.md`（在算任何數字之前提交，commit 0e3d211）。
**零新運算**：只讀步驟 290／301 已經跑完的 AF3 PAE 矩陣。
**只能算 AF3**：我們這批 Chai-1 的輸出沒有存 PAE（我們自己的管線限制）。

ipSAE 公式取自作者程式碼 `DunbrackLab/IPSAE`（`ipsae.py`，MIT；檔頭引用
bioRxiv 10.1101/2025.02.10.637595v2）。**公式出自程式碼，不是論文方法段**，
而且**我沒有與參考實作對跑過**（執行第三方程式要先取得負責人同意）。

用法：env/protdes/bin/python -I scripts/304_ipsae.py
"""
# preflight-env: env/protdes
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
AF3_NEW = "/var/tmp/af3_301/out"
AF3_OLD = "/var/tmp/af3_290/out"
TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
           "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
SMAF = ["MAFG", "MAFK", "MAFF"]
REFS = ["D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
REF, NEG = "D1_best", "CTRLNEG_scram"
SENS = "S1_M29I"
NEW_BINDERS = ["R1_M29N", "R2_A50N", "R3_M29N_A50N", "R4_M29N_A50N_L36V",
               "R5_M29N_A50N_L36V_L43N", "R6_L15N", "R7_Q44E",
               "R8_M29N_A50N_Q44E", "S1_M29I", "S2_M29V"]
C_PRIMARY = 10.0
C_SENS = [3.0, 15.0]
N_PER_CELL = 20
MIN_DROP_SD = 1.0
MIN_SPEARMAN = 0.80


def log(*a):
    print("[304]", *a, flush=True)


def d0(L):
    """ipsae.py 的 calc_d0：L ≤ 27 回 1.0，否則 1.24(L−15)^(1/3) − 1.8（下限 1.0）。"""
    if L <= 27:
        return 1.0
    return max(1.0, 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8)


def t_func(x, d):
    return 1.0 / (1.0 + (x / d) ** 2)


def ipsae_one(pae, ia, ib, c):
    """單一方向 A→B 的 ipSAE：對 i 取最大、對 S_i 取平均。"""
    best = 0.0
    sub = pae[np.ix_(ia, ib)]
    for row in sub:
        m = row < c
        n = int(m.sum())
        if n == 0:
            continue
        v = float(t_func(row[m], d0(n)).mean())
        if v > best:
            best = v
    return best


def iptm_nocut(pae, ia, ib):
    """程式碼裡的 ipTM_d0chn 變體（無截斷、d0 用兩鏈總長），只用來驗證實作。"""
    dd = d0(len(ia) + len(ib))
    sub = pae[np.ix_(ia, ib)]
    return float(t_func(sub, dd).mean(axis=1).max())


def pick(root, name):
    ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= N_PER_CELL:
            return d
    return ds[0] if ds else None


def cell(root, name, cs):
    """回傳這一格的 ipSAE（各截斷）、無截斷變體、以及 AF3 自報的 iptm。"""
    d = pick(root, name)
    if d is None:
        return None
    out = {f"ipsae_c{int(x)}": [] for x in cs}
    out["iptm_nocut"] = []
    out["iptm_af3"] = []
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/*_confidences.json")):
        if f.endswith("_summary_confidences.json"):
            continue
        try:
            j = json.load(open(f))
        except (OSError, ValueError):
            continue
        pae = np.asarray(j.get("pae", []), dtype=float)
        ch = np.asarray(j.get("token_chain_ids", []))
        if pae.ndim != 2 or len(ch) != pae.shape[0]:
            continue
        ia = np.where(ch == "A")[0]
        ib = np.where(ch == "B")[0]
        if not len(ia) or not len(ib):
            continue
        for x in cs:
            v = max(ipsae_one(pae, ia, ib, x), ipsae_one(pae.T, ib, ia, x))
            out[f"ipsae_c{int(x)}"].append(v)
        out["iptm_nocut"].append(max(iptm_nocut(pae, ia, ib),
                                     iptm_nocut(pae.T, ib, ia)))
        sf = f.replace("_confidences.json", "_summary_confidences.json")
        if os.path.exists(sf):
            try:
                out["iptm_af3"].append(float(json.load(open(sf))["iptm"]))
            except (OSError, ValueError, KeyError):
                pass
    if not out["iptm_nocut"]:
        return None
    r = {"n": len(out["iptm_nocut"])}
    for k, v in out.items():
        if v:
            r[k + "_mean"] = float(np.mean(v))
            r[k + "_sd"] = float(np.std(v, ddof=1)) if len(v) > 1 else 0.0
    return r


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 4:
        return float("nan")
    ra = pd.Series(x).rank().values
    rb = pd.Series(y).rank().values
    if np.std(ra) == 0 or np.std(rb) == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def judge(new_root, old_root, outstem):
    cs = [C_PRIMARY] + C_SENS
    rows = []
    for t in TARGETS:
        for b, root in ([(x, old_root) for x in REFS]
                        + [(x, new_root) for x in NEW_BINDERS]):
            r = cell(root, f"{t}__{b}", cs)
            if r is None:
                continue
            r.update({"target": t, "binder": b,
                      "source": "old" if root == old_root else "new"})
            rows.append(r)
    if not rows:
        log("沒有可讀的 PAE 資料")
        return 1
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)
    out = {"prereg": "results/304_PREREGISTRATION.md",
           "zero_new_compute": True, "model": "AlphaFold3_only",
           "chai_excluded_reason": ("我們這批 Chai-1 的 npz 沒有存 PAE —— "
                                    "這是我們自己的管線限制，不是 Chai-1 的能力限制"),
           "formula_source": ("DunbrackLab/IPSAE 的 ipsae.py（MIT），"
                              "公式出自程式碼；**未與參考實作對跑**"),
           "c_primary": C_PRIMARY, "c_sensitivity": C_SENS,
           "n_cells": int(len(df))}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    key = f"ipsae_c{int(C_PRIMARY)}_mean"
    # --- G1 實作自檢 ---
    allv = df[[c for c in df.columns if c.startswith("ipsae_c")
               and c.endswith("_mean")]].values.ravel()
    in_range = bool(np.all((allv >= 0) & (allv <= 1)))
    old = df[df.source == "old"]
    sp = spearman(old["iptm_nocut_mean"], old["iptm_af3_mean"])
    sep = []
    for t in SMAF:
        a = df[(df.target == t) & (df.binder == REF)]
        n = df[(df.target == t) & (df.binder == NEG)]
        if len(a) and len(n):
            sep.append({"target": t, "D1_best": float(a[key].iloc[0]),
                        "scram": float(n[key].iloc[0]),
                        "ok": bool(a[key].iloc[0] > n[key].iloc[0])})
    g1 = bool(in_range and np.isfinite(sp) and sp >= MIN_SPEARMAN
              and all(s["ok"] for s in sep) and len(sep) == 3)
    out["G1_implementation"] = {"values_in_unit_range": in_range,
                                "spearman_nocut_vs_af3_iptm": sp,
                                "min_spearman": MIN_SPEARMAN,
                                "real_vs_scram": sep, "pass": g1}
    log("G1 實作自檢：值域 %s；無截斷變體 vs AF3 的 iptm Spearman = %.3f（門檻 %.2f）"
        % ("過" if in_range else "**不過**", sp, MIN_SPEARMAN))
    for s in sep:
        log("    %-6s D1_best %.4f vs 打亂 %.4f  %s"
            % (s["target"], s["D1_best"], s["scram"], "過" if s["ok"] else "**不過**"))
    if not g1:
        out["verdict"] = {"call": "VOID_implementation_unverified",
                          "reason": "實作自檢不過，代表 PAE 處理或鏈別對位有問題，"
                                    "不是指標不好"}
        log("*** 判定：VOID_implementation_unverified ***")
        return write(1)

    # --- G2 主要問題（與 301 的 G3 同門檻）---
    res = {}
    for x in cs:
        k = f"ipsae_c{int(x)}_mean"
        ks = f"ipsae_c{int(x)}_sd"
        rr = []
        for t in SMAF:
            a = df[(df.target == t) & (df.binder == REF)]
            s = df[(df.target == t) & (df.binder == SENS)]
            n = df[(df.target == t) & (df.binder == NEG)]
            if not (len(a) and len(s) and len(n)):
                continue
            sd = float(n[ks].iloc[0])
            delta = float(s[k].iloc[0]) - float(a[k].iloc[0])
            rr.append({"target": t, "D1_best": float(a[k].iloc[0]),
                       "S1_M29I": float(s[k].iloc[0]), "delta": delta,
                       "scram_sd": sd,
                       "drop_in_sd": (-delta / sd) if sd > 0 else float("nan")})
        ok = bool(len(rr) == 3
                  and all(np.isfinite(r["drop_in_sd"]) for r in rr)
                  and all(r["drop_in_sd"] >= MIN_DROP_SD for r in rr))
        res[f"c{int(x)}"] = {"rows": rr, "pass": ok}
        log("G2 c=%d：%s" % (int(x), "**看得見**" if ok else "看不見"))
        for r in rr:
            log("    %-6s D1_best %.4f  S1_M29I %.4f  Δ %+.4f  打亂 sd %.4f  掉 %.2f 個 sd"
                % (r["target"], r["D1_best"], r["S1_M29I"], r["delta"],
                   r["scram_sd"], r["drop_in_sd"]))
    out["G2_sensitivity"] = {"threshold_sd": MIN_DROP_SD, "by_cutoff": res,
                             "primary_pass": res[f"c{int(C_PRIMARY)}"]["pass"],
                             "cutoffs_agree": bool(len({v["pass"]
                                                        for v in res.values()}) == 1)}
    if res[f"c{int(C_PRIMARY)}"]["pass"]:
        out["verdict"] = {
            "call": "ipsae_sees_what_iptm_missed",
            "next": ("候選的重新判定要另開預先註冊，並揭露這是第二個試過的指標"),
            "caveat": "指標看得見**破壞**，不代表它分得出**選擇性**"}
        log("\n*** 判定：ipsae_sees_what_iptm_missed ***")
    else:
        out["verdict"] = {
            "call": "both_metrics_blind",
            "basis": "兩個模型 × 兩個指標 × 一個實測預測的對照（+4.6 kcal/mol）",
            "scope": ("只能說：捲曲螺旋／L-zip 的伴侶區分，在 3–5 kcal/mol 的"
                      "核心取代尺度上，這些工具沒有解析度。不得推廣到所有專一性問題"),
            "chai_untested_under_ipsae": True}
        log("\n*** 判定：both_metrics_blind ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--newdir", default=AF3_NEW)
    ap.add_argument("--olddir", default=AF3_OLD)
    ap.add_argument("--outstem", default=f"{RES}/304_ipsae")
    a = ap.parse_args()
    return judge(a.newdir, a.olddir, a.outstem)


if __name__ == "__main__":
    sys.exit(main())
