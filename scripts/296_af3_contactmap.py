#!/usr/bin/env python
"""步驟 296：從既有 AF3 輸出算出「每個 binder 殘基接觸哪些 target」的地圖。

**這一步是描述性的設計輸入，不是假說檢定。** 零新運算：只讀步驟 290／294／295
已經跑完的 `*_confidences.json`（裡面有 AF3 自己輸出的 `contact_probs`）。
任何要從這張地圖長出來的宣稱，都要另開預先註冊；本檔不下判定、不報 p 值。

為什麼需要它：步驟 294 否決了「改一個點就夠」，下一輪若要做多點重設計，
需要知道**哪些位置只對 AP-1 有接觸、對小 MAF 沒有**。
步驟 268 已經用 Chai-1 的結構做過同一件事（`results/268_fosl1_contacts.csv`），
所以這裡順便把兩個模型的排序並列 —— **並列是事後觀察，標示清楚，不當成確認。**

用法：
    env/tonsilmcl/bin/python -I scripts/296_af3_contactmap.py
    env/tonsilmcl/bin/python -I scripts/296_af3_contactmap.py --binders D1_best,M_R70A
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
ROOTS = ["/var/tmp/af3_290/out", "/var/tmp/af3_295/out"]
ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
SMAF = ["MAFG", "MAFK", "MAFF"]
CONTACT_P = 0.5          # 一個殘基在這個樣本裡算「有接觸」的門檻
N_PER_CELL = 20


def log(*a):
    print("[296]", *a, flush=True)


def pick_dir(name):
    for root in ROOTS:
        ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
        ds = sorted(ds, key=os.path.getmtime, reverse=True)
        for d in ds:
            if len(glob.glob(f"{d}/seed-*_sample-*/"
                             f"*_summary_confidences.json")) >= N_PER_CELL:
                return d
        if ds:
            return ds[0]
    return None


def cell_contacts(name):
    """回傳 DataFrame：binder 位置 × 樣本的「最大接觸機率」。"""
    d = pick_dir(name)
    if d is None:
        return None
    rows = []
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/*_confidences.json")):
        if f.endswith("_summary_confidences.json"):
            continue
        try:
            j = json.load(open(f))
        except (OSError, ValueError) as e:
            log("  讀不到 %s：%s" % (f, e))
            continue
        cp = np.asarray(j.get("contact_probs", []), dtype=float)
        ch = np.asarray(j.get("token_chain_ids", []))
        ri = np.asarray(j.get("token_res_ids", []))
        if cp.ndim != 2 or len(ch) != cp.shape[0]:
            continue
        a, b = ch == "A", ch == "B"          # A = target、B = binder
        if not a.any() or not b.any():
            continue
        sub = cp[np.ix_(b, a)]               # binder × target
        mx = sub.max(axis=1)
        for pos, v in zip(ri[b], mx):
            rows.append({"pos": int(pos), "pmax": float(v)})
    if not rows:
        return None
    df = pd.DataFrame(rows)
    return (df.groupby("pos", as_index=False)
            .agg(pmax_mean=("pmax", "mean"), pmax_sd=("pmax", "std"),
                 freq=("pmax", lambda s: float((s >= CONTACT_P).mean())),
                 n=("pmax", "size")))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binders", default="D1_best,M_R70A")
    ap.add_argument("--outstem", default=f"{RES}/296_af3_contactmap")
    a = ap.parse_args()
    binders = [b for b in a.binders.split(",") if b]
    out, allrows = {"zero_new_compute": True, "contact_threshold": CONTACT_P,
                    "descriptive_only": ("本步驟不下判定；與步驟 268 的並列是事後觀察，"
                                         "任何宣稱需另開預先註冊"),
                    "binders": binders, "cells": {}}, []
    for b in binders:
        for t in ALL_TARGETS:
            name = f"{t}__{b}"
            c = cell_contacts(name)
            if c is None:
                out["cells"][name] = "missing"
                continue
            out["cells"][name] = int(c.n.max())
            c["target"], c["binder"] = t, b
            allrows.append(c)
            log("  %-22s %d 個位置、每位置 %d 個樣本" % (name, len(c), c.n.max()))
    if not allrows:
        log("沒有任何可讀的 confidences.json")
        json.dump(out, open(f"{a.outstem}.json", "w"), indent=2, ensure_ascii=False)
        return 1
    df = pd.concat(allrows, ignore_index=True)
    df.to_csv(f"{a.outstem}.csv", index=False)

    # 每個位置的選擇性：對 AP-1 的接觸頻率 − 對小 MAF 的最大接觸頻率
    for b in binders:
        d = df[df.binder == b]
        if d.empty:
            continue
        # **用連續的接觸機率，不用門檻化的頻率。**
        # 門檻版（freq，pmax ≥ 0.5 的樣本比例）在這裡**沒有解析度**：
        # AF3 的 contact_probs 在 20 個樣本間幾乎不動（sd ~0.004），
        # 所以 freq 幾乎只有 0 或 1，而這條 binder 是捲曲螺旋 ——
        # 界面殘基對每個夥伴都有接觸，於是 1 − 1 = 0，全部位置的選擇性都是 0。
        # 這是「統計量沒有解析度」，不是「沒有選擇性」，兩者不可混為一談。
        piv = d.pivot_table(index="pos", columns="target", values="pmax_mean")
        pivf = d.pivot_table(index="pos", columns="target", values="freq")
        have_ap1 = [t for t in AP1 if t in piv.columns]
        have_sm = [t for t in SMAF if t in piv.columns]
        if not have_ap1 or not have_sm:
            continue
        sel = pd.DataFrame({
            "pos": piv.index,
            "p_AP1_mean": piv[have_ap1].mean(axis=1).values,
            "p_FOSL1": (piv["FOSL1"].values if "FOSL1" in piv.columns
                        else np.nan),
            "p_keep_max_sMAF": piv[have_sm].max(axis=1).values,
            "freq_FOSL1_thresholded": (pivf["FOSL1"].values
                                       if "FOSL1" in pivf.columns else np.nan)})
        sel["selectivity_af3"] = sel["p_FOSL1"] - sel["p_keep_max_sMAF"]
        sel["selectivity_AP1_vs_sMAF"] = sel["p_AP1_mean"] - sel["p_keep_max_sMAF"]
        sel = sel.sort_values("selectivity_af3", ascending=False)
        sel.to_csv(f"{a.outstem}_{b}_selectivity.csv", index=False)
        top = sel.head(8)[["pos", "p_FOSL1", "p_keep_max_sMAF",
                           "selectivity_af3"]].to_dict("records")
        out.setdefault("selectivity_top", {})[b] = top
        out.setdefault("thresholded_metric_has_no_resolution", {})[b] = {
            "max_thresholded_selectivity": float(
                (pivf["FOSL1"] - pivf[have_sm].max(axis=1)).max())
            if "FOSL1" in pivf.columns else None,
            "note": "門檻版全為 ≤ 0，所以改用連續接觸機率；見程式註解"}
        log("\n%s：AF3 眼中選擇性最高的位置（FOSL1 接觸機率 − 小 MAF 最高接觸機率）" % b)
        for r in top:
            log("  位置 %3d  FOSL1 %.3f  小MAF %.3f  選擇性 %+.3f"
                % (r["pos"], r["p_FOSL1"], r["p_keep_max_sMAF"],
                   r["selectivity_af3"]))

        # 與步驟 268 的 Chai-1 版並列（事後觀察，不是確認）
        p268 = f"{RES}/268_fosl1_contacts.csv"
        if os.path.exists(p268) and b == "D1_best":
            try:
                c268 = pd.read_csv(p268)
            except (OSError, ValueError):
                c268 = None
            if c268 is not None and "resnum" in c268.columns:
                m = sel.merge(c268[["resnum", "selectivity"]],
                              left_on="pos", right_on="resnum", how="inner")
                if len(m) >= 4:
                    r, p = spearmanr(m.selectivity_af3, m.selectivity)
                    out["posthoc_vs_268"] = {
                        "n_positions": int(len(m)), "spearman": float(r),
                        "p": float(p),
                        "note": "事後觀察、未預先註冊，不得當成跨模型確認",
                        "rows": m[["pos", "selectivity_af3",
                                   "selectivity"]].to_dict("records")}
                    log("\n事後並列（**未預先註冊**）：與步驟 268 的 Chai-1 選擇性"
                        "在 %d 個共同位置上 Spearman = %.3f（p = %.2g）"
                        % (len(m), r, p))
    json.dump(out, open(f"{a.outstem}.json", "w"), indent=2, ensure_ascii=False)
    log("寫出 %s.csv／.json" % a.outstem)
    return 0


if __name__ == "__main__":
    sys.exit(main())
