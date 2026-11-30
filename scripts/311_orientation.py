#!/usr/bin/env python
"""步驟 311：量 AF3 預測結構裡**兩條鏈的方向**（平行還是反平行）。零新運算。

**描述性，不下判定。** 起因：步驟 299 的夥伴殘基表裡，`D1_best` 的 binder 位置
與它接觸到的 MAFG 殘基位置呈**負**相關（15→Y89、22→L82、…、50→K54），
而天然 NRF2 是正相關。bZIP 的白胺酸拉鍊是**必然平行**的捲曲螺旋，
所以這件事如果成立，會影響本專案所有「候選 vs 天然」的比較是否同一種幾何。

兩種獨立量法（互相檢核）：
1. **接觸法**：binder 位置 vs 它最常接觸的 target 位置的 Pearson 相關。
2. **座標法**：從 `_model.cif` 取每條鏈的 N→C 向量（首尾 CA），算兩向量的
   cos 夾角。**正 = 平行、負 = 反平行**。座標法不依賴接觸門檻，是主要依據。

用法：env/protdes/bin/python -I scripts/311_orientation.py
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
ROOTS = {"290": "/var/tmp/af3_290/out", "295": "/var/tmp/af3_295/out",
         "301": "/var/tmp/af3_301/out"}
TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
           "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
SMAF = ["MAFG", "MAFK", "MAFF"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
N_MIN = 20


def log(*a):
    print("[311]", *a, flush=True)


def pick(root, name):
    ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= N_MIN:
            return d
    return ds[0] if ds else None


def chain_vectors(cif):
    """從 mmCIF 取每條鏈的 N→C 向量（首尾 CA 的座標差）。"""
    ca = {}
    with open(cif) as fh:
        for ln in fh:
            if not ln.startswith("ATOM"):
                continue
            f = ln.split()
            # AF3 的 mmCIF ATOM 行有 **18** 欄（第一版我寫 >= 21，於是每行都被跳過，
            # 座標法全回 NaN）。欄位：3=label_atom_id、6=label_asym_id、
            # 8=label_seq_id、10/11/12=x/y/z。
            if len(f) < 18 or f[3] != "CA":
                continue
            ch = f[6]
            try:
                xyz = np.array([float(f[10]), float(f[11]), float(f[12])])
                num = int(f[8]) if f[8].lstrip("-").isdigit() else None
            except (ValueError, IndexError):
                continue
            if num is None:
                continue
            ca.setdefault(ch, []).append((num, xyz))
    out = {}
    for ch, lst in ca.items():
        lst.sort(key=lambda x: x[0])
        if len(lst) >= 10:
            out[ch] = lst[-1][1] - lst[0][1]
    return out


def cos_angle(cif):
    v = chain_vectors(cif)
    ks = sorted(v)
    if len(ks) < 2:
        return None
    a, b = v[ks[0]], v[ks[1]]
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0 or nb == 0:
        return None
    return float(np.dot(a, b) / (na * nb))


def contact_corr(d):
    acc, n = None, 0
    for f in sorted(glob.glob(f"{d}/seed-*_sample-*/*_confidences.json")):
        if f.endswith("_summary_confidences.json"):
            continue
        try:
            j = json.load(open(f))
        except (OSError, ValueError):
            continue
        cp = np.asarray(j.get("contact_probs", []), float)
        ch = np.asarray(j.get("token_chain_ids", []))
        if cp.ndim != 2 or len(ch) != cp.shape[0]:
            continue
        a, b = ch == "A", ch == "B"
        if not a.any() or not b.any():
            continue
        sub = cp[np.ix_(b, a)]
        acc = sub if acc is None else acc + sub
        n += 1
    if not n:
        return None
    m = acc / n
    bp, tp = [], []
    for i in range(m.shape[0]):
        if m[i].max() >= 0.5:
            bp.append(i + 1)
            tp.append(int(np.argmax(m[i])) + 1)
    if len(bp) < 8:
        return None
    return float(np.corrcoef(bp, tp)[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outstem", default=f"{RES}/311_orientation")
    a = ap.parse_args()
    rows = []
    for tag, root in ROOTS.items():
        if not os.path.isdir(root):
            continue
        for p in sorted(glob.glob(f"{root}/*__*")):
            name = os.path.basename(p)
            if "__" not in name:
                continue
            t, b = name.split("__", 1)
            if t not in TARGETS:
                continue
            d = pick(root, name)
            if d is None:
                continue
            cs = []
            for cif in sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif"))[:5]:
                c = cos_angle(cif)
                if c is not None:
                    cs.append(c)
            cc = contact_corr(d)
            if not cs and cc is None:
                continue
            rows.append({"batch": tag, "target": t, "binder": b,
                         "n_cif": len(cs),
                         "cos_mean": float(np.mean(cs)) if cs else float("nan"),
                         "cos_sd": float(np.std(cs, ddof=1)) if len(cs) > 1 else 0.0,
                         "contact_corr": cc,
                         "orientation": ("parallel" if cs and np.mean(cs) > 0.3
                                         else ("antiparallel" if cs
                                               and np.mean(cs) < -0.3 else "unclear"))})
    if not rows:
        log("沒有可讀的結構")
        return 1
    df = pd.DataFrame(rows).drop_duplicates(subset=["target", "binder"])
    df.to_csv(f"{a.outstem}.csv", index=False)
    log("量到 %d 格（每格最多讀 5 個樣本的 cif）" % len(df))

    log("\n逐標的的座標法 cos（正 = 平行、負 = 反平行）—— **不跨標的平均**")
    piv = df.pivot_table(index="binder", columns="target", values="cos_mean")
    cols = [t for t in TARGETS if t in piv.columns]
    log("%-24s %s" % ("binder", " ".join("%7s" % t[:7] for t in cols)))
    for b in piv.index:
        log("%-24s %s" % (b, " ".join(
            ("%+7.2f" % piv.loc[b, t]) if np.isfinite(piv.loc[b, t]) else "      —"
            for t in cols)))
    log("\n（以下為跨組平均，僅供快速瀏覽；方向不一致時平均沒有意義）")
    log("%-26s %-18s %-18s" % ("binder", "小 MAF（3 標的）", "AP-1（6 標的）"))
    summ = {}
    for b in sorted(df.binder.unique()):
        d = df[df.binder == b]
        sm = d[d.target.isin(SMAF)]
        ap1 = d[d.target.isin(AP1)]
        def fmt(x):
            if not len(x):
                return "   —"
            return "cos %+0.2f／corr %+0.2f" % (x.cos_mean.mean(),
                                                x.contact_corr.dropna().mean()
                                                if x.contact_corr.notna().any()
                                                else float("nan"))
        log("%-26s %-18s %-18s" % (b, fmt(sm), fmt(ap1)))
        summ[b] = {"sMAF_cos": float(sm.cos_mean.mean()) if len(sm) else None,
                   "AP1_cos": float(ap1.cos_mean.mean()) if len(ap1) else None,
                   "sMAF_orientation": (("antiparallel" if sm.cos_mean.mean() < -0.3
                                         else "parallel" if sm.cos_mean.mean() > 0.3
                                         else "unclear") if len(sm) else None),
                   "AP1_orientation": (("antiparallel" if ap1.cos_mean.mean() < -0.3
                                        else "parallel" if ap1.cos_mean.mean() > 0.3
                                        else "unclear") if len(ap1) else None)}
    out = {"descriptive_only": True, "zero_new_compute": True,
           "method": ("主要 = 座標法（每條鏈首尾 CA 的 N→C 向量夾角 cos）；"
                      "次要 = 接觸法（binder 位置 vs 接觸到的 target 位置的相關）"),
           "why": ("bZIP 的白胺酸拉鍊是必然平行的捲曲螺旋，"
                   "所以若設計序列預測成反平行，則「候選 vs 天然」的比較"
                   "不是同一種幾何"),
           "n_cells": int(len(df)), "by_binder": summ}
    json.dump(out, open(f"{a.outstem}.json", "w"), indent=2, ensure_ascii=False)
    log("\n寫出 %s.csv／.json" % a.outstem)
    return 0


if __name__ == "__main__":
    sys.exit(main())
