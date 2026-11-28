#!/usr/bin/env python
"""步驟 268：`D1_best` 的哪些殘基只接觸 `FOSL1`、不接觸 `MafG`／`MafK`？

為什麼
------
步驟 244／246 判定 `D1_best` 唯一的規格缺口是 `FOSL1`
（iptm 0.5335 vs 天然 NRF2 的 0.5081，d = 1.335、p < 0.0001）。
工程目標因此很具體：**把 `FOSL1` 的親和力壓到 0.5081 以下，同時維持
`MafG` 0.616 與 `MafK` 0.603。**

理性的做法是突變「只接觸 `FOSL1`、不接觸要保留的兩個 target」的殘基。
這些接觸可以從步驟 150 已經算完的 Chai-1 結構直接讀出來（每個複合體 20 個 CIF），
**不需要任何新的 GPU 運算**。

方法
----
CIF 的鏈：A = target、B = binder（來自 150 寫的 fasta 順序）。
對每個 binder 殘基，計算它在 20 個模型中有多少比例「與 target 任一原子距離 ≤ 5 Å」。
再定義
    **選擇性接觸分數 = freq(FOSL1) − max(freq(MAFG), freq(MAFK))**
分數高 → 接觸 `FOSL1` 但不接觸要保留的兩個 → 是突變的首選。

輸出 results/268_fosl1_contacts.csv、268_mutants.json
"""
import json
import os
import sys
from collections import defaultdict

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
SRC = f"{RES}/150_chai_n20"
CUT = 5.0
TARGETS = ["FOSL1", "MAFG", "MAFK", "FOS", "JUN"]
BINDER = "D1_best"
N_MUT = 8                     # 取前 N 個殘基做突變


def log(*a):
    print("[268]", *a, flush=True)


def parse(path):
    """回傳 (chain, resnum, resname, xyz) 清單。"""
    out = []
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith("ATOM"):
                continue
            f = ln.split()
            if len(f) < 13:
                continue
            try:
                out.append((f[9], int(f[7]), f[5],
                            (float(f[10]), float(f[11]), float(f[12]))))
            except (ValueError, IndexError):
                continue
    return out


def contact_freq(target):
    d = f"{SRC}/{target}__{BINDER}"
    if not os.path.isdir(d):
        return None, None
    cifs = sorted(f for f in os.listdir(d) if f.endswith(".cif"))
    if not cifs:
        return None, None
    hits = defaultdict(int)
    names = {}
    n = 0
    for c in cifs:
        atoms = parse(f"{d}/{c}")
        A = np.array([a[3] for a in atoms if a[0] == "A"])
        Bres = defaultdict(list)
        for ch, rn, nm, xyz in atoms:
            if ch == "B":
                Bres[rn].append(xyz)
                names[rn] = nm
        if not len(A) or not Bres:
            continue
        n += 1
        for rn, pts in Bres.items():
            P = np.array(pts)
            d2 = ((P[:, None, :] - A[None, :, :]) ** 2).sum(-1).min()
            if d2 <= CUT ** 2:
                hits[rn] += 1
    if not n:
        return None, None
    return {rn: hits.get(rn, 0) / n for rn in names}, names


def main():
    freqs, names = {}, {}
    for t in TARGETS:
        f, nm = contact_freq(t)
        if f is None:
            log("%-7s 無結構，略過" % t)
            continue
        freqs[t] = f
        names.update(nm)
        log("%-7s 讀到 %d 個 binder 殘基，接觸率 > 0.5 的有 %d 個"
            % (t, len(f), sum(1 for v in f.values() if v > 0.5)))
    if "FOSL1" not in freqs or "MAFG" not in freqs:
        raise SystemExit("缺 FOSL1 或 MAFG 的結構，無法算選擇性")

    keep = [t for t in ("MAFG", "MAFK") if t in freqs]
    rows = []
    for rn in sorted(names):
        fo = freqs["FOSL1"].get(rn, 0.0)
        kp = max(freqs[t].get(rn, 0.0) for t in keep)
        rows.append({"resnum": rn, "resname": names[rn],
                     "freq_FOSL1": fo,
                     **{("freq_" + t): freqs[t].get(rn, 0.0) for t in freqs},
                     "keep_max": kp, "selectivity": fo - kp})
    rows.sort(key=lambda r: -r["selectivity"])

    import csv
    with open(f"{RES}/268_fosl1_contacts.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    log("\n=== 選擇性接觸分數最高的 %d 個殘基 ===" % N_MUT)
    log("%6s %8s %11s %11s %11s %12s"
        % ("殘基", "胺基酸", "FOSL1", "MAFG", "MAFK", "選擇性"))
    picked = []
    for r in rows[:N_MUT]:
        log("%6d %8s %11.2f %11.2f %11.2f %12.2f"
            % (r["resnum"], r["resname"], r["freq_FOSL1"],
               r.get("freq_MAFG", 0), r.get("freq_MAFK", 0), r["selectivity"]))
        picked.append(r)
    log("\n（選擇性 = freq(FOSL1) − max(freq(MAFG), freq(MAFK))；")
    log("  高分代表接觸 FOSL1 但不接觸要保留的兩個 target）")

    log("\n=== 另一端：接觸 MafG/MafK 最強、**不可動**的殘基 ===")
    for r in sorted(rows, key=lambda x: -x["keep_max"])[:6]:
        log("%6d %8s  保留端接觸 %.2f｜FOSL1 %.2f"
            % (r["resnum"], r["resname"], r["keep_max"], r["freq_FOSL1"]))

    json.dump({"cutoff_angstrom": CUT, "n_models_per_target": 20,
               "binder": BINDER, "targets": list(freqs),
               "picked_for_mutation": picked,
               "do_not_touch": sorted(rows, key=lambda x: -x["keep_max"])[:6]},
              open(f"{RES}/268_mutants.json", "w"), indent=2, ensure_ascii=False)
    log("\n→ results/268_fosl1_contacts.csv、268_mutants.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
