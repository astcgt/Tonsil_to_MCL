#!/usr/bin/env python
"""步驟 316：用已公開的 NRF2–MafG 共結晶校正 AF3 的方向判定。零新運算。

規則來自 `results/316_PREREGISTRATION.md`。

步驟 311 量出「天然平行、設計品反平行」，但它沒有外部已知答案可考那把尺。
本步驟把同一個公式套到 `7X5E`（NRF2–MafG ＋ CsMBE1 共結晶，含兩套獨立複本）上。
bZIP 的白胺酸拉鍊必然平行，所以**正確的尺必須判它平行**；判不出來就
`VOID_ruler_invalid`，而且 2.43 節與 311 的結論一併撤回（註冊裡已先寫下）。

用法：env/protdes/bin/python -I scripts/316_orientation_check.py
"""
# preflight-env: env/protdes
import glob
import importlib.util
import json
import os
import sys

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
PDB = f"{BASE}/data/structures/7x5e.pdb"
AF3_290 = "/var/tmp/af3_290/out"

# 7X5E 的兩套獨立異二聚體（標題與 COMPND 寫明 MAFG = A/E、NRF2 = B/F）
CRYSTAL_PAIRS = [("A", "B"), ("E", "F")]
SMAF = ["MAFG", "MAFK", "MAFF"]
NATURAL = "CTRLPOS_NRF2"
NEG = "CTRLNEG_scram"
DESIGNS = ["D1_best", "M_R70A"]
N_MIN = 20
BAND = 0.20                     # |cos| ≤ BAND 判 unclear（與 311 同帶寬）
TAIL = 30                       # 次要量：只取 C 端這麼多殘基


def log(*a):
    print("[316]", *a, flush=True)


def call(c):
    if not np.isfinite(c):
        return "nan"
    if c > BAND:
        return "parallel"
    if c < -BAND:
        return "antiparallel"
    return "unclear"


def cosang(u, v):
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu == 0 or nv == 0:
        return float("nan")
    return float(np.dot(u, v) / (nu * nv))


def chain_vec(ca, tail=None):
    """首尾 CA 的 N→C 向量；tail 不為 None 時只取 C 端 tail 個殘基。"""
    if len(ca) < 2:
        return None
    sub = ca[-tail:] if tail and len(ca) > tail else ca
    return sub[-1] - sub[0]


def read_pdb_ca():
    """固定欄位 PDB：13-16 原子名、22 鏈、23-26 殘基序號、31-54 座標。"""
    by = {}
    with open(PDB) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            try:
                resi = int(line[22:26])
                xyz = [float(line[30:38]), float(line[38:46]),
                       float(line[46:54])]
            except ValueError:
                continue
            by.setdefault(ch, {})[resi] = xyz
    return {c: np.asarray([d[k] for k in sorted(d)], dtype=float)
            for c, d in by.items()}


def read_cif_ca(path):
    """AF3 的 mmCIF ATOM 行有 **18** 欄（311 第一版寫 >= 21，於是全回 NaN）。

    欄位：3 = label_atom_id、6 = label_asym_id、8 = label_seq_id、
    10/11/12 = x/y/z。
    """
    by = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 18 or f[3] != "CA":
                continue
            try:
                resi = int(f[8])
                xyz = [float(f[10]), float(f[11]), float(f[12])]
            except (ValueError, IndexError):
                continue
            by.setdefault(f[6], {})[resi] = xyz
    return {c: np.asarray([d[k] for k in sorted(d)], dtype=float)
            for c, d in by.items()}


def af3_cell(name):
    """回傳 (逐樣本主要 cos, 逐樣本次要 cos)。"""
    ds = sorted([d for d in glob.glob(f"{AF3_290}/{name}/*") if os.path.isdir(d)],
                key=os.path.getmtime, reverse=True)
    prim, sec = [], []
    for d in ds:
        for cif in sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif")):
            ca = read_cif_ca(cif)
            if "A" not in ca or "B" not in ca:
                continue
            a, b = ca["A"], ca["B"]
            va, vb = chain_vec(a), chain_vec(b)
            if va is None or vb is None:
                continue
            prim.append(cosang(va, vb))
            ta, tb = chain_vec(a, TAIL), chain_vec(b, TAIL)
            if ta is not None and tb is not None:
                sec.append(cosang(ta, tb))
        if len(prim) >= N_MIN:
            break
    return np.asarray(prim), np.asarray(sec)


_sp6 = importlib.util.spec_from_file_location(
    "_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = importlib.util.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def shape(v):
    """沿用 `scripts/306_gate_validator.py` 的 `shape()`，**不要自己再寫一份**。

    原本這裡自己算 sd 與最大間隔，於是結論稽核引用的 `主群 sd` 與
    `間隔／主群 sd` 在輸出檔裡查不到（A10 抓到）。改成呼叫 306，
    順便讓 V3 的判定與修正後的統計量一致。
    """
    v = np.asarray([x for x in v if np.isfinite(x)], dtype=float)
    if len(v) < 3:
        return {"sd": float("nan"), "max_gap": float("nan"),
                "main_sd": float("nan"), "gap_over_main_sd": float("nan"),
                "gap_crit_95": float("nan"), "suspected_multimodal": False}
    return _m306.shape(v)


def main():
    out = {"prereg": "results/316_PREREGISTRATION.md",
           "zero_new_compute": True,
           "method": ("兩條蛋白質鏈各取首尾 CA 的 N→C 向量，算夾角餘弦；"
                      "正 = 平行、負 = 反平行、|cos| ≤ %.2f = unclear" % BAND),
           "band": BAND, "crystal": PDB, "crystal_rows": [],
           "af3_rows": []}

    if not os.path.exists(PDB):
        sys.exit("[316] 找不到共結晶 %s" % PDB)
    ca = read_pdb_ca()
    log("共結晶 %s：鏈 %s" % (os.path.basename(PDB),
                             " ".join("%s(%d CA)" % (c, len(v))
                                      for c, v in sorted(ca.items()))))

    # --- G1 外部已知答案：兩套複本都必須判平行 ---
    g1_bad = []
    for m, n in CRYSTAL_PAIRS:
        if m not in ca or n not in ca:
            g1_bad.append("缺鏈 %s/%s" % (m, n))
            continue
        cp = cosang(chain_vec(ca[m]), chain_vec(ca[n]))
        cs = cosang(chain_vec(ca[m], TAIL), chain_vec(ca[n], TAIL))
        row = {"copy": "%s-%s" % (m, n), "n_ca": [len(ca[m]), len(ca[n])],
               "cos_primary": cp, "call_primary": call(cp),
               "cos_zipper_tail": cs, "call_zipper_tail": call(cs)}
        out["crystal_rows"].append(row)
        log("  G1 複本 %s-%s：主要 cos %+.3f → %s｜C 端 %d 殘基 cos %+.3f → %s"
            % (m, n, cp, call(cp), TAIL, cs, call(cs)))
        if call(cp) != "parallel":
            g1_bad.append("複本 %s-%s 判為 %s" % (m, n, call(cp)))
    out["G1_crystal_parallel"] = {"pass": bool(not g1_bad), "problems": g1_bad}

    def write(rc):
        json.dump(out, open(f"{RES}/316_orientation_check.json", "w"),
                  indent=2, ensure_ascii=False)
        return rc

    if g1_bad:
        out["verdict"] = {"call": "VOID_ruler_invalid", "problems": g1_bad,
                          "action": ("依預先註冊，2.43 節與步驟 311 的結論一併撤回")}
        log("*** 判定：VOID_ruler_invalid —— %s ***" % "；".join(g1_bad))
        log("依註冊：2.43 節與 311 的結論要撤回")
        return write(1)
    log("G1 過：兩套獨立複本都判為平行，這把尺在外部已知答案上成立")

    # --- G2／G3／H1：AF3 的既有 44 格 ---
    want = [NATURAL, NEG] + DESIGNS
    missing = []
    for t in SMAF:
        for b in want:
            name = f"{t}__{b}"
            prim, sec = af3_cell(name)
            if len(prim) < N_MIN:
                missing.append("%s(%d)" % (name, len(prim)))
                continue
            sh = shape(prim)
            sd, gap = sh["sd"], sh["max_gap"]
            med = float(np.median(prim))
            out["af3_rows"].append(
                {"target": t, "binder": b, "n_samples": int(len(prim)),
                 "cos_median": med, "call": call(med),
                 "cos_mean": float(np.mean(prim)), "sd": sd, "max_gap": gap,
                 "main_sd": sh["main_sd"],
                 "gap_over_main_sd": sh["gap_over_main_sd"],
                 "gap_crit_95": sh["gap_crit_95"],
                 "multimodal": bool(sh["suspected_multimodal"]),
                 "cos_zipper_tail_median": (float(np.median(sec))
                                            if len(sec) else float("nan")),
                 "n_antiparallel": int(np.sum(prim < -BAND)),
                 "n_parallel": int(np.sum(prim > BAND))})
    out["coverage"] = {"expected": len(SMAF) * len(want),
                       "got": len(out["af3_rows"]), "missing": missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** 判定：VOID_incomplete（%s）***" % "、".join(missing))
        return write(1)

    import pandas as pd
    df = pd.DataFrame(out["af3_rows"])
    df.to_csv(f"{RES}/316_orientation_check.csv", index=False)
    log("\nAF3 的 44 格子集（中位 cos，%d 樣本／格）：" % N_MIN)
    for b in want:
        s = df[df.binder == b]
        log("  %-14s %s" % (b, "  ".join(
            "%s %+.3f(%s)" % (r.target, r.cos_median, r.call)
            for r in s.itertuples())))

    nat = df[df.binder == NATURAL]
    g2_bad = [r.target for r in nat.itertuples() if r.call != "parallel"]
    out["G2_af3_natural_parallel"] = {"pass": bool(not g2_bad),
                                      "failed_targets": g2_bad}
    if g2_bad:
        out["verdict"] = {"call": "af3_disagrees_with_crystal",
                          "failed_targets": g2_bad,
                          "note": ("尺是對的，但 AF3 在這個系統上重現不出共結晶的"
                                   "幾何，所以 311 對設計品的判定不能用")}
        log("*** 判定：af3_disagrees_with_crystal（%s）***" % g2_bad)
        return write(1)
    log("G2 過：AF3 對天然 NRF2–MafG 也判平行，與共結晶一致")

    h1 = {}
    for b in DESIGNS:
        s = df[df.binder == b]
        h1[b] = {"calls": {r.target: r.call for r in s.itertuples()},
                 "all_antiparallel": bool(all(r.call == "antiparallel"
                                              for r in s.itertuples()))}
    out["H1_designs_antiparallel"] = {
        "rows": h1,
        "disclosure": ("這一條在步驟 311 已經看過數字，不是盲的；"
                       "本步驟的新資訊在 G1 與 G2")}
    neg = df[df.binder == NEG]
    out["negative_control"] = {r.target: r.call for r in neg.itertuples()}
    log("H1 設計品：%s" % "；".join(
        "%s %s" % (b, "三個小 MAF 全反平行" if v["all_antiparallel"] else v["calls"])
        for b, v in h1.items()))
    log("陰性對照（打亂序列）：%s —— 若它也是平行，"
        "反平行就不是『只要是設計序列就會發生』" % out["negative_control"])

    mm = df[df.multimodal]
    out["V3_shape"] = {
        "statistic": "最大間隔 ÷ 主群 sd，臨界值按 n 由模擬給出（306 的 shape()）",
        "multimodal_cells": mm[["target", "binder", "sd", "main_sd",
                                "gap_over_main_sd", "gap_crit_95"]]
        .to_dict("records")}
    if len(mm):
        log("V3 提醒：%d 格疑似多峰，那些格只看正負號與中位數" % len(mm))

    out["verdict"] = {"call": "ruler_validated",
                      "G1_pass": True, "G2_pass": True,
                      "H1_all_antiparallel": {b: v["all_antiparallel"]
                                              for b, v in h1.items()}}
    log("\n*** 判定：ruler_validated ***")
    log("提醒：結論要先寫 results/316_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
