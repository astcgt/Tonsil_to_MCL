#!/usr/bin/env python
"""步驟 334：我們的黏合劑有沒有把 MafG 的離胺酸遮住。

規則來自 `results/334_PREREGISTRATION.md`。**零新運算**，用既有產物。

**為什麼換這個量**：2.40–2.57 共八步、兩次撤回都在「保留率」這個讀出上反覆，
而 2025 的文獻說 binding epitope 才是 bioPROTAC 效率的關鍵決定因素、
有效降解需要標的上特定的離胺酸被泛素化，而且**融合構築的降解速率與未融合
黏合劑之間沒有相關**。所以本支問文獻指出的必要條件：標的的離胺酸還可不可及。

**刻意不設距離門檻**：RING E3 沒有固定的距離限制（可動的 RING，
cullin-RING 系統裡 E2 活性位點離受質 >30 Å），發明一個會落入第 180 列那類錯誤。
**而且 SPOP 的催化中心（CUL3–RBX1）根本不在我們的模型裡** ——
這個不對稱保留率看不到，本支把它寫出來。

用法：
    env/protdes/bin/python -I scripts/334_target_lysines.py --verify_only
    env/protdes/bin/python -I scripts/334_target_lysines.py

結束碼：0 正常；1 守門判定作廢；2 非預期例外。
"""
# preflight-env: env/protdes
import argparse
import copy
import glob
import json
import os
import sys
import traceback
import warnings

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
BACKBONE = {"N", "CA", "C", "O", "OXT"}
N_PER_CELL = 20
IFACE_CUTOFF = 5.0          # MafG 側界面的幾何定義：任一原子距鏈 B < 5 Å
RETAIN_CUTOFFS = (0.25, 0.50, 0.75)   # H1 的三個切點，讓切點的選擇可見
G1_MAX_P = 0.01             # 界面 vs 非界面的 Mann-Whitney 門檻
ZIPPER_FROM = 50            # 白胺酸拉鍊區的起點（描述性分組用）

# 五個複合體條件（單獨態由每個樣本自己的鏈 A 現算，所以分母不吃批次效應）
CELLS = [
    ("parent_binder", "/var/tmp/af3_290/out", "MAFG__M_R70A",
     "MafG ＋ 母體黏合劑（步驟 290）"),
    ("spop_notmpl", "/var/tmp/af3_314/out", "MAFG__S1_SPOP",
     "MafG ＋ SPOP 融合、無 template（步驟 314）"),
    ("rnf4_notmpl", "/var/tmp/af3_297/out", "MAFG__F2_RING_NLS",
     "MafG ＋ RNF4 融合、無 template（步驟 297）"),
    ("spop_tmpl", "/var/tmp/af3_327/out", "P1_MAFG",
     "MafG ＋ SPOP 融合、加 template（步驟 327）"),
    ("rnf4_tmpl", "/var/tmp/af3_328/out", "Q_RNF4_MAFG",
     "MafG ＋ RNF4 融合、加 template（步驟 328）"),
]


def log(*a):
    print("[334]", *a, flush=True)


def cifs_of(root, cell):
    out = []
    for d in sorted(glob.glob(f"{root}/{cell}/*")):
        if os.path.isdir(d):
            out += sorted(glob.glob(f"{d}/seed-*_sample-*/*_model.cif"))
    return out


def per_sample(cif, sr, parser):
    """回傳這個樣本的：每個 MafG 殘基的側鏈 SASA（複合 / 單獨）、界面標記、離胺酸距離。"""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = parser.get_structure("m", cif)[0]
    if "A" not in st or "B" not in st:
        return None

    def sc_sasa(chain):
        return {r.id[1]: float(sum(a.sasa for a in r
                                   if a.get_id() not in BACKBONE))
                for r in chain}

    sr.compute(st, level="A")
    bound = sc_sasa(st["A"])
    alone_st = copy.deepcopy(st["A"])
    sr.compute(alone_st, level="A")
    free = sc_sasa(alone_st)

    bname = {r.id[1]: r.get_resname() for r in st["A"]}
    bxyz = np.array([a.coord for r in st["B"] for a in r], dtype=float)
    # 模組／黏合劑的原子（由鏈 B 的殘基編號切；黏合劑在 1..90 或位移後）
    out_res = {}
    for r in st["A"]:
        atoms = np.array([a.coord for a in r], dtype=float)
        d = float(np.sqrt(((atoms[:, None, :] - bxyz[None, :, :]) ** 2)
                          .sum(-1)).min()) if len(bxyz) else float("inf")
        out_res[r.id[1]] = {"resname": bname[r.id[1]],
                            "sasa_bound": bound.get(r.id[1], 0.0),
                            "sasa_free": free.get(r.id[1], 0.0),
                            "min_dist_to_B": d}
    # 鋅（若有）
    zn = [a.coord for ch in st for r in ch for a in r
          if a.element == "ZN" or r.get_resname() == "ZN"]
    for k, v in out_res.items():
        if v["resname"] == "LYS" and zn:
            nz = None
            for r in st["A"]:
                if r.id[1] == k:
                    nz = [a.coord for a in r if a.get_id() == "NZ"]
            if nz:
                v["min_dist_nz_to_zn"] = float(min(
                    np.linalg.norm(np.array(nz[0]) - np.array(z)) for z in zn))
    return out_res


def verify():
    missing = []
    for key, root, cell, label in CELLS:
        n = len(cifs_of(root, cell))
        log("  %-14s %-46s %2d 樣本" % (key, label, n))
        if n < N_PER_CELL:
            missing.append("%s（%d/%d）" % (key, n, N_PER_CELL))
    if missing:
        raise SystemExit("[334] 樣本不足：%s → 不跑" % "、".join(missing))
    log("G0 過：五個條件各 %d 樣本（單獨態由每個樣本的鏈 A 現算）" % N_PER_CELL)


def judge(outstem):
    from Bio.PDB.MMCIFParser import MMCIFParser
    from Bio.PDB.SASA import ShrakeRupley
    from scipy.stats import mannwhitneyu
    verify()
    sr, parser = ShrakeRupley(), MMCIFParser(QUIET=True)
    out = {"prereg": "results/334_PREREGISTRATION.md", "new_compute": False,
           "question": ("我們的黏合劑有沒有把 MafG 的離胺酸遮住 —— "
                        "文獻指出的必要條件，而保留率那個讀出看不到"),
           "no_distance_threshold_because": (
               "RING E3 沒有固定的距離限制（可動的 RING；cullin-RING 系統裡 "
               "E2 活性位點離受質 >30 Å），發明一個會落入第 180 列那類錯誤"),
           "spop_caveat": ("SPOP 是受質接頭不是催化型 E3，其催化中心需要 "
                           "CUL3–RBX1，**不在本批任何模型裡**；所以「夠不夠得到」"
                           "對 SPOP 用這批模型無法回答"),
           "retain_cutoffs": list(RETAIN_CUTOFFS), "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2,
                  ensure_ascii=False, default=str)
        return rc

    per_cond, lys_sets = {}, {}
    for key, root, cell, label in CELLS:
        samples = []
        for cif in cifs_of(root, cell)[:N_PER_CELL]:
            r = per_sample(cif, sr, parser)
            if r:
                samples.append(r)
        if len(samples) < N_PER_CELL:
            out["verdict"] = {"call": "VOID_incomplete", "cell": key,
                              "got": len(samples)}
            log("*** VOID_incomplete：%s 只有 %d 個可用樣本 ***" % (key, len(samples)))
            return write(1)
        per_cond[key] = samples
        lys_sets[key] = tuple(sorted(k for k, v in samples[0].items()
                                     if v["resname"] == "LYS"))
        log("  %-14s %d 樣本｜離胺酸 %s" % (key, len(samples), list(lys_sets[key])))

    # --- G3 離胺酸集合一致 ---
    uniq = set(lys_sets.values())
    out["gates"]["G3_lysine_set"] = {"per_condition": {k: list(v) for k, v in lys_sets.items()},
                                     "pass": len(uniq) == 1}
    if len(uniq) != 1:
        out["verdict"] = {"call": "VOID_lysine_set_mismatch"}
        log("*** VOID_lysine_set_mismatch ***")
        return write(1)
    LYS = list(next(iter(uniq)))
    log("G3 過：五個條件認出同一組 %d 個離胺酸 %s" % (len(LYS), LYS))

    # --- G4 單獨態非退化 ---
    free_mean = {k: float(np.mean([s[k]["sasa_free"] for s in per_cond["parent_binder"]]))
                 for k in LYS}
    zero = [k for k, v in free_mean.items() if v <= 0]
    out["gates"]["G4_free_state_nondegenerate"] = {
        "free_sasa_mean": free_mean, "zero": zero, "pass": not zero}
    if zero:
        log("G4：單獨態 SASA 為 0 的離胺酸 %s → 排除" % zero)
        LYS = [k for k in LYS if k not in zero]

    # --- G1 量測抓得到已知遮蔽（可失敗的對照）---
    s0 = per_cond["parent_binder"]
    iface, non = [], []
    for res in s0[0]:
        rets = []
        for s in s0:
            f = s[res]["sasa_free"]
            if f > 0:
                rets.append(s[res]["sasa_bound"] / f)
        if not rets:
            continue
        m = float(np.mean(rets))
        d = float(np.mean([s[res]["min_dist_to_B"] for s in s0]))
        (iface if d < IFACE_CUTOFF else non).append(m)
    u, p = mannwhitneyu(iface, non, alternative="less")
    # 對照分布的形狀也存檔：稽核的 A5 要引用 sd 與最大相鄰間隔，而
    # 「臨時在 shell 裡算、不存檔」正是本專案踩過兩次的「憑印象填數字」來源。
    import importlib.util as _iu
    _s6 = _iu.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
    _m306 = _iu.module_from_spec(_s6)
    try:
        _s6.loader.exec_module(_m306)
    except SystemExit:
        pass
    _sh = _m306.shape(np.asarray(sorted(non), float))
    ok1 = bool(np.median(iface) < np.median(non) and p < G1_MAX_P)
    out["gates"]["G1_sasa_detects_occlusion"] = {
        "n_interface": len(iface), "n_non_interface": len(non),
        "median_interface": float(np.median(iface)),
        "median_non_interface": float(np.median(non)),
        "mannwhitney_p": float(p), "max_p": G1_MAX_P, "pass": ok1,
        "reference_shape": {
            "sd": _sh["sd"], "max_gap": _sh["max_gap"],
            "main_sd": _sh["main_sd"],
            "gap_over_main_sd": _sh["gap_over_main_sd"],
            "gap_crit_95": _sh["gap_crit_95"],
            "multimodal": bool(_sh["suspected_multimodal"]),
            "range": float(np.ptp(non)), "min": float(np.min(non)),
            "max": float(np.max(non)),
            "note": ("非界面殘基的保留率。**強多峰**（多數恰好 1.0000），"
                     "所以不以 sd 當尺度，改用中位數對比")},
        "why": "連已知的界面遮蔽都抓不到的話，離胺酸上的讀數不可信"}
    log("G1 量測對照：界面殘基保留率中位 %.4f（n=%d）vs 非界面 %.4f（n=%d），"
        "Mann-Whitney p = %.3g → %s"
        % (np.median(iface), len(iface), np.median(non), len(non), p,
           "過" if ok1 else "**不過**"))
    if not ok1:
        out["verdict"] = {"call": "VOID_sasa_cannot_detect_occlusion"}
        log("*** 判定：VOID_sasa_cannot_detect_occlusion —— 整步不解讀 ***")
        return write(1)

    # --- H1–H4 ---
    rows = []
    for key, _r, _c, label in CELLS:
        for k in LYS:
            rets = [s[k]["sasa_bound"] / s[k]["sasa_free"]
                    for s in per_cond[key] if s[k]["sasa_free"] > 0]
            dB = [s[k]["min_dist_to_B"] for s in per_cond[key]]
            dz = [s[k]["min_dist_nz_to_zn"] for s in per_cond[key]
                  if "min_dist_nz_to_zn" in s[k]]
            rows.append({
                "condition": key, "label": label, "lysine": k,
                "region": ("zipper" if k >= ZIPPER_FROM else "basic"),
                "retain_mean": float(np.mean(rets)) if rets else float("nan"),
                "retain_sd": (float(np.std(rets, ddof=1)) if len(rets) > 1
                              else float("nan")),
                "sasa_free_mean": float(np.mean([s[k]["sasa_free"]
                                                 for s in per_cond[key]])),
                "sasa_bound_mean": float(np.mean([s[k]["sasa_bound"]
                                                  for s in per_cond[key]])),
                "min_dist_to_B_mean": float(np.mean(dB)),
                "min_dist_nz_to_zn_mean": (float(np.mean(dz)) if dz else None),
                "n": len(rets)})
    out["rows"] = rows
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)

    log("\n每個條件下「仍可及」的離胺酸個數（三個切點，讓切點可見）：")
    h1 = {}
    for key, _r, _c, label in CELLS:
        sub = df[df.condition == key]
        counts = {("ge_%.2f" % c): int((sub.retain_mean >= c).sum())
                  for c in RETAIN_CUTOFFS}
        h1[key] = {"label": label, "counts": counts,
                   "mean_retain": float(sub.retain_mean.mean()),
                   "per_lysine": {int(r.lysine): round(float(r.retain_mean), 4)
                                  for r in sub.itertuples()}}
        log("  %-46s ≥25%%:%2d  ≥50%%:%2d  ≥75%%:%2d  ｜平均保留 %.4f"
            % (label, counts["ge_0.25"], counts["ge_0.50"], counts["ge_0.75"],
               sub.retain_mean.mean()))
    out["H1_accessible_counts"] = h1
    out["H1_literature_reference"] = (
        "文獻在 eGFP 上需要四個特定離胺酸被泛素化 —— 那是**參照不是門檻**")

    zip_, bas = df[df.region == "zipper"], df[df.region == "basic"]
    uz, pz = mannwhitneyu(zip_.retain_mean.dropna(), bas.retain_mean.dropna(),
                          alternative="less")
    out["H4_zipper_vs_basic"] = {
        "zipper_lysines": sorted(set(zip_.lysine)),
        "basic_lysines": sorted(set(bas.lysine)),
        "median_zipper": float(zip_.retain_mean.median()),
        "median_basic": float(bas.retain_mean.median()),
        "mannwhitney_p": float(pz),
        "zipper_more_occluded": bool(zip_.retain_mean.median()
                                     < bas.retain_mean.median())}
    log("\nH4 拉鍊區（%s）中位保留 %.4f vs 鹼性區（%s）%.4f，p = %.3g"
        % (sorted(set(zip_.lysine)), zip_.retain_mean.median(),
           sorted(set(bas.lysine)), bas.retain_mean.median(), pz))

    base_m = h1["parent_binder"]["mean_retain"]
    out["H2_fusion_adds_occlusion"] = {
        k: {"mean_retain": h1[k]["mean_retain"],
            "delta_vs_parent": h1[k]["mean_retain"] - base_m}
        for k in ("spop_notmpl", "rnf4_notmpl")}
    out["H3_template_changes_occlusion"] = {
        "spop": h1["spop_tmpl"]["mean_retain"] - h1["spop_notmpl"]["mean_retain"],
        "rnf4": h1["rnf4_tmpl"]["mean_retain"] - h1["rnf4_notmpl"]["mean_retain"]}
    out["V7_scale"] = {
        "effect": float(1.0 - h1["parent_binder"]["mean_retain"]),
        "what": "母體黏合劑讓 MafG 離胺酸平均失去的可及性比例",
        "known_detectable": 39.1 - 1.4,
        "known_detectable_what": "步驟 320 實測的界面埋藏差（39.1 對 1.4 Å²）",
        "note": ("本效應是無量綱比例、已知可偵測效應是 Å²，兩者量綱不同，"
                 "所以不給比值；改用 G1 的對照（界面 vs 非界面中位差）當尺度")}
    out["V7_scale"]["g1_contrast"] = {
        "median_interface": out["gates"]["G1_sasa_detects_occlusion"]["median_interface"],
        "median_non_interface": out["gates"]["G1_sasa_detects_occlusion"]["median_non_interface"]}

    n50 = h1["parent_binder"]["counts"]["ge_0.50"]
    out["verdict"] = {
        "call": ("lysines_remain_accessible" if n50 >= 4
                 else "binder_occludes_most_lysines"),
        "n_accessible_ge50_with_parent_binder": n50,
        "meaning": (("母體黏合劑之下仍有 %d 個 MafG 離胺酸保留 ≥50%% 的可及性，"
                     "達到文獻在 eGFP 上的參照數（4）" % n50) if n50 >= 4
                    else ("母體黏合劑之下只剩 %d 個 MafG 離胺酸保留 ≥50%% 的"
                          "可及性，低於文獻在 eGFP 上的參照數（4）" % n50)),
        "not_sufficient": "可及是必要條件不是充分條件（見註冊第 9 節）"}
    log("\n判定：%s" % out["verdict"]["call"])
    log("\n*** 還沒完 —— 要寫 results/334_CONCLUSION_AUDIT.md 並通過 "
        "scripts/313_conclusion_audit.py --check 才可以把結論說出去 ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    return judge(f"{RES}/334_target_lysines")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        sys.exit(2)
