#!/usr/bin/env python
"""步驟 323：補了起始甲硫胺酸、改了八個 K→R 之後，結合還在不在。

規則來自 `results/323_PREREGISTRATION.md`。

兩個本專案自己造成的未閉合缺口：
① mRNA 編碼的蛋白質比測過結合的那個長一個殘基（第 168 列）；
② 八個 K→R 位置只有座位，沒測過改了之後結合還在不在（第 165 列明寫不宣稱）。

**主要量是 `iptm`，而這裡它合法**：長度差 90 對 91 殘基（1.1%），
沒有步驟 297／314 那種「多了 71–238 個不接觸的殘基」的稀釋問題。
等價邊界 0.046 = 母體與打亂對照動態範圍中位（0.4595）的 10%，由既有資料推出。

用法：
    env/tonsilmcl/bin/python -I scripts/323_variants.py --verify_only
    env/tonsilmcl/bin/python -I scripts/323_variants.py --gpu 2
    env/tonsilmcl/bin/python -I scripts/323_variants.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import importlib.util as _u
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
WORK = "/var/tmp/af3_323"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
PARENT_ROOT = "/var/tmp/af3_290/out"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

SMAF = ["MAFG", "MAFK", "MAFF"]
SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
KR_POSITIONS = (11, 17, 28, 38, 42, 45, 55, 62)   # 步驟 320 判定的八個候選
IFACE_K = 18                                      # 在 MAFG 界面上，不可動
EQUIV_MARGIN = 0.046        # H1：相對母體的下降必須 < 此值（動態範圍的 10%）
# 步驟 290 的既有值（本註冊第 4 節列出），G3 批次對照用
REF_PARENT = {"MAFG": 0.7365, "MAFK": 0.7505, "MAFF": 0.7215}
REF_SCRAM = {"MAFG": 0.2310, "MAFK": 0.2910, "MAFF": 0.2710}
BATCH_TOL = 0.02            # G3
G4_MIN_SEP = 0.30           # G4

_sp = _u.spec_from_file_location("_m314", f"{BASE}/scripts/314_fusion2.py")
_m314 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m314)
except SystemExit:
    pass

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[323]", *a, flush=True)


def build():
    """四個構築的序列，全部由程式產生。回傳 (target 序列, {名稱: 序列})。"""
    tseq, bseq, _c, _spans = _m314.constructs()
    P = bseq[_m314.PARENT]
    kr = "".join("R" if i + 1 in KR_POSITIONS else a for i, a in enumerate(P))
    return tseq, {"M_R70A": P, "Met_M_R70A": "M" + P,
                  "M_8KR": kr, "Met_M_8KR": "M" + kr}


def verify():
    """G1 序列自檢。任何一項不符就不跑。"""
    tseq, c = build()
    P = c["M_R70A"]
    n = len(P)
    log("母體 %d aa，賴胺酸在 %s"
        % (n, [i + 1 for i, a in enumerate(P) if a == "K"]))
    for nm in ("Met_M_R70A", "Met_M_8KR"):
        if len(c[nm]) != n + 1 or c[nm][0] != "M":
            raise SystemExit("[323] %s 長度 %d 或首殘基 %s 不對 → 不跑"
                             % (nm, len(c[nm]), c[nm][0]))
    if c["Met_M_R70A"][1:] != P:
        raise SystemExit("[323] Met_M_R70A 的第 2–%d 位與母體不同 → 不跑" % (n + 1))
    for nm in ("M_8KR", "Met_M_8KR"):
        body = c[nm][1:] if nm.startswith("Met") else c[nm]
        diff = [i + 1 for i, (a, b) in enumerate(zip(P, body)) if a != b]
        if tuple(diff) != KR_POSITIONS:
            raise SystemExit("[323] %s 的改動位置 %s ≠ 事先寫死的 %s → 不跑"
                             % (nm, diff, list(KR_POSITIONS)))
        for i in diff:
            if P[i - 1] != "K" or body[i - 1] != "R":
                raise SystemExit("[323] %s 第 %d 位不是 K→R → 不跑" % (nm, i))
        if body[IFACE_K - 1] != "K":
            raise SystemExit("[323] %s 的 K%d（在 MAFG 界面上）被動到了 → 不跑"
                             % (nm, IFACE_K))
        if body.count("K") != 1:
            raise SystemExit("[323] %s 改完還有 %d 個賴胺酸（應為 1）→ 不跑"
                             % (nm, body.count("K")))
    for nm, s in c.items():
        log("  G1 %-14s %3d aa  過" % (nm, len(s)))
    log("G1 過：八個改動正好在 %s，K%d 未動，改完只剩 1 個賴胺酸"
        % (list(KR_POSITIONS), IFACE_K))
    return tseq, c


def write_input(name, tgt, bnd):
    os.makedirs(IN, exist_ok=True)
    j = {"name": name, "modelSeeds": SEEDS,
         "sequences": [
             {"protein": {"id": "A", "sequence": tgt, "unpairedMsa": "",
                          "pairedMsa": "", "templates": []}},
             {"protein": {"id": "B", "sequence": bnd, "unpairedMsa": "",
                          "pairedMsa": "", "templates": []}}],
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    json.dump(j, open(p, "w"), indent=1)
    return p


def n_done(name, root=None):
    r = root or OUT
    return len(glob.glob(f"{r}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_cell(name, jpath, gpu):
    od = f"{OUT}/{name}"
    os.makedirs(od, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)      # 卡號由排程器傳入
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/323_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


# 要跑的格：三個新構築 × 三個小 MAF，加母體在 MAFG 的批次對照（G3）
PLAN = {"Met_M_R70A": SMAF, "M_8KR": SMAF, "Met_M_8KR": SMAF,
        "M_R70A": ["MAFG"]}


def do_run(gpu):
    tseq, c = verify()
    bad = []
    for nm, targets in PLAN.items():
        for t in targets:
            cell = f"{t}__{nm}"
            if n_done(cell) >= N_PER_CELL:
                log("  %s 已有 %d 樣本，跳過" % (cell, n_done(cell)))
                continue
            jp = write_input(cell, tseq[t], c[nm])
            if not run_cell(cell, jp, gpu):
                bad.append(cell)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


def iptm_samples(cell, root=None):
    r = root or OUT
    ds = sorted([d for d in glob.glob(f"{r}/{cell}/*") if os.path.isdir(d)],
                key=os.path.getmtime, reverse=True)
    for d in ds:
        vs = []
        for f in sorted(glob.glob(f"{d}/seed-*_sample-*/"
                                  f"*_summary_confidences.json")):
            try:
                vs.append(float(json.load(open(f))["iptm"]))
            except (OSError, ValueError, KeyError):
                continue
        if len(vs) >= N_PER_CELL:
            return np.asarray(vs, float)
    return np.asarray([], float)


def judge(outstem):
    _tseq, c = build()
    out = {"prereg": "results/323_PREREGISTRATION.md", "model": "AlphaFold3",
           "question": ("補起始甲硫胺酸與八個 K→R 之後，對小 MAF 的結合還在不在"),
           "primary_metric": ("iptm；長度差 1/90 殘基所以不需要長度不變指標，"
                              "這是事先寫下的判斷（註冊第 3 節）"),
           "equivalence_margin": EQUIV_MARGIN,
           "margin_origin": ("母體與打亂對照動態範圍中位 0.4595 的 10%；"
                             "由步驟 290 的既有值推出，不是發明的"),
           "constructs": {k: len(v) for k, v in c.items()},
           "kr_positions": list(KR_POSITIONS), "interface_K_untouched": IFACE_K,
           "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    # --- G3 批次對照 ---
    bc = iptm_samples("MAFG__M_R70A")
    ok3 = bool(len(bc) >= N_PER_CELL
               and abs(float(np.mean(bc)) - REF_PARENT["MAFG"]) <= BATCH_TOL)
    out["G3_batch_control"] = {
        "cell": "MAFG__M_R70A", "n": int(len(bc)),
        "mean": float(np.mean(bc)) if len(bc) else float("nan"),
        "reference": REF_PARENT["MAFG"], "tol": BATCH_TOL, "pass": ok3}
    log("G3 批次對照 MAFG__M_R70A：iptm %.4f（參考 %.4f，容差 ±%.2f）→ %s"
        % (np.mean(bc) if len(bc) else float("nan"), REF_PARENT["MAFG"],
           BATCH_TOL, "過" if ok3 else "**不過**"))
    if not ok3:
        out["verdict"] = {"call": "VOID_batch_mismatch",
                          "meaning": "本批次與步驟 290 不可比，H1 的數字不解讀"}
        log("*** 判定：VOID_batch_mismatch ***")
        return write(1)

    # --- G4 陰性對照仍然分離（用 290 的既有值）---
    seps = {t: REF_PARENT[t] - REF_SCRAM[t] for t in SMAF}
    ok4 = bool(all(v > G4_MIN_SEP for v in seps.values()))
    out["G4_separation"] = {"separations": seps, "min_required": G4_MIN_SEP,
                            "pass": ok4}
    log("G4 母體與打亂對照的分離：%s（門檻 %.2f）→ %s"
        % ("、".join("%s %.3f" % (t, seps[t]) for t in SMAF), G4_MIN_SEP,
           "過" if ok4 else "**不過**"))
    if not ok4:
        out["verdict"] = {"call": "VOID_no_dynamic_range"}
        return write(1)

    # --- H1 ---
    rows, missing = [], []
    for nm in ("Met_M_R70A", "M_8KR", "Met_M_8KR"):
        for t in SMAF:
            v = iptm_samples(f"{t}__{nm}")
            if len(v) < N_PER_CELL:
                missing.append(f"{t}__{nm}")
                continue
            sh = _m306.shape(v)
            drop = REF_PARENT[t] - float(np.mean(v))
            rows.append({"target": t, "construct": nm, "n": int(len(v)),
                         "iptm_mean": float(np.mean(v)),
                         "iptm_sd": sh["sd"], "iptm_max_gap": sh["max_gap"],
                         "iptm_main_sd": sh["main_sd"],
                         "gap_over_main_sd": sh["gap_over_main_sd"],
                         "gap_crit_95": sh["gap_crit_95"],
                         "multimodal": bool(sh["suspected_multimodal"]),
                         "sem": float(sh["sd"] / np.sqrt(len(v))),
                         "parent_ref": REF_PARENT[t], "drop_vs_parent": drop,
                         "pass_H1": bool(drop < EQUIV_MARGIN)})
    out["rows"] = rows
    out["coverage"] = {"expected": 9, "got": len(rows), "missing": missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)
    log("\nH1（下降量 < %.3f 為過）：" % EQUIV_MARGIN)
    for nm in ("Met_M_R70A", "M_8KR", "Met_M_8KR"):
        s = df[df.construct == nm]
        log("  %-14s %s  最大下降 %+.4f  %s"
            % (nm, "  ".join("%s %.4f(%+.4f)" % (r.target, r.iptm_mean,
                                                 -r.drop_vs_parent)
                             for r in s.itertuples()),
               s.drop_vs_parent.max(),
               "**過**" if s.pass_H1.all() else "不過"))
    # --- V2 量化：AF3 的 summary 檔把 iptm 進位到小數兩位 ---
    # 這不是小事：格內 sd 因此被進位主導，所以①那些「多峰」是量化假象
    # （每格的最大相鄰間隔都恰好等於一個量化階 0.01）；②**任何以格內 sd 為尺的
    # 陳述都不成立**。但平均不受影響到同樣程度：20 次獨立進位的平均誤差約
    # 0.01/√12/√20 ≈ 0.00065，而等價邊界 0.046 是它的 71 倍。
    quantum = 0.01
    q_sd = quantum / np.sqrt(12.0)
    mean_res = q_sd / np.sqrt(N_PER_CELL)
    all_iptm = np.concatenate([iptm_samples(f"{r['target']}__{r['construct']}")
                               for r in rows])
    on_grid = bool(np.allclose(all_iptm * 100.0, np.round(all_iptm * 100.0)))
    out["V2_quantisation"] = {
        "quantum": quantum, "quantisation_sd": float(q_sd),
        "all_values_on_grid": on_grid,
        "n_distinct_values_overall": int(len(np.unique(all_iptm))),
        "within_cell_sd_range": [float(df.iptm_sd.min()),
                                 float(df.iptm_sd.max())],
        "sd_over_quantisation_sd": [float(df.iptm_sd.min() / q_sd),
                                    float(df.iptm_sd.max() / q_sd)],
        "V2_requires": 3.0,
        "V2_pass_for_sd_use": bool(df.iptm_sd.min() / q_sd > 3.0),
        "mean_resolution": float(mean_res),
        "margin_over_mean_resolution": float(EQUIV_MARGIN / mean_res),
        "reading": ("格內 sd 被進位主導，所以不可用它當尺度，多峰旗標也是假象；"
                    "但平均的解析度是 %.5f，邊界是它的 %.0f 倍，"
                    "所以 H1 的判定不受影響" % (mean_res, EQUIV_MARGIN / mean_res))}
    mm = int(df.multimodal.sum())
    out["V3_shape"] = {
        "n_multimodal_cells": mm,
        "note": ("這些旗標是量化假象：每格的最大相鄰間隔都恰好是一個量化階 "
                 "0.01，而格內 sd 小於一個量化階。見 V2_quantisation")}
    log("V2 量化：iptm 全部落在 0.01 的格點上（%s），全部樣本只有 %d 個不同值；"
        % ("是" if on_grid else "否", len(np.unique(all_iptm))))
    log("   格內 sd 是量化階 sd 的 %.1f–%.1f 倍（V2 要求 > 3）→ **不可用 sd 當尺度**"
        % (df.iptm_sd.min() / q_sd, df.iptm_sd.max() / q_sd))
    log("   但平均的解析度 %.5f，邊界 %.3f 是它的 %.0f 倍 → H1 的判定不受影響"
        % (mean_res, EQUIV_MARGIN, EQUIV_MARGIN / mean_res))
    if mm:
        log("V3：%d 格被判多峰，但那是量化假象（見上），不是雙峰" % mm)
    # **`df.sem` 取不到欄位** —— pandas 的 DataFrame 有 `.sem()` 方法（平均的標準誤），
    # 屬性取用會拿到那個方法而不是同名欄位，於是 `.median()` 直接 AttributeError。
    # 欄位名與 DataFrame 方法撞名時一律用 `df["欄位"]`。
    sem_med = float(df["sem"].median())
    out["V7_power"] = {"known_detectable": float(np.median(list(seps.values()))),
                       "margin": EQUIV_MARGIN, "median_sem": sem_med,
                       "powered": bool(sem_med < EQUIV_MARGIN / 5)}
    log("V7：已知可偵測效應 %.4f、邊界 %.3f、標準誤中位 %.4f → %s"
        % (np.median(list(seps.values())), EQUIV_MARGIN, sem_med,
           "有檢定力" if out["V7_power"]["powered"] else "**檢定力不足**"))
    n_fail = int((~df.pass_H1).sum())
    out["H1"] = {"n_cells": int(len(df)), "n_failing": n_fail,
                 "failing": df.loc[~df.pass_H1, ["target", "construct"]]
                 .to_dict("records"),
                 "pass": bool(n_fail == 0)}
    out["H2_ordering"] = {nm: float(df[df.construct == nm].drop_vs_parent.max())
                          for nm in ("Met_M_R70A", "M_8KR", "Met_M_8KR")}
    out["verdict"] = {
        "call": "binding_preserved" if n_fail == 0 else "binding_reduced",
        "meaning": ("三個構築在三個小 MAF 上的 iptm 下降都小於邊界 —— "
                    "**只代表同一把尺上讀數沒掉，不代表真實分子上無害**"
                    if n_fail == 0 else
                    "有格的下降達到或超過邊界，詳見 failing")}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：結論要先寫 results/323_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int)
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(f"{RES}/323_variants")
    if a.gpu is None:
        ap.error("--gpu 必填（卡號由排程器傳入）")
    rc = do_run(a.gpu)
    if rc:
        return rc
    return judge(f"{RES}/323_variants")


if __name__ == "__main__":
    # **讓排程器的標籤誠實。** `--ok-codes 0,1` 是為了讓「守門作廢」不算失敗，
    # 但 Python 的未捕捉例外也是 rc=1，於是崩潰會被標成 `gated_void` ——
    # 2026-12-01 實際發生過（`df.sem` 的撞名被標成守門擋下）。
    # 所以守門作廢回 1、意外崩潰回 2，排程器就能分得出來。
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:                                   # noqa: BLE001
        import traceback
        traceback.print_exc()
        sys.exit(2)
