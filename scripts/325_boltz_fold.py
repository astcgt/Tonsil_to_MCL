#!/usr/bin/env python
"""步驟 325：Boltz-2 在無 MSA 下摺不摺得出這一類結構域。

規則來自 `results/325_PREREGISTRATION.md`。

步驟 324 的 G1 判否（AF3 無 MSA 下 CUL3 單獨只有 45.4），而事後的 AlphaFold DB
對照（完整 MSA）顯示 CUL3 是 93.7、SPOP 模組 90.0 —— **結構域是摺得出來的，
限制在我們的無 MSA 設定**。本支問：手上已有的 Boltz-2 行不行。

**這是岔路口的判斷，不是終點**：行 → 用它重做 314 的保留率比較（326）；
不行 → 只剩 template 或下載資料庫兩條路，兩者都要先問負責人。

用法：
    env/tonsilmcl/bin/python -I scripts/325_boltz_fold.py --verify_only
    env/tonsilmcl/bin/python -I scripts/325_boltz_fold.py --gpu 2
    env/tonsilmcl/bin/python -I scripts/325_boltz_fold.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import importlib.util as _u
import json
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
WORK = "/var/tmp/boltz_325"
YML, OUT = f"{WORK}/in", f"{WORK}/out"
BOLTZ_PY = f"{BASE}/env/boltz/bin/python"
BOLTZ_CACHE = f"{BASE}/models/boltz"

N_SAMPLES = 20
RECYCLES = 3
G1_MIN_PLDDT = 70.0        # 門檻；已知答案是 AFDB 的 93.7（所以可達）
AFDB_REF = {"B1_cul3": 93.7, "B2_spop": 90.0}
# 片段邊界與步驟 324 **完全相同**
SPOP_FROM, SPOP_TO = 162, 374
CUL3_FROM, CUL3_TO = 20, 381

_sp4 = _u.spec_from_file_location("_m324", f"{BASE}/scripts/324_spop_fold.py")
_m324 = _u.module_from_spec(_sp4)
try:
    _sp4.loader.exec_module(_m324)
except SystemExit:
    pass

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[325]", *a, flush=True)


def build():
    """沿用步驟 324 的片段函式，確保序列與它逐字相同。"""
    spop, sp_spans = _m324.fragment(
        "SPOP", "O43791", 374, SPOP_FROM, SPOP_TO,
        need=(("Domain", "BTB", True), ("Domain", "MATH", False)))
    cul3, _ = _m324.fragment("CUL3", "Q13618", 768, CUL3_FROM, CUL3_TO)
    return {"B1_cul3": cul3, "B2_spop": spop}, sp_spans


def verify():
    seqs, spans = build()
    log("SPOP 片段 %d–%d 共 %d aa（BTB %s、排除 MATH %s）"
        % (SPOP_FROM, SPOP_TO, len(seqs["B2_spop"]), spans["BTB"], spans["MATH"]))
    log("CUL3 片段 %d–%d 共 %d aa"
        % (CUL3_FROM, CUL3_TO, len(seqs["B1_cul3"])))
    if len(seqs["B1_cul3"]) != CUL3_TO - CUL3_FROM + 1:
        raise SystemExit("[325] CUL3 長度不對 → 不跑")
    # 與步驟 324 的序列逐字比對（它們必須完全相同，否則比較無意義）
    c24, _m = _m324.build()
    s24 = dict(c24["A1_spop_mono"][0])["A"]
    if s24 != seqs["B2_spop"]:
        raise SystemExit("[325] SPOP 序列與步驟 324 不同 → 不跑")
    log("G3 序列與步驟 324 逐字相同（SPOP %d aa），可直接比" % len(s24))
    return seqs


def write_yaml(seqs):
    os.makedirs(YML, exist_ok=True)
    for f in glob.glob(f"{YML}/*.yaml"):
        os.remove(f)
    for nm, s in seqs.items():
        with open(f"{YML}/{nm}.yaml", "w") as fh:
            fh.write("version: 1\nsequences:\n")
            # `msa: empty` 是明文的無 MSA 模式，與本專案既有 Boltz 工作一致
            fh.write("  - protein:\n      id: A\n      sequence: %s\n"
                     "      msa: empty\n" % s)


def run_boltz(gpu):
    os.makedirs(OUT, exist_ok=True)
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu))
    # env/boltz/bin/boltz 的 shebang 指向舊的專案路徑，所以用模組進入點呼叫
    cmd = [BOLTZ_PY, "-c",
           "import sys; from boltz.main import cli; sys.argv[0]='boltz'; cli()",
           "predict", YML, "--out_dir", OUT, "--cache", BOLTZ_CACHE,
           "--output_format", "mmcif", "--diffusion_samples", str(N_SAMPLES),
           "--recycling_steps", str(RECYCLES), "--devices", "1",
           "--accelerator", "gpu", "--no_kernels"]
    lg = f"{RES}/325_run_boltz.log"
    log("跑 Boltz-2（%d 樣本、GPU %s）→ %s" % (N_SAMPLES, gpu, lg))
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    log("boltz return code: %d" % rc)
    return rc


def cif_plddt(path):
    """Boltz 的 mmCIF：B-factor 欄裝 pLDDT。回傳逐殘基 CA 值。"""
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 15 or f[3] != "CA":
                continue
            try:
                out.append(float(f[14]))
            except (ValueError, IndexError):
                continue
    return np.asarray(out, float)


def collect(name):
    """回傳逐樣本的平均 pLDDT（已換算到 0–100），以及偵測到的刻度。"""
    cifs = sorted(glob.glob(f"{OUT}/**/{name}_model_*.cif", recursive=True))
    if not cifs:
        cifs = sorted(glob.glob(f"{OUT}/**/*{name}*.cif", recursive=True))
    per, scale = [], None
    for c in cifs:
        v = cif_plddt(c)
        if not len(v):
            continue
        mx = float(np.max(v))
        if scale is None:
            scale = 1.0 if mx <= 1.0 else 100.0
        per.append(float(np.mean(v)) * (100.0 if scale == 1.0 else 1.0))
    return np.asarray(per, float), scale, len(cifs)


def judge(outstem):
    out = {"prereg": "results/325_PREREGISTRATION.md",
           "model": "Boltz-2 2.2.1（msa: empty，無 MSA）",
           "known_answer": ("AlphaFold DB（完整 MSA）：CUL3 20–381 = 93.7、"
                            "SPOP 162–374 = 90.0 —— 所以 70 這個門檻可達"),
           "settings": {"diffusion_samples": N_SAMPLES,
                        "recycling_steps": RECYCLES, "no_kernels": True},
           "fragments": {"SPOP": [SPOP_FROM, SPOP_TO],
                         "CUL3": [CUL3_FROM, CUL3_TO],
                         "same_as_step": 324},
           "rows": [], "gates": {}}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    rows, scales = [], {}
    for nm in ("B1_cul3", "B2_spop"):
        v, sc, n_cif = collect(nm)
        scales[nm] = sc
        if len(v) < N_SAMPLES:
            out["verdict"] = {"call": "VOID_incomplete",
                              "detail": "%s 只有 %d 個模型（找到 %d 個 cif）"
                                        % (nm, len(v), n_cif)}
            log("*** VOID_incomplete：%s 只有 %d/%d ***" % (nm, len(v), N_SAMPLES))
            return write(1)
        sh = _m306.shape(v)
        rows.append({"cell": nm, "n": int(len(v)),
                     "plddt": float(np.mean(v)), "sd": sh["sd"],
                     "min": float(np.min(v)), "max": float(np.max(v)),
                     "range": float(np.max(v) - np.min(v)),
                     "max_gap": sh["max_gap"], "main_sd": sh["main_sd"],
                     "gap_over_main_sd": sh["gap_over_main_sd"],
                     "gap_crit_95": sh["gap_crit_95"],
                     "multimodal": bool(sh["suspected_multimodal"]),
                     "afdb_ref": AFDB_REF[nm],
                     "gap_vs_afdb": AFDB_REF[nm] - float(np.mean(v))})
    out["rows"] = rows
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)

    # --- G3 刻度自檢 ---
    bad_scale = [nm for nm, sc in scales.items() if sc not in (1.0, 100.0)]
    out["gates"]["G3_scale"] = {"detected": scales, "pass": bool(not bad_scale)}
    log("G3 刻度：%s（1.0 = 原始 0–1，已換算到 0–100）"
        % "、".join("%s %s" % (k, v) for k, v in scales.items()))
    if bad_scale:
        out["verdict"] = {"call": "VOID_scale_unreadable", "cells": bad_scale}
        return write(1)

    log("\n逐臂（已換算到 0–100）：")
    for r in rows:
        log("  %-10s pLDDT %5.1f（sd %.2f、範圍 %.1f）｜AFDB %4.1f（差 %+.1f）%s"
            % (r["cell"], r["plddt"], r["sd"], r["range"], r["afdb_ref"],
               -r["gap_vs_afdb"], "  （多峰）" if r["multimodal"] else ""))
        if r["multimodal"] and r["range"] < 5.0:
            log("     多峰提醒：但整個範圍只有 %.1f 分，動不了與門檻的比較"
                "（324 的同一個教訓）" % r["range"])

    # --- G1 決定性 ---
    c = df[df.cell == "B1_cul3"].iloc[0]
    ok1 = bool(c.plddt >= G1_MIN_PLDDT)
    out["gates"]["G1_boltz_capability"] = {
        "cul3_plddt": float(c.plddt), "min_required": G1_MIN_PLDDT,
        "afdb_ref": AFDB_REF["B1_cul3"], "pass": ok1,
        "why": ("已知答案是 AFDB 的 93.7，所以 70 可達；這一關測的是工具")}
    log("\nG1 Boltz-2 能力：CUL3 %.1f（門檻 %.0f，AFDB 93.7）→ %s"
        % (c.plddt, G1_MIN_PLDDT, "過" if ok1 else "**不過**"))
    if not ok1:
        out["verdict"] = {
            "call": "VOID_boltz_also_cannot",
            "meaning": ("Boltz-2 在無 MSA 下也摺不出這一類結構域，"
                        "所以剩下的路只有「把 AFDB 的結構當 AF3 的 template」"
                        "或「下載序列資料庫（約 630 GB，放 NAS）」—— "
                        "兩者都要先問負責人。H1 不解讀")}
        log("*** 判定：VOID_boltz_also_cannot —— H1 不解讀 ***")
        return write(1)

    # --- H1 ---
    s = df[df.cell == "B2_spop"].iloc[0]
    okh = bool(s.plddt >= G1_MIN_PLDDT)
    out["H1"] = {"spop_plddt": float(s.plddt), "min_required": G1_MIN_PLDDT,
                 "afdb_ref": AFDB_REF["B2_spop"], "pass": okh}
    out["H2_vs_afdb"] = {r["cell"]: {"boltz": r["plddt"], "afdb": r["afdb_ref"],
                                     "shortfall": r["gap_vs_afdb"]}
                         for r in rows}
    out["V7_scale"] = {"known_detectable": AFDB_REF["B1_cul3"] - 45.4171,
                       "threshold_distance": G1_MIN_PLDDT - 45.4171}
    log("H1 SPOP 模組：%.1f（門檻 %.0f，AFDB 90.0）→ %s"
        % (s.plddt, G1_MIN_PLDDT, "**過**" if okh else "不過"))
    out["verdict"] = {
        "call": "boltz_usable" if okh else "boltz_ok_for_cul3_not_spop",
        "next_step": ("用 Boltz-2 重做步驟 314 的保留率比較（步驟 326），"
                      "去回答第 167 列" if okh else
                      "Boltz-2 摺得出 CUL3 但摺不出 SPOP 模組 —— "
                      "這本身是關於 SPOP 的資訊，但不足以重做 314"),
        "meaning": ("**只代表這個工具在無 MSA 下摺得出這兩個結構域**，"
                    "不代表它比 AF3 好，也不代表模組有活性")}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：結論要先寫 results/325_CONCLUSION_AUDIT.md 並通過 313 檢查")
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
        return judge(f"{RES}/325_boltz_fold")
    if a.gpu is None:
        ap.error("--gpu 必填（卡號由排程器傳入）")
    seqs = verify()
    write_yaml(seqs)
    if run_boltz(a.gpu) != 0:
        log("Boltz 執行失敗，見 results/325_run_boltz.log")
        return 1
    return judge(f"{RES}/325_boltz_fold")


if __name__ == "__main__":
    sys.exit(main())
