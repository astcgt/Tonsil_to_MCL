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
    """Boltz 的 mmCIF：**第 17 欄**才是 pLDDT（0–100）。回傳逐殘基 CA 值。

    **第一版讀第 14 欄，那是一個恆為 1 的旗標**，於是刻度偵測看到 ≤ 1 就乘 100，
    兩個蛋白質都得到「pLDDT = 100.0、sd = 0.00」—— 20 個 diffusion 樣本不可能
    零變異，那就是讀錯欄位的徵兆。Boltz 的 ATOM 欄位與 AF3 完全不同
    （AF3 是 18 欄、第 14 欄是 B-factor；Boltz 是 19 欄、第 17 欄才是）。
    """
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            if len(f) < 18 or f[3] != "CA":
                continue
            try:
                out.append(float(f[17]))
            except (ValueError, IndexError):
                continue
    return np.asarray(out, float)


def json_plddt(name):
    """Boltz 自己的 confidence json 的 complex_plddt —— **獨立於 cif 的來源**。"""
    vals = []
    for j in sorted(glob.glob(f"{OUT}/**/confidence_{name}_model_*.json",
                              recursive=True)):
        try:
            d = json.load(open(j))
        except (OSError, ValueError):
            continue
        for k in ("complex_plddt", "plddt"):
            if d.get(k) is not None:
                v = float(d[k])
                vals.append(v * 100.0 if v <= 1.0 else v)
                break
    return np.asarray(vals, float)


def collect(name):
    """逐樣本平均 pLDDT（0–100），並用 json 這個獨立來源交叉驗證 cif 的欄位。

    **守門的教訓**：第一版只檢查數值「範圍看起來對不對」，
    而佔有率 1.00 落在 0–1 範圍裡所以過關。
    正確的做法是**拿另一個獨立來源比對**，不是驗範圍。
    """
    cifs = sorted(glob.glob(f"{OUT}/**/{name}_model_*.cif", recursive=True))
    per = []
    for c in cifs:
        v = cif_plddt(c)
        if len(v):
            per.append(float(np.mean(v)))
    per = np.asarray(per, float)
    jv = json_plddt(name)
    agree = (len(per) == len(jv) and len(per) > 0
             and bool(np.allclose(np.sort(per), np.sort(jv), atol=0.05)))
    return per, {"n_cif": len(cifs), "n_json": int(len(jv)),
                 "cif_mean": float(np.mean(per)) if len(per) else float("nan"),
                 "json_mean": float(np.mean(jv)) if len(jv) else float("nan"),
                 "sources_agree": agree,
                 "zero_variance": bool(len(per) > 2
                                       and np.std(per, ddof=1) == 0.0)}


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

    rows, checks = [], {}
    for nm in ("B1_cul3", "B2_spop"):
        v, chk = collect(nm)
        checks[nm] = chk
        if len(v) < N_SAMPLES:
            out["verdict"] = {"call": "VOID_incomplete",
                              "detail": "%s 只有 %d 個模型（找到 %d 個 cif）"
                                        % (nm, len(v), chk["n_cif"])}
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

    # --- G3 欄位自檢：用獨立來源比對，不是驗範圍 ---
    bad = [nm for nm, c in checks.items()
           if not c["sources_agree"] or c["zero_variance"]]
    out["gates"]["G3_column_verified"] = {
        "checks": checks, "pass": bool(not bad),
        "how": ("cif 第 17 欄與 Boltz 自己的 confidence json 的 complex_plddt "
                "必須一致（±0.05），且 20 個樣本的 sd 不得為 0 —— "
                "信心分數零變異是讀錯欄位的徵兆")}
    for nm, c in checks.items():
        log("G3 %s：cif 平均 %.2f vs json 平均 %.2f → %s（零變異：%s）"
            % (nm, c["cif_mean"], c["json_mean"],
               "一致" if c["sources_agree"] else "**不一致**",
               "是" if c["zero_variance"] else "否"))
    if bad:
        out["verdict"] = {"call": "VOID_column_unverified", "cells": bad}
        log("*** 判定：VOID_column_unverified ***")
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
