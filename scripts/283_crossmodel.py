#!/usr/bin/env python
"""步驟 283：`M_R70A` 的跨模型確認 —— Boltz-2 同不同意 Chai-1。

規則來自 `results/283_PREREGISTRATION.md`（在跑之前提交，commit bba3dde）。
序列與 Chai-1 那批**逐字相同**（開跑前驗證，不同就不跑）。
用法：
    python 283_crossmodel.py --gpu 3 --targets MAFG --samples 10
全部跑完後：
    python 283_crossmodel.py --score_only
"""
import argparse
import glob
import json
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
OUT = f"{RES}/283_boltz"
# **不要用 `env/boltz/bin/boltz`。** 那支 console script 的 shebang 寫死了
# 專案改名前的舊路徑（`/raid/.../Tonsil_MCL_diff/env/boltz/bin/python3.11`），
# 檔案已不存在 → Popen 會丟 `FileNotFoundError`，而那個錯誤指的是**解釋器**
# 不是腳本，非常容易誤判成「boltz 沒安裝」。
# `env/boltz/bin/*` 底下所有 console script 都壞在同一件事上。
# 改用該環境的 python 直接呼叫 entry point —— 零風險，不動既有環境。
BOLTZ_PY = f"{BASE}/env/boltz/bin/python"
BOLTZ_CLI = "from boltz.main import cli; cli()"
CACHE = f"{BASE}/models/boltz"

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
BINDERS = ["M_R70A", "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
MIN_Z = 2.0

_sp = __import__("importlib.util", fromlist=["util"]).spec_from_file_location(
    "_m269", os.path.join(BASE, "scripts", "269_redesign.py"))
_m269 = __import__("importlib.util", fromlist=["util"]).module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m269)
except SystemExit:
    pass


def log(*a):
    print("[283]", *a, flush=True)


def seqs():
    """target 片段與 binder 序列 —— 全部由步驟 269 的同一組函式產生。"""
    B = _m269.binders()
    return {t: _m269.frag(t) for t in ALL_TARGETS}, {b: B[b] for b in BINDERS}


def verify_sequences(T, B):
    """**開跑前的硬性前提**：序列必須與 Chai-1 那批逐字相同。"""
    bad = []
    for g, s in T.items():
        f = f"{RES}/150_chai_n20/{g}__CTRLPOS_NRF2.fasta"
        if not os.path.exists(f):
            bad.append("%s：找不到對照 fasta" % g)
            continue
        p = [x.strip().replace("\n", "")
             for x in re.split(r">[^\n]*\n", open(f).read()) if x.strip()]
        if p[0] != s:
            bad.append("%s：target 片段不同（新 %d aa / 舊 %d aa）"
                       % (g, len(s), len(p[0])))
    for b, s in B.items():
        if b == "M_R70A":
            continue                      # 突變體在舊批次裡沒有，由 269 的自檢保證
        f = f"{RES}/150_chai_n20/MAFG__{b}.fasta"
        p = [x.strip().replace("\n", "")
             for x in re.split(r">[^\n]*\n", open(f).read()) if x.strip()]
        if p[1] != s:
            bad.append("%s：binder 序列不同" % b)
    if bad:
        raise SystemExit("序列驗證失敗，不跑：\n  " + "\n  ".join(bad))
    log("序列驗證：%d 個 target ＋ %d 個參照 binder 全部逐字相同"
        % (len(T), len(B) - 1))


def run_target(t, T, B, gpu, samples):
    d = f"{OUT}/{t}"
    yml = f"{d}/inputs"
    os.makedirs(yml, exist_ok=True)
    todo = []
    for b in BINDERS:
        # 已完成就跳過（可中斷續跑）；判定依**取樣數**而不是檔案存在
        got = len(glob.glob(f"{d}/boltz_results_inputs/predictions/{t}__{b}/*.cif"))
        if got >= samples:
            continue
        todo.append(b)
        with open(f"{yml}/{t}__{b}.yaml", "w") as fh:
            fh.write("version: 1\nsequences:\n")
            fh.write("  - protein:\n      id: A\n      sequence: %s\n"
                     "      msa: empty\n" % T[t])
            fh.write("  - protein:\n      id: B\n      sequence: %s\n"
                     "      msa: empty\n" % B[b])
    if not todo:
        log("%s 已完成，跳過" % t)
        return
    log("%s：要跑 %s" % (t, todo))
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    cmd = [BOLTZ_PY, "-c", BOLTZ_CLI,
           "predict", yml, "--out_dir", d, "--cache", CACHE,
           "--output_format", "mmcif", "--diffusion_samples", str(samples),
           "--recycling_steps", "3", "--devices", "1",
           "--accelerator", "gpu", "--no_kernels"]
    p = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if p.returncode != 0:
        log("%s 失敗 rc=%d" % (t, p.returncode))
        log(p.stderr[-1500:])
        raise SystemExit(p.returncode)
    log("%s 完成" % t)


def collect():
    rows = []
    for t in ALL_TARGETS:
        for b in BINDERS:
            for f in sorted(glob.glob(
                    f"{OUT}/{t}/boltz_results_inputs/predictions/{t}__{b}/"
                    f"confidence_{t}__{b}_model_*.json")):
                try:
                    d = json.load(open(f))
                    rows.append({"target": t, "binder": b,
                                 "iptm": float(d["iptm"])})
                except Exception:
                    continue
    if not rows:
        raise SystemExit("沒有收到任何分數")
    D = pd.DataFrame(rows)
    S = (D.groupby(["binder", "target"])
          .agg(n=("iptm", "size"), iptm_mean=("iptm", "mean"),
               iptm_sd=("iptm", "std")).reset_index())
    S.to_csv(f"{RES}/283_crossmodel.csv", index=False)
    return S


def judge(S, samples):
    def val(b, t, col="iptm_mean"):
        m = S[(S.binder == b) & (S.target == t)]
        return float(m[col].iloc[0]) if len(m) else np.nan

    def z(b, t):
        ns, nsd = val("CTRLNEG_scram", t), val("CTRLNEG_scram", t, "iptm_sd")
        return ((val(b, t) - ns) / nsd
                if nsd and np.isfinite(nsd) and nsd > 0 else np.nan)

    out = {"prereg": "results/283_PREREGISTRATION.md", "model": "Boltz-2",
           "diffusion_samples": samples,
           "summary": S.to_dict(orient="records")}
    missing = [(b, t) for b in BINDERS for t in ALL_TARGETS
               if not np.isfinite(val(b, t))]
    short = S[S.n < samples]
    out["coverage"] = {"n_missing": len(missing), "n_short_sampled": int(len(short)),
                       "missing": ["%s__%s" % (t, b) for b, t in missing[:20]]}
    log("覆蓋度：缺 %d / %d 格｜取樣不足 %d 格"
        % (len(missing), len(BINDERS) * len(ALL_TARGETS), len(short)))
    if missing or len(short):
        out["verdict"] = {"call": "INCOMPLETE_not_judged"}
        json.dump(out, open(f"{RES}/283_crossmodel.json", "w"), indent=1,
                  ensure_ascii=False)
        log("*** 判定：INCOMPLETE_not_judged ***")
        return 0

    b0 = bool(all(abs(z("CTRLNEG_scram", t)) < 1e-9 for t in ALL_TARGETS))
    b1z = z("CTRLPOS_NRF2", "MAFG")
    b1 = bool(b1z >= MIN_Z)
    out["B0_scale"] = {"pass": b0}
    out["B1_positive_control"] = {"z_NRF2_MAFG": float(b1z), "pass": b1}
    log("\nB0 尺度自檢 → %s" % ("過" if b0 else "**否**"))
    log("B1 Boltz-2 的天然 NRF2 → MAFG 的 z = %.2f → %s"
        % (b1z, "過" if b1 else "**否**"))
    if not (b0 and b1):
        out["verdict"] = {"call": "VOID_boltz_unusable"}
        json.dump(out, open(f"{RES}/283_crossmodel.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_boltz_unusable ***")
        return 0

    gap = val("D1_best", "FOSL1") - val("CTRLPOS_NRF2", "FOSL1")
    b2 = bool(gap > 0)
    out["B2_power_gate"] = {"D1_FOSL1": val("D1_best", "FOSL1"),
                            "NRF2_FOSL1": val("CTRLPOS_NRF2", "FOSL1"),
                            "gap": float(gap),
                            "chai_gap_for_reference": 0.0269, "pass": b2}
    log("B2 檢定力守門：Boltz-2 的 D1_best FOSL1 %.4f vs 天然 %.4f（缺口 %+.4f；"
        "Chai-1 是 +0.0269）→ %s"
        % (val("D1_best", "FOSL1"), val("CTRLPOS_NRF2", "FOSL1"), gap,
           "重現缺口" if b2 else "**未重現 → 沒有解析度**"))

    over = {t: val("M_R70A", t) - val("CTRLPOS_NRF2", t) for t in AP1}
    viol = [t for t in AP1 if over[t] > 0]
    zg, zk = z("M_R70A", "MAFG"), z("M_R70A", "MAFK")
    h1 = bool(not viol)
    h2 = bool(zg >= MIN_Z and zk >= MIN_Z)
    out["H1_ap1_selectivity"] = {"over_vs_native": over, "violations": viol,
                                 "confirmed": h1}
    out["H2_retention"] = {"z_mafg": float(zg), "z_mafk": float(zk),
                           "confirmed": h2}
    log("\nH1 `M_R70A` 對六個 AP-1 成員（相對天然 NRF2 的 iptm 差）：")
    for t in AP1:
        log("   %-7s %+.4f %s" % (t, over[t], "← **違反**" if over[t] > 0 else ""))
    log("   → %s" % ("全部不超過天然，確認" if h1 else "違反：%s" % viol))
    log("H2 保留端：MafG z = %.2f、MafK z = %.2f → %s"
        % (zg, zk, "過" if h2 else "**否**"))

    # H3 跨模型一致性（描述性）
    try:
        C = pd.read_csv(f"{RES}/281_summary_11targets.csv")
        M = S.merge(C, on=["binder", "target"], suffixes=("_boltz", "_chai"))
        r, p = spearmanr(M.iptm_mean_boltz, M.iptm_mean_chai)
        out["H3_agreement"] = {"n_cells": int(len(M)), "spearman_r": float(r),
                               "p": float(p), "reference_2_19": 0.626}
        log("H3 兩個模型在 %d 格上的 Spearman = %.3f（p = %.3g；2.19 節是 0.626）"
            % (len(M), r, p))
    except Exception as e:
        out["H3_agreement"] = {"error": str(e)}

    if not b2:
        call = "no_cross_model_power"
    elif h1 and h2:
        call = "cross_model_confirmed"
    else:
        call = "cross_model_refuted"
    out["verdict"] = {"call": call, "B2": b2, "H1": h1, "H2": h2,
                      "note": ("B2 判否時這**不是**對 M_R70A 的否證，"
                               "而是這個工具在這個對比上沒有解析度")}
    json.dump(out, open(f"{RES}/283_crossmodel.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % call)
    log("→ results/283_crossmodel.json、283_crossmodel.csv")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", default="3")
    ap.add_argument("--samples", type=int, default=10)
    ap.add_argument("--targets", default=",".join(ALL_TARGETS))
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    T, B = seqs()
    verify_sequences(T, B)
    if a.score_only:
        return judge(collect(), a.samples)
    for t in [x.strip() for x in a.targets.split(",") if x.strip()]:
        run_target(t, T, B, a.gpu, a.samples)
    return 0


if __name__ == "__main__":
    sys.exit(main())
