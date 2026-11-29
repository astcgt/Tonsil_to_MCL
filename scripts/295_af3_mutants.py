#!/usr/bin/env python
"""步驟 295：Chai-1 時代那五個突變體，在 AlphaFold3 上還剩幾個（設定 A：無 MSA）。

規則來自 `results/295_PREREGISTRATION.md`（開跑前提交，commit 1387705）。
主要分數 `iptm`（理由在步驟 294 的註冊，不在這裡重開）。

序列**從步驟 281 既有的 Chai-1 fasta 讀**，不自己產生（269 整批作廢的教訓）。

用法：
    env/tonsilmcl/bin/python -I scripts/295_af3_mutants.py --gpu 3 --targets MAFG
    env/tonsilmcl/bin/python -I scripts/295_af3_mutants.py --gpu 3 --repro
    env/tonsilmcl/bin/python -I scripts/295_af3_mutants.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, ttest_ind

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
WORK = "/var/tmp/af3_295"
IN = f"{WORK}/in"
OUT = f"{WORK}/out"                 # 55 格突變體
REPRO = f"{WORK}/repro"             # G3 的 2 格重現性對照（seeds 5–8）
OLD = "/var/tmp/af3_290/out"        # 步驟 290／294 那 44 格（唯讀）

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
# 核心驅動 525 太舊，用 cuda-compat-12-3 的使用者空間 libcuda 繞過（不要 12-6）。
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
MUTANTS = ["M_R70A_E67A", "M_E67A", "M_allArgA", "M_RRRtoAAA", "M_RRRtoEEE"]
REF = "D1_best"
NAT = "CTRLPOS_NRF2"
NEG = "CTRLNEG_scram"
SEEDS = [1, 2, 3, 4]
REPRO_SEEDS = [5, 6, 7, 8]          # 全新 seeds，從未跑過
N_PER_CELL = 20
MIN_Z = 2.0
# G1：事先寫死的突變位置（1-based），開跑前逐項比對
EXPECTED_MUT = {"M_E67A": [(67, "E", "A")],
                "M_R70A_E67A": [(67, "E", "A"), (70, "R", "A")],
                "M_RRRtoAAA": [(86, "R", "A"), (87, "R", "A"), (88, "R", "A")],
                "M_RRRtoEEE": [(86, "R", "E"), (87, "R", "E"), (88, "R", "E")],
                "M_allArgA": [(70, "R", "A"), (86, "R", "A"), (87, "R", "A"),
                              (88, "R", "A")]}
D1_LEN = 90
# G3 的兩個門檻
REPRO_MAX_SHIFT = 0.05
# G4 的門檻（用 294 實測的靈敏度校準：M_R70A/FOSL1 是 p 5.4e-10、|Δ| 1.01 sd）
G4_P = 1e-3
G4_SD = 1.0


def log(*a):
    print("[295]", *a, flush=True)


# --------------------------------------------------------------------------
# 序列（唯讀既有 fasta）
# --------------------------------------------------------------------------
def read_chai_fasta(target, binder):
    p = Path(f"{CHAI}/{target}__{binder}.fasta")
    if not p.exists():
        raise SystemExit(f"[295] 找不到既有批次的 fasta：{p}")
    chains, cur = [], None
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = []
            chains.append(cur)
        else:
            if cur is None:
                raise SystemExit(f"[295] fasta 格式異常：{p}")
            cur.append(line)
    if len(chains) != 2:
        raise SystemExit(f"[295] {p} 應有兩條鏈，實際 {len(chains)}")
    return "".join(chains[0]), "".join(chains[1])


def seq_table(binders):
    """11 個 target 片段 + 指定 binder，從 fasta 交叉驗證出唯一一組。"""
    tseq, bseq = {}, {}
    for t in ALL_TARGETS:
        for b in binders:
            ts, bs = read_chai_fasta(t, b)
            if t in tseq and tseq[t] != ts:
                raise SystemExit(f"[295] {t} 的 target 鏈在不同 fasta 間不一致")
            if b in bseq and bseq[b] != bs:
                raise SystemExit(f"[295] {b} 的 binder 鏈在不同 fasta 間不一致")
            tseq[t], bseq[b] = ts, bs
    return tseq, bseq


def verify_sequences():
    """G1：序列自檢。不符就不跑。"""
    tseq, bseq = seq_table(MUTANTS + [REF, NAT, NEG])
    if len(bseq[REF]) != D1_LEN:
        raise SystemExit("[295] D1_best 不是 %d aa → 不跑" % D1_LEN)
    if len(bseq[NAT]) != 108:
        raise SystemExit("[295] 天然 NRF2 不是 108 aa → 不跑")
    for b in MUTANTS:
        if len(bseq[b]) != len(bseq[REF]):
            raise SystemExit("[295] %s 長度與 D1_best 不同 → 不跑" % b)
        got = [(i + 1, bseq[REF][i], bseq[b][i])
               for i in range(len(bseq[REF])) if bseq[REF][i] != bseq[b][i]]
        if got != EXPECTED_MUT[b]:
            raise SystemExit("[295] SEQ_MISMATCH %s：事先寫死 %s，實際 %s → 不跑"
                             % (b, EXPECTED_MUT[b], got))
        log("  G1 %-12s 差 %d 處 %s  過" % (b, len(got), got))
    log("G1 序列自檢過（%d 個 target × %d 條 binder 交叉確認）"
        % (len(tseq), len(bseq)))
    return tseq, bseq


# --------------------------------------------------------------------------
# 跑 AF3
# --------------------------------------------------------------------------
def write_input(name, tgt_seq, bnd_seq, seeds):
    os.makedirs(IN, exist_ok=True)
    j = {"name": name, "modelSeeds": seeds,
         "sequences": [
             {"protein": {"id": "A", "sequence": tgt_seq,
                          "unpairedMsa": "", "pairedMsa": "", "templates": []}},
             {"protein": {"id": "B", "sequence": bnd_seq,
                          "unpairedMsa": "", "pairedMsa": "", "templates": []}},
         ],
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    with open(p, "w") as fh:
        json.dump(j, fh, indent=1)
    return p


def n_done(root, name):
    return len(glob.glob(f"{root}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_cell(root, name, jpath, gpu):
    od = f"{root}/{name}"
    os.makedirs(od, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/295_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(root, name)
    # **沈默不等於成功**：rc=0 也要數產物。
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(targets, gpu):
    tseq, bseq = verify_sequences()
    bad = []
    for t in targets:
        for b in MUTANTS:
            name = f"{t}__{b}"
            if n_done(OUT, name) >= N_PER_CELL:
                log("  %s 已有 %d 樣本，跳過" % (name, n_done(OUT, name)))
                continue
            jp = write_input(name, tseq[t], bseq[b], SEEDS)
            if not run_cell(OUT, name, jp, gpu):
                bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


def do_repro(gpu):
    """G3：用全新 seeds 5–8 重跑 MAFG 的天然與打亂兩格。"""
    tseq, bseq = verify_sequences()
    bad = []
    for b in (NAT, NEG):
        name = f"MAFG__{b}"
        if n_done(REPRO, name) >= N_PER_CELL:
            log("  重現性 %s 已有 %d 樣本，跳過" % (name, n_done(REPRO, name)))
            continue
        jp = write_input(f"REPRO_{name}", tseq["MAFG"], bseq[b], REPRO_SEEDS)
        if not run_cell(REPRO, name, jp, gpu):
            bad.append(name)
    return 1 if bad else 0


# --------------------------------------------------------------------------
# 收分數與判定
# --------------------------------------------------------------------------
def run_dirs(root, name):
    """只挑一個執行目錄：AF3 重跑會另開帶時間戳的目錄，遞迴 glob 會重複計入。"""
    ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
    return sorted(ds, key=os.path.getmtime, reverse=True)


def collect(root, cells):
    rows, dupes = [], []
    for t, b in cells:
        name = f"{t}__{b}"
        ds = run_dirs(root, name)
        counts = [(d, len(glob.glob(f"{d}/seed-*_sample-*/"
                                    f"*_summary_confidences.json"))) for d in ds]
        full = [d for d, c in counts if c >= N_PER_CELL]
        if len(ds) > 1:
            dupes.append({"cell": name,
                          "dirs": [(os.path.basename(d), c) for d, c in counts],
                          "used": os.path.basename(full[0]) if full else None})
        pick = full[0] if full else (ds[0] if ds else None)
        if pick is None:
            continue
        for f in sorted(glob.glob(f"{pick}/seed-*_sample-*/"
                                  f"*_summary_confidences.json")):
            try:
                d = json.load(open(f))
            except (OSError, ValueError) as e:
                log("  讀不到 %s：%s" % (f, e))
                continue
            if "iptm" not in d:
                continue
            rows.append({"target": t, "binder": b, "iptm": float(d["iptm"]),
                         "ptm": float(d.get("ptm", np.nan)),
                         "clash": float(d.get("has_clash", 0))})
    return pd.DataFrame(rows), dupes


def agg(df):
    if df.empty:
        return df
    return (df.groupby(["target", "binder"], as_index=False)
            .agg(n=("iptm", "size"), iptm_mean=("iptm", "mean"),
                 iptm_sd=("iptm", "std"), clash_frac=("clash", "mean")))


def chai_margins():
    """步驟 281 的 Chai-1 邊際（唯讀），供 H2 的跨模型比較。

    那個檔是寬表：一列一個 binder，欄位 `over_<TARGET>` 就是
    「候選 − 天然 NRF2」的邊際（負值 = 過）。回傳 {(binder, target): 邊際}。
    """
    p = f"{RES}/281_fullpanel.csv"
    if not os.path.exists(p):
        return None
    try:
        d = pd.read_csv(p)
    except (OSError, ValueError):
        return None
    if "binder" not in d.columns:
        return None
    m = {}
    for _, r in d.iterrows():
        for t in AP1:
            c = f"over_{t}"
            if c in d.columns and np.isfinite(r[c]):
                m[(r["binder"], t)] = float(r[c])
    return m or None


def judge(root, oldroot, reproroot, outstem):
    old_cells = [(t, b) for t in ALL_TARGETS for b in (REF, NAT, NEG)]
    new_cells = [(t, b) for t in ALL_TARGETS for b in MUTANTS]
    dfo, dupo = collect(oldroot, old_cells)
    dfn, dupn = collect(root, new_cells)
    go, gn = agg(dfo), agg(dfn)
    out = {"prereg": "results/295_PREREGISTRATION.md", "model": "AlphaFold3",
           "config": "A_no_MSA", "primary_score": "iptm",
           "n_per_cell": N_PER_CELL, "mutants": MUTANTS,
           "duplicate_run_dirs": {"old": dupo, "new": dupn},
           "known_vs_blind": {
               "known": "步驟 290/294 的 44 格（含 D1_best、天然、打亂）",
               "blind": "本步驟的 55 格 ＋ G3 的 2 格（seeds 5–8）"}}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        if not gn.empty:
            gn.to_csv(f"{outstem}.csv", index=False)
        return rc

    if gn.empty:
        out["verdict"] = {"call": "VOID_no_output"}
        log("沒有任何輸出 → VOID_no_output")
        return write(1)

    missing = [(t, b) for t, b in new_cells
               if not ((gn.target == t) & (gn.binder == b)).any()]
    short = gn[gn.n < N_PER_CELL][["target", "binder", "n"]].to_dict("records")
    over = gn[gn.n > N_PER_CELL][["target", "binder", "n"]].to_dict("records")
    out["G2_coverage"] = {"expected": len(new_cells), "got": int(len(gn)),
                          "n_missing": len(missing), "missing": missing,
                          "n_short": len(short), "short": short,
                          "n_over": len(over), "over": over}
    if over:
        out["verdict"] = {"call": "VOID_duplicate_samples",
                          "reason": "有格子的樣本數超過 %d" % N_PER_CELL}
        log("*** 判定：VOID_duplicate_samples ***")
        return write(1)
    if missing or short:
        out["verdict"] = {"call": "VOID_incomplete",
                          "reason": "缺 %d 格、不足 %d 格" % (len(missing), len(short))}
        log("*** 判定：VOID_incomplete（缺 %d 格、不足 %d 格）***"
            % (len(missing), len(short)))
        return write(1)
    # 舊批次（已知值）也要齊，否則 z 的分母不可比
    old_missing = [(t, b) for t, b in old_cells
                   if not ((go.target == t) & (go.binder == b)).any()
                   or int(go[(go.target == t) & (go.binder == b)].n.iloc[0])
                   != N_PER_CELL]
    out["G2_coverage"]["old_batch_bad_cells"] = old_missing
    if old_missing:
        out["verdict"] = {"call": "VOID_incomplete",
                          "reason": "步驟 290 那批的對照格不完整：%s" % old_missing[:5]}
        log("*** 判定：VOID_incomplete（舊批次對照格不完整）***")
        return write(1)
    log("G2 覆蓋：新 %d/%d 格各 20 樣本；舊批次對照 %d 格齊全"
        % (len(gn), len(new_cells), len(go)))

    def ov(b, t, col="iptm_mean"):
        s = go[(go.binder == b) & (go.target == t)]
        return float(s[col].iloc[0]) if len(s) else float("nan")

    def nv(b, t, col="iptm_mean"):
        s = gn[(gn.binder == b) & (gn.target == t)]
        return float(s[col].iloc[0]) if len(s) else float("nan")

    def z_new(b, t):
        ns, nsd = ov(NEG, t), ov(NEG, t, "iptm_sd")
        if not np.isfinite(nsd) or nsd <= 0:
            return float("nan")
        return (nv(b, t) - ns) / nsd

    # --- G3 重現性（seeds 5–8）---
    dfr, dupr = collect(reproroot, [("MAFG", NAT), ("MAFG", NEG)])
    gr = agg(dfr)
    g3 = {"seeds": REPRO_SEEDS, "max_shift": REPRO_MAX_SHIFT}
    if gr.empty or len(gr) != 2 or int(gr.n.min()) != N_PER_CELL:
        g3.update({"pass": False, "reason": "重現性對照沒跑完",
                   "got": gr.to_dict("records") if not gr.empty else []})
    else:
        def rv(b, col="iptm_mean"):
            return float(gr[(gr.binder == b) & (gr.target == "MAFG")][col].iloc[0])
        sd = rv(NEG, "iptm_sd")
        zr = (rv(NAT) - rv(NEG)) / sd if sd > 0 else float("nan")
        sh_nat, sh_neg = abs(rv(NAT) - ov(NAT, "MAFG")), abs(rv(NEG) - ov(NEG, "MAFG"))
        g3.update({"z_new_batch": zr, "shift_native": sh_nat, "shift_scram": sh_neg,
                   "old_native": ov(NAT, "MAFG"), "new_native": rv(NAT),
                   "old_scram": ov(NEG, "MAFG"), "new_scram": rv(NEG),
                   "pass": bool(np.isfinite(zr) and zr >= MIN_Z
                                and sh_nat < REPRO_MAX_SHIFT
                                and sh_neg < REPRO_MAX_SHIFT)})
        log("G3 重現性（seeds 5–8）：z = %.2f（門檻 %.1f）、"
            "天然偏移 %.4f、打亂偏移 %.4f（門檻 %.2f）→ %s"
            % (zr, MIN_Z, sh_nat, sh_neg, REPRO_MAX_SHIFT,
               "過" if g3["pass"] else "**不過**"))
    out["G3_reproducibility"] = g3
    if not g3["pass"]:
        out["verdict"] = {"call": "VOID_not_reproducible",
                          "reason": "AF3 換 seeds 之後對照格不重現"}
        log("*** 判定：VOID_not_reproducible ***")
        return write(1)

    # --- G4 解析度：55 格裡至少一格與 D1_best 有可偵測差異 ---
    res = []
    for t in ALL_TARGETS:
        a = dfo[(dfo.target == t) & (dfo.binder == REF)].iptm.values
        nsd = ov(NEG, t, "iptm_sd")
        for b in MUTANTS:
            x = dfn[(dfn.target == t) & (dfn.binder == b)].iptm.values
            if len(a) < 2 or len(x) < 2:
                continue
            p = float(ttest_ind(a, x, equal_var=False).pvalue)
            d = float(x.mean() - a.mean())
            res.append({"target": t, "binder": b, "delta_vs_D1": d, "p": p,
                        "abs_delta_in_scram_sd": (abs(d) / nsd if nsd > 0
                                                  else float("nan")),
                        "resolved": bool(p < G4_P and nsd > 0
                                         and abs(d) >= G4_SD * nsd)})
    n_res = sum(r["resolved"] for r in res)
    near = [r for r in res if np.isfinite(r["abs_delta_in_scram_sd"])
            and r["abs_delta_in_scram_sd"] <= 1.0]
    out["G4_resolution"] = {"p_threshold": G4_P, "sd_threshold": G4_SD,
                            "n_resolved_cells": n_res, "n_cells": len(res),
                            "resolved": [r for r in res if r["resolved"]],
                            "pass": bool(n_res >= 1)}
    out["H3_near_neutral"] = {
        "frac_within_1_scram_sd": (len(near) / len(res)) if res else float("nan"),
        "n_cells": len(res), "threshold_in_prereg": 0.80}
    log("G4 解析度：%d/%d 格與 D1_best 有可偵測差異（p < %g 且 |Δ| ≥ %.1f 個打亂 sd）→ %s"
        % (n_res, len(res), G4_P, G4_SD, "過" if n_res >= 1 else "**不過**"))
    log("H3 近中性：%.1f%% 的格落在 1 個打亂 sd 之內（事先預測 ≥ 80%%）"
        % (100.0 * len(near) / len(res) if res else float("nan")))

    # --- H1 原始完整規格 ---
    rows = []
    for b in MUTANTS:
        marg = []
        for t in AP1:
            d = nv(b, t) - ov(NAT, t)
            marg.append({"target": t, "cand": nv(b, t), "native": ov(NAT, t),
                         "delta": d, "pass": bool(d <= 0)})
        zg, zk = z_new(b, "MAFG"), z_new(b, "MAFK")
        n_ok = sum(m["pass"] for m in marg)
        rows.append({"binder": b, "margins": marg, "n_AP1_pass": n_ok,
                     "z_MAFG": zg, "z_MAFK": zk,
                     "retained_pass": bool(np.isfinite(zg) and np.isfinite(zk)
                                           and zg >= MIN_Z and zk >= MIN_Z),
                     "violations": [m["target"] for m in marg if not m["pass"]],
                     "worst_target": max(marg, key=lambda m: m["delta"])["target"],
                     "sum_positive_margin": float(sum(max(0.0, m["delta"])
                                                      for m in marg)),
                     "spec_pass": bool(n_ok == len(AP1)
                                       and np.isfinite(zg) and np.isfinite(zk)
                                       and zg >= MIN_Z and zk >= MIN_Z)})
    n_spec = sum(r["spec_pass"] for r in rows)
    out["H1_full_spec"] = {"rows": rows, "n_pass": n_spec, "n_total": len(MUTANTS)}
    log("\nH1 原始完整規格（六個 AP-1 邊際 ＋ 小 Maf 保留）：")
    for r in rows:
        log("  %-12s AP-1 過 %d/6  MafG z %6.2f  MafK z %6.2f  違規 %s  %s"
            % (r["binder"], r["n_AP1_pass"], r["z_MAFG"], r["z_MAFK"],
               ",".join(r["violations"]) or "無", "**過**" if r["spec_pass"] else "不過"))
    log("  五個裡過 %d 個" % n_spec)

    # --- 排序預測：AF3 眼中違規最少的突變體 ---
    best = min(rows, key=lambda r: (len(r["violations"]), r["sum_positive_margin"]))
    # M_R70A 的同一組數字來自步驟 294（已知值），只作為比較基準列出
    r70 = {"binder": "M_R70A（步驟 294 已知值）",
           "n_AP1_pass": sum(1 for t in AP1 if ov("M_R70A", t) - ov(NAT, t) <= 0)
           if (go.binder == "M_R70A").any() else None}
    out["ranking_prediction"] = {"predicted_best_is_not_M_R70A": True,
                                 "observed_best": best["binder"],
                                 "hit": bool(best["binder"] != "M_R70A"),
                                 "note": "五個全不過時仍可比誰違規最少",
                                 "M_R70A_reference": r70}
    log("排序：AF3 眼中違規最少的是 %s（違規 %d 個、正邊際總和 %.4f）"
        % (best["binder"], len(best["violations"]), best["sum_positive_margin"]))

    # --- 機制預測：M_RRRtoEEE 的 MafF z 會是五個裡最低 ---
    zf = {b: z_new(b, "MAFF") for b in MUTANTS}
    lowest = min(zf, key=lambda k: (zf[k] if np.isfinite(zf[k]) else 1e9))
    out["mechanism_prediction_MAFF"] = {
        "z_MAFF": zf, "lowest": lowest, "predicted": "M_RRRtoEEE",
        "hit": bool(lowest == "M_RRRtoEEE")}
    log("機制預測：MafF 的 z 最低者 = %s（預測 M_RRRtoEEE，%s）"
        % (lowest, "命中" if lowest == "M_RRRtoEEE" else "**沒中**"))

    # --- H2 跨模型一致性 ---
    ch = chai_margins()
    out["H2_cross_model"] = {"note": "五個突變體 × 六個 AP-1 = 30 個邊際"}
    if ch is not None:
        pair = []
        for b in MUTANTS:
            for t in AP1:
                if (b, t) in ch:
                    pair.append((nv(b, t) - ov(NAT, t), ch[(b, t)]))
        if len(pair) >= 6:
            a = np.array([p[0] for p in pair])
            c = np.array([p[1] for p in pair])
            r, p = spearmanr(a, c)
            out["H2_cross_model"].update({
                "n_margins": len(pair), "spearman": float(r), "p": float(p),
                "same_sign_frac": float(np.mean(np.sign(a) == np.sign(c)))})
            log("H2 跨模型：%d 個邊際的 Spearman = %.3f（p = %.2g）、同號比例 %.1f%%"
                % (len(pair), r, p, 100 * np.mean(np.sign(a) == np.sign(c))))
        else:
            out["H2_cross_model"]["n_margins"] = len(pair)

    # --- 總判定 ---
    if not out["G4_resolution"]["pass"]:
        out["verdict"] = {"call": "no_cross_model_power",
                          "reason": "AF3 在點突變這個尺度上分不出任何一格",
                          "not_a_refutation": True}
        log("\n*** 判定：no_cross_model_power ***")
        log("    **不得**寫成「AF3 否決了這五個」。")
    elif n_spec >= 1:
        out["verdict"] = {"call": "candidates_survive_both_models",
                          "n_pass": n_spec,
                          "survivors": [r["binder"] for r in rows if r["spec_pass"]]}
        log("\n*** 判定：candidates_survive_both_models（%d 個）***" % n_spec)
    else:
        out["verdict"] = {
            "call": "no_candidate_passes_two_model_spec",
            "reason": "五個突變體在 AF3 上全部不過原始完整規格",
            "caveat": "不得寫成「那一輪設計沒有價值」；被否決的是「單點／少數點就夠」"}
        log("\n*** 判定：no_candidate_passes_two_model_spec ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=3)
    ap.add_argument("--targets", default="")
    ap.add_argument("--repro", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--indir", default=OUT)
    ap.add_argument("--olddir", default=OLD)
    ap.add_argument("--reprodir", default=REPRO)
    ap.add_argument("--outstem", default=f"{RES}/295_af3_mutants")
    a = ap.parse_args()
    if a.verify_only:
        verify_sequences()
        return 0
    if a.score_only:
        return judge(a.indir, a.olddir, a.reprodir, a.outstem)
    if a.repro:
        os.makedirs(REPRO, exist_ok=True)
        return do_repro(a.gpu)
    tg = [t for t in a.targets.split(",") if t]
    unknown = [t for t in tg if t not in ALL_TARGETS]
    if unknown:
        raise SystemExit("[295] 不認得的 target：%s" % unknown)
    if not tg:
        raise SystemExit("[295] 要給 --targets 或 --repro 或 --score_only")
    os.makedirs(OUT, exist_ok=True)
    return do_run(tg, a.gpu)


if __name__ == "__main__":
    sys.exit(main())
