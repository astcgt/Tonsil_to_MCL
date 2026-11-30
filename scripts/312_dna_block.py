#!/usr/bin/env python
"""步驟 312：直接測「擋不擋得住 DNA」—— 本專案第一次測真正在意的那件事。

規則來自 `results/312_PREREGISTRATION.md`（跑之前提交，commit a04bdcb）。
蛋白質序列全部唯讀既有檔案；DNA 序列的構造方式寫在預先註冊裡（透明、可複製）。

用法：
    env/tonsilmcl/bin/python -I scripts/312_dna_block.py --verify_only
    env/tonsilmcl/bin/python -I scripts/312_dna_block.py --gpu 3 --cells A1_MAFG2_WT
    env/tonsilmcl/bin/python -I scripts/312_dna_block.py --score_only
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

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
WORK = "/var/tmp/af3_312"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"
SEEDS = [1, 2, 3, 4]
EXPECT_N = 20

# --- DNA（事先寫死，構造方式見預先註冊）---
CORE_WT = "GTGACTCAGCT"          # Sengoku 2022 的 CsMBE 共識，歧義位 A/G→G、G/C→C
CORE_MUT = "GTGTCACAGCT"         # 兩個取代（第 4、6 位），GC 含量不變，破壞 TGACTCA
FLANK5, FLANK3 = "CTACAG", "TGTCAC"   # 我自己指定的固定側翼（任意，如此聲明）
COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


DNA_WT = FLANK5 + CORE_WT + FLANK3
DNA_MUT = FLANK5 + CORE_MUT + FLANK3

# --- 七格（鏈 A 固定是 MAFG；鏈 B 是第二條蛋白；C／D 是 DNA 雙股）---
CELLS = {
    "A1_MAFG2_WT":      {"B": "MAFG", "dna": "WT"},
    "A2_NRF2_MAFG_WT":  {"B": "CTRLPOS_NRF2", "dna": "WT"},
    "A3_MAFG2_MUT":     {"B": "MAFG", "dna": "MUT"},
    "C1_MAFG1_WT":      {"B": None, "dna": "WT"},
    "B1_D1best_MAFG_WT": {"B": "D1_best", "dna": "WT"},
    "B2_MR70A_MAFG_WT": {"B": "M_R70A", "dna": "WT"},
    "B3_SCRAM_MAFG_WT": {"B": "CTRLNEG_scram", "dna": "WT"},
}
KNOWN_POS = ["A1_MAFG2_WT", "A2_NRF2_MAFG_WT"]
NULLS = ["A3_MAFG2_MUT", "C1_MAFG1_WT"]
QUESTION = ["B1_D1best_MAFG_WT", "B2_MR70A_MAFG_WT"]
H1_FRACTION = 0.50               # H1：至少走完已知可偵測差距的一半
V7_MIN_FRACTION = 0.10


def log(*a):
    print("[312]", *a, flush=True)


def read_fasta(target, binder):
    p = Path(f"{CHAI}/{target}__{binder}.fasta")
    ch, cur = [], None
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = []
            ch.append(cur)
        else:
            cur.append(line)
    return "".join(ch[0]), "".join(ch[1])


def sequences():
    tgt, _ = read_fasta("MAFG", "D1_best")
    out = {"MAFG": tgt}
    for b in ("D1_best", "M_R70A", "CTRLPOS_NRF2", "CTRLNEG_scram"):
        out[b] = read_fasta("MAFG", b)[1]
    return out


def verify():
    S = sequences()
    if len(S["MAFG"]) != 99:
        raise SystemExit("[312] MAFG 片段不是 99 aa → 不跑")
    # bZIP 域 51–114（UniProt O15525），片段為全長 23–121，應完整包住
    d = json.load(open(f"{BASE}/data/aux/uniprot/MAFG.json"))
    full = d["sequence"]["value"]
    i = full.find(S["MAFG"])
    if i < 0:
        raise SystemExit("[312] MAFG 片段不在 UniProt 全長序列裡 → 不跑")
    a, b = i + 1, i + len(S["MAFG"])
    if not (a <= 51 and b >= 114):
        raise SystemExit("[312] 片段 %d-%d 沒有完整包住 bZIP 域 51-114 → 不跑" % (a, b))
    log("G1 MAFG 片段 99 aa，全長 %d-%d，完整包住 bZIP 域 51-114  過" % (a, b))
    for nm, s in (("WT", DNA_WT), ("MUT", DNA_MUT)):
        if len(s) != 23:
            raise SystemExit("[312] DNA %s 長度 %d ≠ 23 → 不跑" % (nm, len(s)))
        if rc(rc(s)) != s:
            raise SystemExit("[312] DNA %s 的反向互補不自洽 → 不跑" % nm)
    gcw = sum(c in "GC" for c in DNA_WT)
    gcm = sum(c in "GC" for c in DNA_MUT)
    diff = [i + 1 for i in range(23) if DNA_WT[i] != DNA_MUT[i]]
    if gcw != gcm:
        raise SystemExit("[312] 突變型 GC 含量 %d ≠ 野生型 %d → 不跑" % (gcm, gcw))
    if len(diff) != 2:
        raise SystemExit("[312] 突變型與野生型差 %d 個位置（事先寫死 2）→ 不跑"
                         % len(diff))
    if CORE_WT in DNA_MUT or "TGACTCA" in DNA_MUT:
        raise SystemExit("[312] 突變型仍含 TGACTCA 核心 → 不跑")
    log("G1 DNA 野生型 %s（GC %d）、突變型 %s（GC %d），差 %s 兩處，"
        "核心已破壞  過" % (DNA_WT, gcw, DNA_MUT, gcm, diff))
    log("G1 過（%d 格待跑）" % len(CELLS))
    return S


def write_input(name, S):
    os.makedirs(IN, exist_ok=True)
    spec = CELLS[name]
    seqs = [{"protein": {"id": "A", "sequence": S["MAFG"], "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}}]
    if spec["B"]:
        seqs.append({"protein": {"id": "B", "sequence": S[spec["B"]],
                                 "unpairedMsa": "", "pairedMsa": "",
                                 "templates": []}})
    dna = DNA_WT if spec["dna"] == "WT" else DNA_MUT
    seqs.append({"dna": {"id": "C", "sequence": dna}})
    seqs.append({"dna": {"id": "D", "sequence": rc(dna)}})
    j = {"name": name, "modelSeeds": SEEDS, "sequences": seqs,
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    json.dump(j, open(p, "w"), indent=1)
    return p


def n_done(name):
    return len(glob.glob(f"{OUT}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def do_run(cells, gpu):
    S = verify()
    os.makedirs(OUT, exist_ok=True)
    bad = []
    for name in cells:
        if n_done(name) >= EXPECT_N:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
            continue
        jp = write_input(name, S)
        od = f"{OUT}/{name}"
        os.makedirs(od, exist_ok=True)
        env = dict(os.environ)
        env["LD_LIBRARY_PATH"] = AF3_COMPAT
        env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
        env["CUDA_VISIBLE_DEVICES"] = str(gpu)
        lg = f"{RES}/312_run_{name}.log"
        with open(lg, "w") as fh:
            rcode = subprocess.call(
                [AF3_PY, AF3_RUN, f"--json_path={jp}", f"--output_dir={od}",
                 f"--model_dir={AF3_MODEL}", "--run_data_pipeline=false",
                 "--run_inference=true"], env=env, stdout=fh,
                stderr=subprocess.STDOUT)
        got = n_done(name)
        if rcode != 0 or got < EXPECT_N:
            log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rcode, got,
                                                       EXPECT_N, lg))
            bad.append(name)
        else:
            log("  %s 完成（%d 樣本）" % (name, got))
    return 1 if bad else 0


def pick(name):
    ds = [d for d in glob.glob(f"{OUT}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= EXPECT_N:
            return d
    return ds[0] if ds else None


def cell_readout(name):
    """`dna_mafg`：每個 DNA token 對 A 鏈的最大接觸機率之平均；`dna_partner` 同理對 B。"""
    d = pick(name)
    if d is None:
        return None
    rows = []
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
        dna = np.isin(ch, ["C", "D"])
        A, B = ch == "A", ch == "B"
        if not dna.any() or not A.any():
            continue
        r = {"dna_mafg": float(cp[np.ix_(dna, A)].max(axis=1).mean())}
        r["dna_partner"] = (float(cp[np.ix_(dna, B)].max(axis=1).mean())
                            if B.any() else float("nan"))
        rows.append(r)
    if not rows:
        return None
    df = pd.DataFrame(rows)
    return {"n": len(df),
            "dna_mafg": float(df.dna_mafg.mean()),
            "dna_mafg_sd": float(df.dna_mafg.std(ddof=1)) if len(df) > 1 else 0.0,
            "dna_partner": float(df.dna_partner.mean()),
            "dna_partner_sd": (float(df.dna_partner.std(ddof=1))
                               if len(df) > 1 and df.dna_partner.notna().any()
                               else 0.0),
            "samples": df.dna_mafg.tolist()}


def shape_note(v):
    v = np.sort(np.asarray(v, float))
    sd = float(v.std(ddof=1)) if len(v) > 2 else float("nan")
    gap = float(np.max(np.diff(v))) if len(v) > 1 else float("nan")
    return {"sd": sd, "max_gap": gap,
            "suspected_multimodal": bool(np.isfinite(gap) and np.isfinite(sd)
                                         and gap > sd)}


def judge(outstem):
    out = {"prereg": "results/312_PREREGISTRATION.md",
           "dna_wt": DNA_WT, "dna_mut": DNA_MUT,
           "dna_construction": ("核心 = Sengoku 2022 的 CsMBE 共識（歧義位 A/G→G、"
                                "G/C→C）；側翼是作者自行指定的固定 6 bp（任意）"),
           "readout": ("dna_mafg = 每個 DNA token 對 MAFG 鏈的最大接觸機率之平均；"
                       "dna_partner 同理對第二條蛋白鏈"),
           "cells": {}}
    R = {}
    for name in CELLS:
        r = cell_readout(name)
        out["cells"][name] = r["n"] if r else 0
        if r:
            R[name] = r

    def write(code):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        if R:
            pd.DataFrame([{"cell": k, **{kk: vv for kk, vv in v.items()
                                         if kk != "samples"}}
                          for k, v in R.items()]).to_csv(f"{outstem}.csv",
                                                         index=False)
        return code

    missing = [k for k in CELLS if k not in R or R[k]["n"] < EXPECT_N]
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** 還沒跑完或樣本不足：%s ***" % missing)
        return write(1)

    log("\n讀數（n=20／格）：")
    log("%-22s %-18s %-18s" % ("格", "dna_mafg", "dna_partner"))
    for k in CELLS:
        log("%-22s %.4f ± %.4f    %s" % (
            k, R[k]["dna_mafg"], R[k]["dna_mafg_sd"],
            ("%.4f ± %.4f" % (R[k]["dna_partner"], R[k]["dna_partner_sd"]))
            if np.isfinite(R[k]["dna_partner"]) else "（無第二條蛋白鏈）"))

    # V2／V3：兩個虛無對照的分布
    out["V2_V3_nulls"] = {k: shape_note(R[k]["samples"]) for k in NULLS}
    for k in NULLS:
        s = out["V2_V3_nulls"][k]
        if not (np.isfinite(s["sd"]) and s["sd"] > 0):
            log("    **%s 的樣本變異為零** —— 該對照不可用" % k)
        elif s["suspected_multimodal"]:
            log("    %s 的樣本疑似多峰（間隔 %.4f > sd %.4f）" % (k, s["max_gap"], s["sd"]))

    # G3 已知答案守門
    a2, a1 = R["A2_NRF2_MAFG_WT"]["dna_mafg"], R["A1_MAFG2_WT"]["dna_mafg"]
    a3, c1 = R["A3_MAFG2_MUT"]["dna_mafg"], R["C1_MAFG1_WT"]["dna_mafg"]
    g3 = bool(a2 > a3 and a2 > c1 and a1 > a3)
    out["G3_known_answers"] = {"A2": a2, "A1": a1, "A3_mutDNA": a3,
                               "C1_monomer": c1, "pass": g3}
    log("\nG3 已知答案：A2 天然三元 %.4f；A1 同二聚體 %.4f；"
        "A3 突變 DNA %.4f；C1 單體 %.4f → %s"
        % (a2, a1, a3, c1, "過" if g3 else "**不過**"))
    if not g3:
        out["verdict"] = {
            "call": "VOID_control_failed",
            "reason": "AF3 在這個系統上重現不出已知的 DNA 結合，B 的答案不可信"}
        log("*** 判定：VOID_control_failed ***")
        return write(0)

    known_gap = a2 - max(a3, c1)
    out["V7_scale"] = {"known_detectable_gap": known_gap,
                       "min_fraction": V7_MIN_FRACTION}
    rows = []
    for k in QUESTION:
        v = R[k]["dna_mafg"]
        drop = a2 - v
        frac = drop / known_gap if known_gap > 0 else float("nan")
        rows.append({"cell": k, "dna_mafg": v, "drop_vs_A2": drop,
                     "fraction_of_known_gap": frac,
                     "blocks": bool(frac >= H1_FRACTION),
                     "underpowered_by_V7": bool(np.isfinite(frac)
                                                and abs(frac) < V7_MIN_FRACTION)})
    out["H1_blocking"] = {"known_gap": known_gap, "threshold_fraction": H1_FRACTION,
                          "rows": rows,
                          "n_blocking": sum(1 for r in rows if r["blocks"])}
    log("\nH1 擋 DNA（已知可偵測差距 = A2 − max(A3, C1) = %.4f）：" % known_gap)
    for r in rows:
        log("  %-22s dna_mafg %.4f，比 A2 低 %.4f（已知差距的 %.0f%%）→ %s"
            % (r["cell"], r["dna_mafg"], r["drop_vs_A2"],
               100 * r["fraction_of_known_gap"],
               "**擋住**" if r["blocks"] else "沒擋住"))
        if r["underpowered_by_V7"]:
            log("      **依 V7：幅度不足已知差距的 10%，本批次對這一格無檢定力**")

    # H2 最壞情況
    h2 = []
    for k in QUESTION:
        v = R[k]["dna_partner"]
        h2.append({"cell": k, "dna_partner": v,
                   "vs_scram": v - R["B3_SCRAM_MAFG_WT"]["dna_partner"],
                   "vs_natural_NRF2": v - R["A2_NRF2_MAFG_WT"]["dna_partner"],
                   "worst_case": bool(
                       v > R["B3_SCRAM_MAFG_WT"]["dna_partner"]
                       and v > R["A2_NRF2_MAFG_WT"]["dna_partner"])})
    out["H2_worst_case"] = {"rows": h2,
                            "any_worst_case": any(r["worst_case"] for r in h2)}
    log("\nH2 最壞情況（設計序列自己去接觸 DNA）：")
    for r in h2:
        log("  %-22s dna_partner %.4f（打亂 %+.4f、天然 NRF2 %+.4f）→ %s"
            % (r["cell"], r["dna_partner"], r["vs_scram"], r["vs_natural_NRF2"],
               "**最壞情況成立**" if r["worst_case"] else "否"))

    nb = out["H1_blocking"]["n_blocking"]
    if out["H2_worst_case"]["any_worst_case"]:
        out["verdict"] = {
            "call": "designed_binder_engages_DNA_itself",
            "severity": "比 H1 判否更嚴重",
            "meaning": ("設計序列自己接觸 DNA 的程度高於打亂對照與天然 NRF2 —— "
                        "可能造出了新的 DNA 結合二聚體，而不是擋住它")}
        log("\n*** 判定：designed_binder_engages_DNA_itself ***")
    elif nb == len(QUESTION):
        out["verdict"] = {"call": "blocks_dna_engagement", "n": nb,
                          "caveat": ("這是預測的幾何，不是親和力也不是細胞功能；"
                                     "與選擇性是兩個獨立問題")}
        log("\n*** 判定：blocks_dna_engagement ***")
    elif nb > 0:
        out["verdict"] = {"call": "partial_blocking", "n": nb}
        log("\n*** 判定：partial_blocking（%d/%d）***" % (nb, len(QUESTION)))
    else:
        out["verdict"] = {"call": "does_not_block_dna_engagement",
                          "meaning": ("設計序列佔住二聚化表面，但 DNA 仍被接觸 —— "
                                      "二聚化當作擋 DNA 的代理不成立")}
        log("\n*** 判定：does_not_block_dna_engagement ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=3)
    ap.add_argument("--cells", default="")
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--outstem", default=f"{RES}/312_dna_block")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(a.outstem)
    cs = [c for c in a.cells.split(",") if c] or list(CELLS)
    unknown = [c for c in cs if c not in CELLS]
    if unknown:
        raise SystemExit("[312] 不認得的格：%s" % unknown)
    return do_run(cs, a.gpu)


if __name__ == "__main__":
    sys.exit(main())
