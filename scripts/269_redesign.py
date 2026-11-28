#!/usr/bin/env python
"""步驟 269：對 `FOSL1` 缺口的理性再設計 —— Chai-1 評分八個事先固定的突變體。

規則來自 `results/269_PREREGISTRATION.md`（在跑之前提交，commit 55ccc6c）。
突變位點來自步驟 268 的接觸頻率分析（零新運算）。

用法（單一 target，供排程器切給多個 worker 共用同一個 tag）：
    python 269_redesign.py --gpu {GPU} --targets FOSL1 --samples 20
全部跑完後收分數與判定：
    python 269_redesign.py --score_only --targets MAFG,MAFK,FOSL1,FOS
"""
import argparse
import glob
import json
import os
import random
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
AUX = f"{BASE}/data/aux/uniprot"
TAG = "_mut"
OUT = f"{RES}/150_chai{TAG}"
# **必須與 `scripts/150_chai_specificity.py` 完全一致**（那支是 28, 7）。
# 2026-11-28 我在這裡寫成 20, 20，整批 44 個複合體量到的是另一個分子，
# 被守門 C2（同批未突變 D1_best 必須重現缺口）擋下 → VOID_controls_failed。
# 改這兩個數字等於改變會動到科學結論的分析設定，不要單獨改。
UP, DOWN = 28, 7
ALL_TARGETS = ["MAFG", "MAFK", "FOSL1", "FOS"]

# 事先固定的突變（1-based 位置）
MUTS = {
    "M_R70A": [(70, "A")],
    "M_E67A": [(67, "A")],
    "M_R86A": [(86, "A")],
    "M_RRRtoAAA": [(86, "A"), (87, "A"), (88, "A")],
    "M_allArgA": [(70, "A"), (86, "A"), (87, "A"), (88, "A")],
    "M_R70E": [(70, "E")],
    "M_RRRtoEEE": [(86, "E"), (87, "E"), (88, "E")],
    "M_R70A_E67A": [(70, "A"), (67, "A")],
}
# 與 `scripts/150_chai_specificity.py` 第 40 行逐字相同的天然 NRF2 片段。
# 不要改成由 UniProt 重新推導 —— 那會換成另一個分子（實測差 99 vs 108 aa）。
NRF2_150 = ("HLTRDELRAKALHIPFPVEKIINLPVVDFNEMMSKEQFNEAQLALIRDIRRRRGKNKVAAQNCRKRK"
            "LENNIVELEQDLDHLKDEKEKLLKEKGENDKSLHLLKKQLS")


def log(*a):
    print("[269]", *a, flush=True)


def frag(gene):
    d = json.load(open(f"{AUX}/{gene}.json"))
    s = d["sequence"]["value"]
    dom = [f for f in d.get("features", [])
           if f["type"] == "Domain" and f.get("description") == "bZIP"][0]
    a = dom["location"]["start"]["value"]
    b = dom["location"]["end"]["value"]
    return s[max(0, a - UP - 1):min(len(s), b + DOWN)]


def apply_mut(seq, muts):
    L = list(seq)
    for pos, aa in muts:
        if not (1 <= pos <= len(L)):
            raise SystemExit("突變位置 %d 超出序列長度 %d" % (pos, len(L)))
        L[pos - 1] = aa
    return "".join(L)


def binders():
    meta = json.load(open(f"{RES}/87_meta.json"))
    d1 = meta["R1_mafg_dna_block_90_2_model_1_m4"]["seq"]
    # 天然 NRF2 必須與步驟 150 **逐字相同**。
    # 2026-11-28：這裡原本寫 frag("NFE2L2")（bZIP 域 99 aa），但 150 用的是
    # 一段寫死的 108 aa 序列，所以 C1／C2 的參照根本不是同一個分子。
    # 直接引用 150 的常數，不要重新推導。
    nrf2 = NRF2_150
    rng = random.Random(1)
    sc = list(d1)
    rng.shuffle(sc)
    B = {"D1_best": d1, "CTRLPOS_NRF2": nrf2, "CTRLNEG_scram": "".join(sc)}
    for nm, mu in MUTS.items():
        B[nm] = apply_mut(d1, mu)
        # 自檢：突變後長度不變、且確實只有指定位置不同
        diff = [i + 1 for i, (a, b) in enumerate(zip(d1, B[nm])) if a != b]
        assert len(B[nm]) == len(d1), nm
        assert set(diff) == set(p for p, _ in mu), (nm, diff)
    return B


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", default="3")
    ap.add_argument("--samples", type=int, default=20)
    ap.add_argument("--targets", default=",".join(ALL_TARGETS))
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--binders", default="",
                    help="只跑這些 binder（逗號分隔）。用來把同一個 tag 的工作"
                         "切成**互斥**的子集給多個 worker —— 不可用重複子集，"
                         "因為兩個行程寫同一個輸出目錄會互相破壞。")
    a = ap.parse_args()
    os.environ["CUDA_VISIBLE_DEVICES"] = a.gpu
    os.makedirs(OUT, exist_ok=True)
    tgts = [t.strip() for t in a.targets.split(",") if t.strip()]
    B = binders()
    if a.binders:
        want = [x.strip() for x in a.binders.split(",") if x.strip()]
        miss = [x for x in want if x not in B]
        if miss:
            raise SystemExit("未知的 binder：%s" % miss)
        B = {k: v for k, v in B.items() if k in want}
    log("binder %d 個（含突變體）｜target %s" % (len(B), tgts))

    if not a.score_only:
        tseq = {t: frag(t) for t in tgts}
        from chai_lab.chai1 import run_inference
        import torch
        combos = {f"{t}__{b}": (tseq[t], s) for t in tgts for b, s in B.items()}
        for i, (nm, (ts, bs)) in enumerate(sorted(combos.items()), 1):
            od = Path(f"{OUT}/{nm}")
            if len(list(od.glob("scores.model_idx_*.npz"))) >= a.samples:
                log("[%2d/%d] %s 已完整，跳過" % (i, len(combos), nm))
                continue
            od.mkdir(parents=True, exist_ok=True)
            fa = Path(f"{OUT}/{nm}.fasta")
            fa.write_text(f">protein|name=A\n{ts}\n>protein|name=B\n{bs}\n")
            log("[%2d/%d] %s …" % (i, len(combos), nm))
            try:
                run_inference(fasta_file=fa, output_dir=od,
                              num_trunk_recycles=3, num_diffn_timesteps=200,
                              num_diffn_samples=a.samples, seed=0,
                              use_esm_embeddings=True, use_msa_server=False,
                              device="cuda:0", low_memory=True)
            except Exception as e:
                log("  失敗:", type(e).__name__, str(e)[:250])
            torch.cuda.empty_cache()
        return 0

    # ------------------------------------------------ 收分數與判定 ---
    rows = []
    for t in tgts:
        for b in B:
            nm = f"{t}__{b}"
            for f in sorted(glob.glob(f"{OUT}/{nm}/scores.model_idx_*.npz")):
                z = np.load(f)
                k = {x: z[x] for x in z.files}
                rows.append({"target": t, "binder": b,
                             "iptm": float(np.asarray(k["iptm"]).ravel()[0])})
    if not rows:
        log("沒有任何結果"); return 1
    D = pd.DataFrame(rows)
    D.to_csv(f"{RES}/150_chai_raw{TAG}.csv", index=False)
    S = (D.groupby(["binder", "target"])
          .agg(n=("iptm", "size"), iptm_mean=("iptm", "mean"),
               iptm_sd=("iptm", "std")).reset_index())
    S.to_csv(f"{RES}/150_chai_summary{TAG}.csv", index=False)

    def val(b, t, col="iptm_mean"):
        m = S[(S.binder == b) & (S.target == t)]
        return float(m[col].iloc[0]) if len(m) else np.nan

    def z(b, t):
        ns, nsd = val("CTRLNEG_scram", t), val("CTRLNEG_scram", t, "iptm_sd")
        return (val(b, t) - ns) / nsd if nsd and np.isfinite(nsd) and nsd > 0 else np.nan

    out = {"prereg": "results/269_PREREGISTRATION.md", "n_samples": a.samples,
           "mutations": {k: v for k, v in MUTS.items()},
           "summary": S.to_dict(orient="records")}
    c0 = bool(all(abs(z("CTRLNEG_scram", t)) < 1e-9 for t in tgts))
    c1 = bool(z("CTRLPOS_NRF2", "MAFG") >= 2.0)
    ref_gap = bool(val("D1_best", "FOSL1") > val("CTRLPOS_NRF2", "FOSL1"))
    out["C0_scale"] = {"pass": c0}
    out["C1_positive_control"] = {"z_NRF2_MAFG": z("CTRLPOS_NRF2", "MAFG"), "pass": c1}
    out["C2_reference_reproduces_gap"] = {
        "D1_FOSL1": val("D1_best", "FOSL1"),
        "NRF2_FOSL1": val("CTRLPOS_NRF2", "FOSL1"), "pass": ref_gap}
    log("\nC0 尺度自檢 → %s" % ("過" if c0 else "不過"))
    log("C1 天然 NRF2 → MAFG 的 z = %.2f → %s" % (z("CTRLPOS_NRF2", "MAFG"),
                                                  "過" if c1 else "不過"))
    log("C2 未突變 D1_best 在 FOSL1 上 %.4f vs 天然 %.4f → %s"
        % (val("D1_best", "FOSL1"), val("CTRLPOS_NRF2", "FOSL1"),
           "重現缺口" if ref_gap else "**未重現，批次不可比**"))
    if not (c0 and c1 and ref_gap):
        out["verdict"] = "VOID_controls_failed"
        log("\n*** 判定：VOID_controls_failed ***")
        json.dump(out, open(f"{RES}/269_redesign.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    nrf_fosl1 = val("CTRLPOS_NRF2", "FOSL1")
    nrf_fos = val("CTRLPOS_NRF2", "FOS")
    log("\n=== 突變體判定（S1 MafG z≥2、S2 MafK z≥2、"
        "S3 FOSL1 ≤ %.4f、S4 FOS ≤ %.4f）===" % (nrf_fosl1, nrf_fos))
    log("%-14s %9s %9s %11s %11s %6s"
        % ("binder", "MafG z", "MafK z", "FOSL1 iptm", "FOS iptm", "成功"))
    res = {}
    for b in ["D1_best"] + list(MUTS):
        s1 = z(b, "MAFG") >= 2.0
        s2 = z(b, "MAFK") >= 2.0
        s3 = val(b, "FOSL1") <= nrf_fosl1
        s4 = val(b, "FOS") <= nrf_fos if np.isfinite(nrf_fos) else True
        ok = bool(s1 and s2 and s3 and s4)
        res[b] = {"z_MAFG": z(b, "MAFG"), "z_MAFK": z(b, "MAFK"),
                  "iptm_FOSL1": val(b, "FOSL1"), "iptm_FOS": val(b, "FOS"),
                  "S1": bool(s1), "S2": bool(s2), "S3": bool(s3), "S4": bool(s4),
                  "success": ok}
        log("%-14s %9.2f %9.2f %11.4f %11.4f %6s"
            % (b, z(b, "MAFG"), z(b, "MAFK"), val(b, "FOSL1"), val(b, "FOS"),
               "**是**" if ok else ""))
    out["per_binder"] = res
    winners = [b for b, v in res.items() if v["success"] and b != "D1_best"]
    out["verdict"] = {"successful_mutants": winners,
                      "call": ("redesign_succeeded" if winners
                               else "no_mutant_meets_spec")}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    if winners:
        log("    滿足 S1–S4 的突變體：%s" % winners)
        log("    這是這個專案第一個在有實證依據的規格下合格的候選。")
    else:
        log("    依預先註冊：接觸頻率不足以指認可突變的位點 →")
        log("    下一步改用能量分解（逐殘基 in-silico 丙胺酸掃描的 ΔΔG），")
        log("    **而不是再多試幾個突變**。")
    json.dump(out, open(f"{RES}/269_redesign.json", "w"), indent=2, ensure_ascii=False)
    log("\n→ results/269_redesign.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
