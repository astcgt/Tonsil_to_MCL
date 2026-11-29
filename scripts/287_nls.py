#!/usr/bin/env python
"""步驟 287：接上核定位訊號之後，`M_R70A` 還黏得住、還有選擇性嗎。

規則來自 `results/287_PREREGISTRATION.md`（在跑之前提交，commit 7bf3c88）。
序列構造與既有批次**逐字相同**（開跑前驗證 14 條，不同就不跑）。
**只寫自己的輸出**（`results/150_chai_nls/`、`287_*`）—— 不觸發、不改寫別支的檔案。

用法：
    python 287_nls.py --gpu {GPU} --targets MAFG --binders M_R70A,M_R70A_Nnls --samples 20
    python 287_nls.py --score_only
"""
# preflight-env: env/protdes
import argparse
import glob
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
OUT = f"{RES}/150_chai_nls"

# SV40 large T antigen 的核定位訊號 —— 教科書級標準元件，直接採用。
NLS = "PKKKRKV"
LINKER = "GGSGGS"          # 柔性連接子

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
RECORD_ONLY = ["MAFF", "BACH1", "NFE2L2"]
CAND = "M_R70A"
NLS_VARIANTS = ["M_R70A_Nnls", "M_R70A_Cnls"]
REFS = ["D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
MIN_Z = 2.0
EXPECT_N = 20

import importlib.util as _u
_sp = _u.spec_from_file_location("_m269", os.path.join(BASE, "scripts",
                                                       "269_redesign.py"))
_m269 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m269)
except SystemExit:
    pass


def log(*a):
    print("[287]", *a, flush=True)


def binders():
    B0 = _m269.binders()
    cand = B0[CAND]
    B = {CAND: cand,
         "M_R70A_Nnls": NLS + LINKER + cand,
         "M_R70A_Cnls": cand + LINKER + NLS}
    for r in REFS:
        B[r] = B0[r]
    # 自檢：NLS 版本必須只是在兩端加東西，本體一字不改
    assert B["M_R70A_Nnls"].endswith(cand), "N 端版本的本體被改動了"
    assert B["M_R70A_Cnls"].startswith(cand), "C 端版本的本體被改動了"
    assert len(B["M_R70A_Nnls"]) == len(cand) + len(NLS) + len(LINKER)
    return B


def verify(T, B):
    """**開跑前的硬性前提**：序列必須與既有批次逐字相同。"""
    bad = []
    for g, s in T.items():
        f = f"{RES}/150_chai_n20/{g}__CTRLPOS_NRF2.fasta"
        p = [x.strip().replace("\n", "")
             for x in re.split(r">[^\n]*\n", open(f).read()) if x.strip()]
        if p[0] != s:
            bad.append("%s：target 片段不同" % g)
    for b in REFS:
        f = f"{RES}/150_chai_n20/MAFG__{b}.fasta"
        p = [x.strip().replace("\n", "")
             for x in re.split(r">[^\n]*\n", open(f).read()) if x.strip()]
        if p[1] != B[b]:
            bad.append("%s：binder 序列不同" % b)
    if bad:
        raise SystemExit("序列驗證失敗，不跑：\n  " + "\n  ".join(bad))
    log("序列驗證：%d 個 target ＋ %d 個參照 binder 全部逐字相同"
        % (len(T), len(REFS)))


def collect():
    rows = []
    allb = [CAND] + NLS_VARIANTS + REFS
    for t in ALL_TARGETS:
        for b in allb:
            for f in sorted(glob.glob(f"{OUT}/{t}__{b}/scores.model_idx_*.npz")):
                try:
                    z = np.load(f)
                    rows.append({"target": t, "binder": b,
                                 "iptm": float(np.asarray(z["iptm"]).ravel()[0])})
                except Exception:
                    continue
    if not rows:
        raise SystemExit("沒有收到任何分數")
    D = pd.DataFrame(rows)
    S = (D.groupby(["binder", "target"])
          .agg(n=("iptm", "size"), iptm_mean=("iptm", "mean"),
               iptm_sd=("iptm", "std")).reset_index())
    S.to_csv(f"{RES}/287_summary.csv", index=False)
    return S


def judge(S):
    def val(b, t, col="iptm_mean"):
        m = S[(S.binder == b) & (S.target == t)]
        return float(m[col].iloc[0]) if len(m) else np.nan

    def z(b, t):
        ns, nsd = val("CTRLNEG_scram", t), val("CTRLNEG_scram", t, "iptm_sd")
        return ((val(b, t) - ns) / nsd
                if nsd and np.isfinite(nsd) and nsd > 0 else np.nan)

    def spec(b):
        over = {t: val(b, t) - val("CTRLPOS_NRF2", t) for t in AP1}
        viol = [t for t in AP1 if over[t] > 0]
        zg, zk = z(b, "MAFG"), z(b, "MAFK")
        return dict(binder=b, z_mafg=zg, z_mafk=zk,
                    **{"over_" + t: over[t] for t in AP1},
                    violations=";".join(viol),
                    full_pass=bool(zg >= MIN_Z and zk >= MIN_Z and not viol))

    allb = [CAND] + NLS_VARIANTS + REFS
    out = {"prereg": "results/287_PREREGISTRATION.md", "nls": NLS,
           "linker": LINKER, "targets": ALL_TARGETS}
    missing = [(b, t) for b in allb for t in ALL_TARGETS
               if not np.isfinite(val(b, t))]
    short = S[S.n < EXPECT_N]
    out["coverage"] = {"n_missing": len(missing),
                       "n_short_sampled": int(len(short)),
                       "missing": ["%s__%s" % (t, b) for b, t in missing[:20]]}
    log("覆蓋度：缺 %d / %d 格｜取樣不足 %d 格"
        % (len(missing), len(allb) * len(ALL_TARGETS), len(short)))
    if missing or len(short):
        out["verdict"] = {"call": "INCOMPLETE_not_judged"}
        json.dump(out, open(f"{RES}/287_nls.json", "w"), indent=1,
                  ensure_ascii=False)
        log("*** 判定：INCOMPLETE_not_judged ***")
        return 0

    c0 = bool(all(abs(z("CTRLNEG_scram", t)) < 1e-9 for t in ALL_TARGETS))
    c1z = z("CTRLPOS_NRF2", "MAFG")
    c1 = bool(c1z >= MIN_Z)
    c2 = bool(val("D1_best", "FOSL1") > val("CTRLPOS_NRF2", "FOSL1"))
    cand_spec = spec(CAND)
    c3 = bool(cand_spec["full_pass"])
    out["C0_scale"] = {"pass": c0}
    out["C1_positive_control"] = {"z_NRF2_MAFG": float(c1z), "pass": c1}
    out["C2_batch_comparable"] = {
        "D1_FOSL1": val("D1_best", "FOSL1"),
        "NRF2_FOSL1": val("CTRLPOS_NRF2", "FOSL1"), "pass": c2}
    out["C3_candidate_reproduces"] = {**cand_spec, "pass": c3}
    log("\nC0 尺度自檢 → %s" % ("過" if c0 else "**否**"))
    log("C1 天然 NRF2 → MAFG 的 z = %.2f → %s" % (c1z, "過" if c1 else "**否**"))
    log("C2 批次可比性：D1_best 的 FOSL1 %.4f vs 天然 %.4f → %s"
        % (val("D1_best", "FOSL1"), val("CTRLPOS_NRF2", "FOSL1"),
           "重現缺口" if c2 else "**未重現**"))
    log("C3 候選本體 `%s` 在同批是否仍通過完整規格 → %s（違反：%s）"
        % (CAND, "過" if c3 else "**否**", cand_spec["violations"] or "無"))
    if not (c0 and c1 and c2 and c3):
        out["verdict"] = {"call": "VOID_controls_failed"}
        json.dump(out, open(f"{RES}/287_nls.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_controls_failed ***")
        return 0

    log("\n=== 兩個 NLS 版本（T3：六個 AP-1 每一個都要 ≤ 天然 NRF2）===")
    hdr = "%-14s %7s %7s  " % ("binder", "MafG z", "MafK z")
    hdr += " ".join("%8s" % t for t in AP1) + "   完整合格"
    log(hdr)
    rows = []
    for b in [CAND] + NLS_VARIANTS + ["D1_best"]:
        r = spec(b)
        rows.append(r)
        line = "%-14s %7.2f %7.2f  " % (b, r["z_mafg"], r["z_mafk"])
        line += " ".join("%+8.4f" % r["over_" + t] for t in AP1)
        line += "   %s" % ("**是**" if r["full_pass"]
                           else ("違反:" + r["violations"] if r["violations"]
                                 else "z 不足"))
        log(line)
    out["T_results"] = rows
    out["T4_record_only"] = {b: {t: z(b, t) for t in RECORD_ONLY}
                             for b in [CAND] + NLS_VARIANTS}
    log("\nT4（只記錄）%s 的 z：" % "／".join(RECORD_ONLY))
    for b in [CAND] + NLS_VARIANTS:
        log("  %-14s %s" % (b, "  ".join("%s %6.2f" % (t, z(b, t))
                                         for t in RECORD_ONLY)))
    pd.DataFrame(rows).to_csv(f"{RES}/287_nls.csv", index=False)
    passing = [r["binder"] for r in rows
               if r["binder"] in NLS_VARIANTS and r["full_pass"]]
    out["verdict"] = {
        "call": ("nls_compatible" if passing else "nls_breaks_selectivity"),
        "passing": passing, "n_tested": len(NLS_VARIANTS)}
    json.dump(out, open(f"{RES}/287_nls.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s —— 兩個 NLS 版本通過 %d 個 ***"
        % (out["verdict"]["call"], len(passing)))
    if passing:
        log("    通過：%s" % passing)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", default="3")
    ap.add_argument("--samples", type=int, default=EXPECT_N)
    ap.add_argument("--targets", default=",".join(ALL_TARGETS))
    ap.add_argument("--binders", default="")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    tgts = [t.strip() for t in a.targets.split(",") if t.strip()]
    T = {t: _m269.frag(t) for t in ALL_TARGETS}
    B = binders()
    verify(T, B)
    if a.score_only:
        return judge(collect())
    if a.binders:
        want = [x.strip() for x in a.binders.split(",") if x.strip()]
        miss = [x for x in want if x not in B]
        if miss:
            raise SystemExit("未知的 binder：%s" % miss)
        B = {k: v for k, v in B.items() if k in want}
    os.environ["CUDA_VISIBLE_DEVICES"] = a.gpu
    from chai_lab.chai1 import run_inference
    import torch
    combos = {f"{t}__{b}": (T[t], s) for t in tgts for b, s in B.items()}
    log("要跑 %d 個複合體（%d target × %d binder）"
        % (len(combos), len(tgts), len(B)))
    bad = []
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
        # **沈默不等於成功**：例外被吞掉以後要**數輸出**，不能只靠沒有拋例外。
        got = len(list(od.glob("scores.model_idx_*.npz")))
        if got < a.samples:
            log("  **未完成**：%s 只有 %d/%d 個取樣" % (nm, got, a.samples))
            bad.append((nm, got))
        torch.cuda.empty_cache()
    # 2026-11-29 修：原本不論有幾格失敗都 `return 0`，所以排程器把
    # `nls_JUND_g1`（卡 3 顯存不足，兩個 103 aa 的 NLS 變體失敗）記成 `ok`，
    # 而缺的三格只有在看守腳本數到 63/66 時才暴露。**失敗要讓 rc 看得出來。**
    if bad:
        log("本次有 %d 個複合體未完成：%s" % (len(bad), bad))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
