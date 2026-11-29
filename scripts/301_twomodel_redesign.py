#!/usr/bin/env python
"""步驟 301：多點重設計 —— 兩個模型都要過，外加一個檢驗模型本身的對照。

規則來自 `results/301_PREREGISTRATION.md`（開跑前提交，commit 25e85ba）。
設計位置與殘基來自步驟 299（兩個模型的 footprint 共識）與步驟 300
（Vinson 2006 BBA Table 1 的**實測**耦合能，與模型完全無關）。

**方法論前提**（寫在這裡因為它會跟著每一個結論走）：
`Mitic et al., Protein Science 2025`（PMC12723748）實測顯示 AlphaFold 的信心分數
無法區分 leucine zipper 伴侶相容性。所以本步驟的閘門 G3 先問
「模型看不看得見一個 4.6 kcal/mol 的效應」；看不見就不能用它判更小的效應。

用法：
    env/protdes/bin/python -I scripts/301_twomodel_redesign.py --verify_only
    env/protdes/bin/python -I scripts/301_twomodel_redesign.py --stage chai --gpu 3 --targets MAFG
    env/tonsilmcl/bin/python -I scripts/301_twomodel_redesign.py --stage af3 --gpu 3 --targets MAFG
    env/protdes/bin/python -I scripts/301_twomodel_redesign.py --score_only
"""
# preflight-env: env/protdes
import argparse
import glob
import importlib.util as _u
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI_OUT = f"{RES}/150_chai_redesign"          # 本步驟自己的 Chai-1 目錄
AF3_WORK = "/var/tmp/af3_301"
AF3_IN, AF3_OUT = f"{AF3_WORK}/in", f"{AF3_WORK}/out"
AF3_OLD = "/var/tmp/af3_290/out"               # 290／294 的對照（已知值，不重跑）
AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
SMAF = ["MAFG", "MAFK", "MAFF"]
REFS = ["D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
REF, NAT, NEG = "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"
SEEDS = [1, 2, 3, 4]
EXPECT_N = 20
MIN_Z = 2.0
SENS_MIN_SD = 1.0          # G3：S1 必須至少掉 1 個打亂 sd
G4_GAP_REF = 0.0269        # 步驟 281 的 D1_best FOSL1 缺口
G4_TOL = 0.02

# 候選（R1–R8）與模型靈敏度對照（S1／S2）。位置為 1-based。
MUTS = {
    "R1_M29N": [(29, "N")],
    "R2_A50N": [(50, "N")],
    "R3_M29N_A50N": [(29, "N"), (50, "N")],
    "R4_M29N_A50N_L36V": [(29, "N"), (50, "N"), (36, "V")],
    "R5_M29N_A50N_L36V_L43N": [(29, "N"), (50, "N"), (36, "V"), (43, "N")],
    "R6_L15N": [(15, "N")],
    "R7_Q44E": [(44, "E")],
    "R8_M29N_A50N_Q44E": [(29, "N"), (50, "N"), (44, "E")],
    "S1_M29I": [(29, "I")],
    "S2_M29V": [(29, "V")],
}
CANDIDATES = [k for k in MUTS if k.startswith("R")]
SENS = [k for k in MUTS if k.startswith("S")]
# 實測耦合能預測的選擇性增益（步驟 300 的輸出；正值 = AP-1 被罰得比小 MAF 多）
PRED_GAIN = {"R1_M29N": 1.64, "R2_A50N": 1.77, "R3_M29N_A50N": 3.41,
             "R4_M29N_A50N_L36V": 4.35, "R5_M29N_A50N_L36V_L43N": 4.91,
             "R6_L15N": None, "R7_Q44E": None, "R8_M29N_A50N_Q44E": 3.41}

_sp = _u.spec_from_file_location("_m269", f"{BASE}/scripts/269_redesign.py")
_m269 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m269)
except SystemExit:
    pass


def log(*a):
    print("[301]", *a, flush=True)


# --------------------------------------------------------------------------
# 序列與 G1
# --------------------------------------------------------------------------
def binders():
    B0 = _m269.binders()
    B = {k: B0[k] for k in REFS}
    d1 = B0[REF]
    for nm, mu in MUTS.items():
        B[nm] = _m269.apply_mut(d1, mu)
    return B


def verify():
    B = binders()
    d1 = B[REF]
    if len(d1) != 90:
        raise SystemExit("[301] D1_best 不是 90 aa → 不跑")
    for nm, mu in MUTS.items():
        s = B[nm]
        if len(s) != len(d1):
            raise SystemExit("[301] %s 長度改變 → 不跑" % nm)
        diff = [(i + 1, d1[i], s[i]) for i in range(len(d1)) if d1[i] != s[i]]
        want = sorted((p, d1[p - 1], aa) for p, aa in mu)
        if sorted(diff) != want:
            raise SystemExit("[301] G1 不符 %s：預期 %s，實際 %s → 不跑"
                             % (nm, want, diff))
        log("  G1 %-24s %d 點 %s" % (nm, len(mu), diff))
    if sorted(B[NEG]) != sorted(d1) or B[NEG] == d1:
        raise SystemExit("[301] 打亂對照組成不符或沒打亂 → 不跑")
    if len(B[NAT]) != 108:
        raise SystemExit("[301] 天然 NRF2 不是 108 aa → 不跑")
    log("G1 過：%d 個構築（%d 候選 ＋ %d 靈敏度對照 ＋ %d 對照）"
        % (len(B), len(CANDIDATES), len(SENS), len(REFS)))
    return B


# --------------------------------------------------------------------------
# 階段一：Chai-1
# --------------------------------------------------------------------------
def run_chai(targets, gpu, samples):
    B = verify()
    os.makedirs(CHAI_OUT, exist_ok=True)
    T = {t: _m269.frag(t) for t in targets}
    os.environ["CUDA_VISIBLE_DEVICES"] = str(gpu)
    from chai_lab.chai1 import run_inference
    import torch
    combos = {f"{t}__{b}": (T[t], s) for t in targets for b, s in B.items()}
    log("Chai-1 要跑 %d 個複合體" % len(combos))
    bad = []
    for i, (nm, (ts, bs)) in enumerate(sorted(combos.items()), 1):
        od = Path(f"{CHAI_OUT}/{nm}")
        if len(list(od.glob("scores.model_idx_*.npz"))) >= samples:
            log("[%2d/%d] %s 已完整，跳過" % (i, len(combos), nm))
            continue
        od.mkdir(parents=True, exist_ok=True)
        fa = Path(f"{CHAI_OUT}/{nm}.fasta")
        fa.write_text(f">protein|name=A\n{ts}\n>protein|name=B\n{bs}\n")
        log("[%2d/%d] %s …" % (i, len(combos), nm))
        try:
            run_inference(fasta_file=fa, output_dir=od,
                          num_trunk_recycles=3, num_diffn_timesteps=200,
                          num_diffn_samples=samples, seed=0,
                          use_esm_embeddings=True, use_msa_server=False,
                          device="cuda:0", low_memory=True)
        except Exception as e:
            log("  失敗:", type(e).__name__, str(e)[:250])
        got = len(list(od.glob("scores.model_idx_*.npz")))
        if got < samples:
            log("  **未完成**：%s 只有 %d/%d" % (nm, got, samples))
            bad.append((nm, got))
        torch.cuda.empty_cache()
    if bad:
        log("本次有 %d 個複合體未完成：%s" % (len(bad), bad))
        return 1
    return 0


# --------------------------------------------------------------------------
# 階段二：AlphaFold3
# --------------------------------------------------------------------------
def af3_input(name, tgt, bnd):
    os.makedirs(AF3_IN, exist_ok=True)
    j = {"name": name, "modelSeeds": SEEDS,
         "sequences": [
             {"protein": {"id": "A", "sequence": tgt, "unpairedMsa": "",
                          "pairedMsa": "", "templates": []}},
             {"protein": {"id": "B", "sequence": bnd, "unpairedMsa": "",
                          "pairedMsa": "", "templates": []}}],
         "dialect": "alphafold3", "version": 4}
    p = f"{AF3_IN}/{name}.json"
    json.dump(j, open(p, "w"), indent=1)
    return p


def af3_n(name):
    return len(glob.glob(f"{AF3_OUT}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_af3(targets, gpu):
    B = verify()
    os.makedirs(AF3_OUT, exist_ok=True)
    T = {t: _m269.frag(t) for t in targets}
    bad = []
    for t in targets:
        for b in list(MUTS):
            name = f"{t}__{b}"
            if af3_n(name) >= EXPECT_N:
                log("  %s 已有 %d 樣本，跳過" % (name, af3_n(name)))
                continue
            jp = af3_input(name, T[t], B[b])
            od = f"{AF3_OUT}/{name}"
            os.makedirs(od, exist_ok=True)
            env = dict(os.environ)
            env["LD_LIBRARY_PATH"] = AF3_COMPAT
            env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
            env["CUDA_VISIBLE_DEVICES"] = str(gpu)
            lg = f"{RES}/301_af3_{name}.log"
            with open(lg, "w") as fh:
                rc = subprocess.call(
                    [AF3_PY, AF3_RUN, f"--json_path={jp}", f"--output_dir={od}",
                     f"--model_dir={AF3_MODEL}", "--run_data_pipeline=false",
                     "--run_inference=true"], env=env, stdout=fh,
                    stderr=subprocess.STDOUT)
            got = af3_n(name)
            if rc != 0 or got < EXPECT_N:
                log("  %s 失敗 rc=%d，樣本 %d/%d" % (name, rc, got, EXPECT_N))
                bad.append(name)
            else:
                log("  %s 完成（%d 樣本）" % (name, got))
    return 1 if bad else 0


# --------------------------------------------------------------------------
# 收分數
# --------------------------------------------------------------------------
def collect_chai():
    rows = []
    for t in ALL_TARGETS:
        for b in list(MUTS) + REFS:
            for f in sorted(glob.glob(f"{CHAI_OUT}/{t}__{b}/"
                                      f"scores.model_idx_*.npz")):
                try:
                    z = np.load(f)
                    rows.append({"target": t, "binder": b, "model": "chai",
                                 "iptm": float(np.asarray(z["iptm"]).ravel()[0])})
                except (OSError, ValueError, KeyError):
                    continue
    return pd.DataFrame(rows)


def af3_pick(root, name):
    ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        if len(glob.glob(f"{d}/seed-*_sample-*/"
                         f"*_summary_confidences.json")) >= EXPECT_N:
            return d
    return ds[0] if ds else None


def collect_af3():
    rows = []
    for t in ALL_TARGETS:
        for b, root in ([(x, AF3_OUT) for x in MUTS]
                        + [(x, AF3_OLD) for x in REFS]):
            d = af3_pick(root, f"{t}__{b}")
            if d is None:
                continue
            for f in sorted(glob.glob(f"{d}/seed-*_sample-*/"
                                      f"*_summary_confidences.json")):
                try:
                    j = json.load(open(f))
                except (OSError, ValueError):
                    continue
                if "iptm" in j:
                    rows.append({"target": t, "binder": b, "model": "af3",
                                 "iptm": float(j["iptm"])})
    return pd.DataFrame(rows)


def spearman_ci(x, y, b=10000, seed=0):
    """Spearman ＋ 自助法 95% 區間（只用 numpy，不依賴 scipy）。"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 4:
        return None

    def sp(a, c):
        ra = pd.Series(a).rank().values
        rc = pd.Series(c).rank().values
        if np.std(ra) == 0 or np.std(rc) == 0:
            return np.nan
        return float(np.corrcoef(ra, rc)[0, 1])
    r = sp(x, y)
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(b):
        i = rng.integers(0, len(x), len(x))
        v = sp(x[i], y[i])
        if np.isfinite(v):
            bs.append(v)
    return {"n": int(len(x)), "spearman": r,
            "ci95": [float(np.percentile(bs, 2.5)),
                     float(np.percentile(bs, 97.5))] if bs else None}


def judge(outstem):
    out = {"prereg": "results/301_PREREGISTRATION.md",
           "owner_decision": "D-014：兩個模型都要過、開多點重設計（2026-11-30）",
           "model_free_source": ("Vinson, Acharya & Taparowsky, BBA 1759:4-12 "
                                 "(2006) Table 1，實測 ΔΔΔG_int"),
           "model_caution": ("Mitic et al., Protein Science 2025 (PMC12723748)："
                             "AF 的信心分數無法區分 L-zip 伴侶相容性；"
                             "兩個同源模型一致不構成獨立驗證"),
           "muts": {k: v for k, v in MUTS.items()},
           "candidates": CANDIDATES, "sensitivity_controls": SENS}
    dc, da = collect_chai(), collect_af3()
    res = {}
    for tag, df in (("chai", dc), ("af3", da)):
        if df.empty:
            res[tag] = {"state": "no_data"}
            continue
        g = (df.groupby(["target", "binder"], as_index=False)
             .agg(n=("iptm", "size"), iptm_mean=("iptm", "mean"),
                  iptm_sd=("iptm", "std")))
        res[tag] = {"state": "ok", "g": g}
    out["coverage"] = {}
    for tag in ("chai", "af3"):
        if res[tag].get("state") != "ok":
            out["coverage"][tag] = "no_data"
            continue
        g = res[tag]["g"]
        need = [(t, b) for t in ALL_TARGETS
                for b in (list(MUTS) + REFS)]
        miss = [[t, b] for t, b in need
                if not ((g.target == t) & (g.binder == b)).any()]
        short = g[g.n < EXPECT_N][["target", "binder", "n"]].to_dict("records")
        over = g[g.n > EXPECT_N][["target", "binder", "n"]].to_dict("records")
        out["coverage"][tag] = {"n_cells": int(len(g)), "n_missing": len(miss),
                                "missing": miss[:20], "n_short": len(short),
                                "short": short[:20], "n_over": len(over)}
        g.to_csv(f"{outstem}_{tag}.csv", index=False)

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    if any(out["coverage"].get(t) == "no_data" for t in ("chai", "af3")):
        out["verdict"] = {"call": "incomplete_run",
                          "reason": "有一個模型還沒有資料"}
        log("*** 還沒跑完：%s ***" % out["coverage"])
        return write(1)
    for tag in ("chai", "af3"):
        c = out["coverage"][tag]
        if c["n_over"]:
            out["verdict"] = {"call": "VOID_duplicate_samples", "model": tag}
            log("*** VOID_duplicate_samples（%s）***" % tag)
            return write(1)
        if c["n_missing"] or c["n_short"]:
            out["verdict"] = {"call": "VOID_incomplete", "model": tag,
                              "n_missing": c["n_missing"],
                              "n_short": c["n_short"]}
            log("*** VOID_incomplete（%s：缺 %d、不足 %d）***"
                % (tag, c["n_missing"], c["n_short"]))
            return write(1)

    def val(tag, b, t, col="iptm_mean"):
        g = res[tag]["g"]
        s = g[(g.binder == b) & (g.target == t)]
        return float(s[col].iloc[0]) if len(s) else float("nan")

    def z(tag, b, t):
        ns, sd = val(tag, NEG, t), val(tag, NEG, t, "iptm_sd")
        if not np.isfinite(sd) or sd <= 0:
            return float("nan")
        return (val(tag, b, t) - ns) / sd

    # --- G4 批次對照（只在 Chai-1 上，因為 AF3 的對照是沿用的已知值）---
    gap = val("chai", REF, "FOSL1") - val("chai", NAT, "FOSL1")
    g4 = bool(gap > 0 and abs(gap - G4_GAP_REF) < G4_TOL)
    out["G4_batch_control"] = {"D1_best_FOSL1_gap": gap, "ref": G4_GAP_REF,
                              "tol": G4_TOL, "pass": g4}
    log("G4 這一批 Chai-1 的 D1_best FOSL1 缺口 %+.4f（步驟 281 是 %+.4f，容差 %.2f）→ %s"
        % (gap, G4_GAP_REF, G4_TOL, "過" if g4 else "**不過**"))
    if not g4:
        out["verdict"] = {"call": "VOID_controls_failed",
                          "reason": "這一批的 D1_best 沒有重現 FOSL1 缺口"}
        log("*** VOID_controls_failed ***")
        return write(1)

    # --- G3 模型靈敏度：S1_M29I 必須在三個小 MAF 上掉 ≥ 1 個打亂 sd ---
    sens = {}
    for tag in ("chai", "af3"):
        rows = []
        for t in SMAF:
            sd = val(tag, NEG, t, "iptm_sd")
            d = val(tag, "S1_M29I", t) - val(tag, REF, t)
            rows.append({"target": t, "delta_vs_D1": d, "scram_sd": sd,
                         "drop_in_sd": (-d / sd) if sd and np.isfinite(sd)
                         else float("nan")})
        ok = all(r["drop_in_sd"] >= SENS_MIN_SD for r in rows
                 if np.isfinite(r["drop_in_sd"]))
        ok = bool(ok and all(np.isfinite(r["drop_in_sd"]) for r in rows))
        sens[tag] = {"rows": rows, "pass": ok}
        log("G3 %s：S1_M29I（實測預測 +4.6 kcal/mol 破壞小 MAF）→ %s"
            % (tag, "看得見" if ok else "**看不見**"))
        for r in rows:
            log("    %-6s Δ vs D1_best %+.4f（%.2f 個打亂 sd）"
                % (r["target"], r["delta_vs_D1"], r["drop_in_sd"]))
    out["G3_model_sensitivity"] = {"threshold_sd": SENS_MIN_SD, "by_model": sens,
                                   "both_blind": bool(not sens["chai"]["pass"]
                                                      and not sens["af3"]["pass"])}
    if out["G3_model_sensitivity"]["both_blind"]:
        out["verdict"] = {
            "call": "VOID_models_blind",
            "reason": ("兩個模型都看不見 4.6 kcal/mol 的破壞，"
                       "所以它們對 1–3 kcal/mol 的選擇性設計沒有解析度"),
            "consequence": "本專案不再用結構預測模型判斷捲曲螺旋的伴侶選擇性"}
        log("\n*** 判定：VOID_models_blind ***")
        return write(0)

    # --- H1 兩個模型的完整規格 ---
    spec = {}
    for b in CANDIDATES + SENS:
        rec = {}
        for tag in ("chai", "af3"):
            marg = [{"target": t, "delta": val(tag, b, t) - val(tag, NAT, t)}
                    for t in AP1]
            zg, zk = z(tag, b, "MAFG"), z(tag, b, "MAFK")
            n_ok = sum(1 for m in marg if m["delta"] <= 0)
            rec[tag] = {"margins": marg, "n_AP1_pass": n_ok,
                        "z_MAFG": zg, "z_MAFK": zk,
                        "spec_pass": bool(n_ok == len(AP1)
                                          and np.isfinite(zg) and np.isfinite(zk)
                                          and zg >= MIN_Z and zk >= MIN_Z),
                        "informative": bool(sens[tag]["pass"])}
        rec["both_models_pass"] = bool(rec["chai"]["spec_pass"]
                                       and rec["af3"]["spec_pass"])
        spec[b] = rec
    n_both = sum(1 for b in CANDIDATES if spec[b]["both_models_pass"])
    n_one = sum(1 for b in CANDIDATES
                if (spec[b]["chai"]["spec_pass"] or spec[b]["af3"]["spec_pass"])
                and not spec[b]["both_models_pass"])
    out["H1_two_model_spec"] = {"by_binder": spec, "n_pass_both": n_both,
                               "n_pass_one": n_one, "n_candidates": len(CANDIDATES)}
    log("\nH1 原始完整規格（兩個模型）：")
    for b in CANDIDATES + SENS:
        r = spec[b]
        log("  %-24s chai %d/6 z %5.2f/%5.2f %s | af3 %d/6 z %5.2f/%5.2f %s | 兩者%s"
            % (b, r["chai"]["n_AP1_pass"], r["chai"]["z_MAFG"],
               r["chai"]["z_MAFK"], "過" if r["chai"]["spec_pass"] else "否",
               r["af3"]["n_AP1_pass"], r["af3"]["z_MAFG"], r["af3"]["z_MAFK"],
               "過" if r["af3"]["spec_pass"] else "否",
               "都過" if r["both_models_pass"] else "未都過"))
    log("  八個候選裡：兩個模型都過 %d 個、只過一個模型 %d 個" % (n_both, n_one))

    # --- H2 實測熱力學 vs 模型（符號在註冊裡定死）---
    h2 = {}
    for tag in ("chai", "af3"):
        px, oy, names = [], [], []
        for b in CANDIDATES:
            if PRED_GAIN.get(b) is None:
                continue
            base = np.mean([val(tag, REF, t) - val(tag, NAT, t) for t in AP1])
            cur = np.mean([val(tag, b, t) - val(tag, NAT, t) for t in AP1])
            px.append(PRED_GAIN[b])
            oy.append(base - cur)          # 正值 = 脫靶邊際變窄 = 好
            names.append(b)
        h2[tag] = {"n": len(px), "binders": names,
                   "pred_gain": px, "observed_margin_reduction": oy,
                   "corr": spearman_ci(px, oy)}
        c = h2[tag]["corr"]
        if c:
            log("H2 %s：實測預測 vs 觀測邊際縮小，n=%d Spearman %.3f，95%% 區間 [%.3f, %.3f]"
                % (tag, c["n"], c["spearman"], c["ci95"][0], c["ci95"][1]))
        else:
            log("H2 %s：點數不足，不算相關" % tag)
    out["H2_thermo_vs_model"] = {
        "sign_convention": ("預測增益正 = AP-1 被罰得比小 MAF 多；"
                            "觀測邊際縮小正 = 脫靶邊際變窄。模型追得上 → 正相關"),
        "by_model": h2}

    # --- 總判定 ---
    informative = [t for t in ("chai", "af3") if sens[t]["pass"]]
    if n_both >= 1:
        out["verdict"] = {
            "call": "candidate_passes_both_models",
            "winners": [b for b in CANDIDATES if spec[b]["both_models_pass"]],
            "caveat": ("依 Mitic 2025，兩個同源模型都通過**不構成**選擇性的證據；"
                       "只能說兩個模型都不反對，且實測耦合能方向一致。"
                       "有解析度的模型：%s" % informative)}
        log("\n*** 判定：candidate_passes_both_models（%s）***"
            % out["verdict"]["winners"])
    else:
        out["verdict"] = {
            "call": "no_candidate_passes_both_models",
            "n_pass_one": n_one, "informative_models": informative,
            "note": ("事先預測就是 0 個（六成五），理由是 Keating 的 anti-SMAF "
                     "需要同時重設計約 20 個界面位置，而本步驟最多四個點")}
        log("\n*** 判定：no_candidate_passes_both_models ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["chai", "af3"], default=None)
    ap.add_argument("--gpu", default="3")
    ap.add_argument("--targets", default=",".join(ALL_TARGETS))
    ap.add_argument("--samples", type=int, default=EXPECT_N)
    ap.add_argument("--score_only", action="store_true")
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--outstem", default=f"{RES}/301_twomodel")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if a.score_only:
        return judge(a.outstem)
    tg = [t.strip() for t in a.targets.split(",") if t.strip()]
    unknown = [t for t in tg if t not in ALL_TARGETS]
    if unknown:
        raise SystemExit("[301] 不認得的 target：%s" % unknown)
    if a.stage == "chai":
        return run_chai(tg, a.gpu, a.samples)
    if a.stage == "af3":
        return run_af3(tg, int(a.gpu))
    raise SystemExit("[301] 要給 --stage chai|af3 或 --score_only")


if __name__ == "__main__":
    sys.exit(main())
