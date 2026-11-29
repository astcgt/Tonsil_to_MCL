#!/usr/bin/env python
"""步驟 294：用 `iptm` 重新分析步驟 290 既有的 44 格 AF3 資料（零新運算）。

規則來自 `results/294_PREREGISTRATION.md`（在跑之前提交，commit 30011ea）。

與步驟 290 的差別**只有分數欄位**：主要分數 `iptm`，次要是**全精度**
`ranking_score`（讀 AF3 的 `*_ranking_scores.csv`，不是 `summary_confidences.json`
裡那份兩位小數的）。H1／A2／H3 的判準逐字照抄 290，另加兩個只會變難的閘門
（A0b 進位檢查、A1b 盲的陽性對照）與 A2 的地板檢查。

用法：
    env/tonsilmcl/bin/python scripts/294_af3_iptm.py
    env/tonsilmcl/bin/python scripts/294_af3_iptm.py --indir <合成資料目錄>  # gatetest 用
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CHAI = f"{RES}/150_chai_mut"
OUT_DEFAULT = "/var/tmp/af3_290/out"

ALL_TARGETS = ["MAFG", "MAFK", "MAFF", "BACH1", "NFE2L2",
               "JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
AP1 = ["JUN", "JUNB", "JUND", "FOS", "FOSL1", "FOSL2"]
BINDERS = ["M_R70A", "D1_best", "CTRLPOS_NRF2", "CTRLNEG_scram"]
N_PER_CELL = 20
MIN_Z = 2.0
# 兩位小數進位的標準差 = 0.01/sqrt(12)。A0b 要求打亂對照的 sd 至少是它的三倍，
# 否則那一格的 z 是在拿進位噪音當分母。
QUANT_SD = 0.01 / np.sqrt(12.0)
MIN_NULL_SD = 3 * QUANT_SD           # 0.00866
# A1 在本步驟是**已知值**（診斷 290 的 VOID 時看過 MAFG 那兩格），不是閘門。
A1_KNOWN_Z = 12.4287


def log(*a):
    print("[294]", *a, flush=True)


def run_dirs(root, name):
    """這一格底下的 AF3 執行目錄，新的排在前面（同 290 的去重邏輯）。

    AF3 重跑同一格會另開帶時間戳的目錄；遞迴 glob 會把同一組 seed 數兩次，
    壓縮標準差、放大 z。所以只挑**一個**執行目錄。
    """
    ds = [d for d in glob.glob(f"{root}/{name}/*") if os.path.isdir(d)]
    return sorted(ds, key=os.path.getmtime, reverse=True)


def collect(root):
    """逐樣本收 iptm / ptm / fraction_disordered / 兩種 ranking_score。"""
    rows, dupes = [], []
    for t in ALL_TARGETS:
        for b in BINDERS:
            name = f"{t}__{b}"
            ds = run_dirs(root, name)
            counts = [(d, len(glob.glob(f"{d}/seed-*_sample-*/"
                                        f"*_summary_confidences.json")))
                      for d in ds]
            full = [d for d, c in counts if c >= N_PER_CELL]
            if len(ds) > 1:
                dupes.append({"cell": name,
                              "dirs": [(os.path.basename(d), c)
                                       for d, c in counts],
                              "used": os.path.basename(full[0]) if full
                              else None})
            pick = full[0] if full else (ds[0] if ds else None)
            if pick is None:
                continue
            # 全精度 ranking_score：AF3 另外寫的 CSV（summary json 那份是兩位小數）
            rs_full = {}
            for c in glob.glob(f"{pick}/*_ranking_scores.csv"):
                try:
                    df = pd.read_csv(c)
                    for _, r in df.iterrows():
                        rs_full[(int(r["seed"]), int(r["sample"]))] = \
                            float(r["ranking_score"])
                except (OSError, ValueError, KeyError) as e:
                    log("  讀不到 %s：%s" % (c, e))
            for f in sorted(glob.glob(f"{pick}/seed-*_sample-*/"
                                      f"*_summary_confidences.json")):
                try:
                    d = json.load(open(f))
                except (OSError, ValueError) as e:
                    log("  讀不到 %s：%s" % (f, e))
                    continue
                if "iptm" not in d or "ranking_score" not in d:
                    continue
                sd = os.path.basename(os.path.dirname(f))
                try:
                    seed = int(sd.split("seed-")[1].split("_")[0])
                    samp = int(sd.split("sample-")[1])
                except (IndexError, ValueError):
                    seed = samp = -1
                rows.append({
                    "target": t, "binder": b, "seed": seed, "sample": samp,
                    "iptm": float(d["iptm"]), "ptm": float(d["ptm"]),
                    "fd": float(d.get("fraction_disordered", np.nan)),
                    "rs_round": float(d["ranking_score"]),
                    "rs_full": rs_full.get((seed, samp),
                                           float(d["ranking_score"])),
                    "rs_full_found": (seed, samp) in rs_full,
                    "clash": float(d.get("has_clash", 0))})
    if dupes:
        log("注意：%d 格有多個 AF3 執行目錄（重跑留下的），只採用其中一個" % len(dupes))
    return pd.DataFrame(rows), dupes


def collect_chai():
    rows = []
    for t in ALL_TARGETS:
        for b in BINDERS:
            for f in sorted(glob.glob(f"{CHAI}/{t}__{b}/scores.model_idx_*.npz")):
                try:
                    z = np.load(f)
                    rows.append({"target": t, "binder": b,
                                 "iptm": float(np.asarray(z["iptm"]).ravel()[0])})
                except (OSError, ValueError, KeyError) as e:
                    log("  讀不到 %s：%s" % (f, e))
    if not rows:
        return pd.DataFrame(columns=["target", "binder", "iptm_chai"])
    return (pd.DataFrame(rows).groupby(["target", "binder"], as_index=False)
            .agg(iptm_chai=("iptm", "mean")))


def h1_rows(g, col):
    """H1 的判準逐字照抄 290：六個 AP-1 成員都 ≤ 天然 NRF2。只換分數欄位。"""
    def val(b, t):
        s = g[(g.binder == b) & (g.target == t)]
        return float(s[col].iloc[0]) if len(s) else float("nan")
    rows = []
    for t in AP1:
        delta = val("M_R70A", t) - val("CTRLPOS_NRF2", t)
        rows.append({"target": t, "cand": val("M_R70A", t),
                     "native": val("CTRLPOS_NRF2", t), "delta": delta,
                     "pass": bool(delta <= 0)})
    n_pass = sum(r["pass"] for r in rows)
    return {"rows": rows, "n_pass": n_pass, "n_total": len(AP1),
            "all_pass": bool(n_pass == len(AP1)),
            "worst_target": (max(rows, key=lambda r: r["delta"])["target"]
                             if rows else None)}


def judge(root, outstem):
    df, dupes = collect(root)
    out = {"prereg": "results/294_PREREGISTRATION.md", "model": "AlphaFold3",
           "config": "A_no_MSA", "reanalysis_of": "results/290_af3.json",
           "primary_score": "iptm", "secondary_score": "ranking_score_full",
           "n_per_cell": N_PER_CELL, "duplicate_run_dirs": dupes,
           "zero_new_compute": True,
           "disclosure": ("分數是在步驟 290 的 A1 判否之後才換的。"
                          "換的理由是註冊裡「iptm 的變異幾乎全是進位」這個事實斷言"
                          "被打亂對照否證（進位只佔 1.5% 變異），"
                          "不是結果不如預期。這句話必須跟著結論走。"),
           "A1_known_not_a_gate": {
               "z_NRF2_MAFG_iptm": A1_KNOWN_Z,
               "why": "診斷 290 的 VOID 時看過 MAFG 那兩格，已知會過的閘門不是閘門"}}

    if df.empty:
        out["verdict"] = {"call": "VOID_no_output"}
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        log("沒有任何輸出 → VOID_no_output")
        return 1

    g = (df.groupby(["target", "binder"], as_index=False)
         .agg(n=("iptm", "size"),
              iptm_mean=("iptm", "mean"), iptm_sd=("iptm", "std"),
              rs_full_mean=("rs_full", "mean"), rs_full_sd=("rs_full", "std"),
              rs_round_mean=("rs_round", "mean"),
              fd_mean=("fd", "mean"), fd_sd=("fd", "std"),
              clash_frac=("clash", "mean"),
              rs_full_found=("rs_full_found", "mean")))
    g.to_csv(f"{outstem}.csv", index=False)

    missing = [(t, b) for t in ALL_TARGETS for b in BINDERS
               if not ((g.target == t) & (g.binder == b)).any()]
    short = g[g.n < N_PER_CELL][["target", "binder", "n"]].to_dict("records")
    over = g[g.n > N_PER_CELL][["target", "binder", "n"]].to_dict("records")
    nocsv = g[g.rs_full_found < 1.0][["target", "binder", "rs_full_found"]] \
        .to_dict("records")
    out["coverage"] = {"n_missing": len(missing), "missing": missing,
                       "n_short": len(short), "short": short,
                       "n_over": len(over), "over": over,
                       "cells_without_full_precision_csv": nocsv}
    if over:
        out["verdict"] = {"call": "VOID_duplicate_samples",
                          "reason": "有格子的樣本數超過 %d" % N_PER_CELL}
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        log("*** 判定：VOID_duplicate_samples ***")
        return 1
    if missing or short:
        out["verdict"] = {"call": "VOID_incomplete",
                          "reason": "缺 %d 格、不足 %d 格" % (len(missing), len(short))}
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        log("*** 判定：VOID_incomplete（缺 %d 格、不足 %d 格）***"
            % (len(missing), len(short)))
        return 1
    log("覆蓋：%d/%d 格各 %d 樣本，全精度 CSV 齊全 %s"
        % (len(g), len(ALL_TARGETS) * len(BINDERS), N_PER_CELL,
           "是" if not nocsv else "**否**"))

    def val(b, t, col="iptm_mean"):
        s = g[(g.binder == b) & (g.target == t)]
        return float(s[col].iloc[0]) if len(s) else float("nan")

    def z(b, t):
        ns, nsd = val("CTRLNEG_scram", t), val("CTRLNEG_scram", t, "iptm_sd")
        if not np.isfinite(nsd) or nsd <= 0:
            return float("nan")
        return (val(b, t) - ns) / nsd

    # --- A0 變異存在（同 290）---
    zero_sd = [t for t in ALL_TARGETS
               if not (np.isfinite(val("CTRLNEG_scram", t, "iptm_sd"))
                       and val("CTRLNEG_scram", t, "iptm_sd") > 0)]
    # --- A0b 進位沒有主導（新增）---
    quant = [t for t in ALL_TARGETS
             if t not in zero_sd
             and val("CTRLNEG_scram", t, "iptm_sd") <= MIN_NULL_SD]
    dropped = sorted(set(zero_sd) | set(quant))
    out["A0_variance"] = {"targets_with_zero_sd": zero_sd,
                          "pass": bool(len(zero_sd) <= 2)}
    out["A0b_quantization"] = {
        "quant_sd": QUANT_SD, "min_null_sd": MIN_NULL_SD,
        "null_sd_by_target": {t: val("CTRLNEG_scram", t, "iptm_sd")
                              for t in ALL_TARGETS},
        "targets_quant_dominated": quant,
        "dropped_total": dropped, "pass": bool(len(dropped) <= 2)}
    log("A0 打亂對照 sd=0 的 target：%s" % (zero_sd or "無"))
    log("A0b 打亂對照 sd ≤ %.5f 的 target：%s（合計剔除 %d 個，上限 2）"
        % (MIN_NULL_SD, quant or "無", len(dropped)))
    if len(dropped) > 2:
        out["verdict"] = {
            "call": ("VOID_no_variance" if len(zero_sd) > 2
                     else "VOID_iptm_quantized"),
            "reason": "剔除 %d 個 target（%s），超過上限 2" % (len(dropped), dropped),
            "no_fourth_model": True}
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        log("*** 判定：%s ***" % out["verdict"]["call"])
        return 1

    # --- A1b 盲的陽性對照（新增，取代 A1 的守門功能）---
    zk, zf = z("CTRLPOS_NRF2", "MAFK"), z("CTRLPOS_NRF2", "MAFF")
    a1b = bool(np.isfinite(zk) and np.isfinite(zf) and zk >= MIN_Z and zf >= MIN_Z)
    out["A1b_blind_positive_control"] = {"z_NRF2_MAFK": zk, "z_NRF2_MAFF": zf,
                                         "threshold": MIN_Z, "pass": a1b}
    log("A1b 天然 NRF2 → MafK z = %.2f、MafF z = %.2f（門檻 %.1f）→ %s"
        % (zk, zf, MIN_Z, "過" if a1b else "不過"))
    if not a1b:
        out["verdict"] = {
            "call": "VOID_af3_unusable",
            "reason": "AF3（無 MSA）在盲的小 MAF 格上重現不出天然異二聚體",
            "no_fourth_model": True}
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        log("*** 判定：VOID_af3_unusable（依 290 第 1 條，不再找第四個模型）***")
        return 1

    # --- A2 檢定力守門（同 290）+ 地板檢查（新增）---
    d1, nat = val("D1_best", "FOSL1"), val("CTRLPOS_NRF2", "FOSL1")
    scr = val("CTRLNEG_scram", "FOSL1")
    scr_sd = val("CTRLNEG_scram", "FOSL1", "iptm_sd")
    floor_ok = bool(np.isfinite(scr_sd) and scr_sd > 0
                    and (nat - scr) >= scr_sd)
    a2 = bool(d1 > nat) and floor_ok
    out["A2_power"] = {"D1_best_FOSL1": d1, "NRF2_FOSL1": nat,
                       "gap": d1 - nat, "scram_FOSL1": scr,
                       "scram_sd": scr_sd,
                       "native_above_floor_in_sd": ((nat - scr) / scr_sd
                                                    if scr_sd else float("nan")),
                       "floor_check_pass": floor_ok, "pass": a2}
    log("A2 D1_best 在 FOSL1 %.4f vs 天然 %.4f（差 %+.4f）；"
        "天然高於打亂地板 %.2f 個 sd → %s"
        % (d1, nat, d1 - nat,
           (nat - scr) / scr_sd if scr_sd else float("nan"),
           "有解析度" if a2 else "**沒有解析度**"))

    # --- H1（主要，兩個分數各報一次）---
    h_iptm = h1_rows(g, "iptm_mean")
    h_rs = h1_rows(g, "rs_full_mean")
    out["H1_AP1_margins_iptm"] = h_iptm
    out["H1_AP1_margins_ranking_score_full"] = h_rs
    out["H1_metrics_agree"] = bool(h_iptm["all_pass"] == h_rs["all_pass"]
                                   and h_iptm["n_pass"] == h_rs["n_pass"])
    log("\nH1（主要分數 iptm）`M_R70A` 對六個 AP-1：")
    for r in h_iptm["rows"]:
        log("  %-7s 候選 %.4f  天然 %.4f  差 %+.4f  %s"
            % (r["target"], r["cand"], r["native"], r["delta"],
               "過" if r["pass"] else "**不過**"))
    log("  六個裡過 %d 個；delta 最大（最接近不過）= %s"
        % (h_iptm["n_pass"], h_iptm["worst_target"]))
    log("H1（次要分數 全精度 ranking_score）六個裡過 %d 個；delta 最大 = %s"
        % (h_rs["n_pass"], h_rs["worst_target"]))

    # --- 事先預測：delta 最大的會是 FOS（誠實清單第 132 列的承諾）---
    out["prediction_132_FOS_is_worst"] = {
        "predicted": "FOS", "observed_iptm": h_iptm["worst_target"],
        "observed_ranking_score_full": h_rs["worst_target"],
        "hit": bool(h_iptm["worst_target"] == "FOS")}
    log("事先預測（第 132 列）：最接近不過的會是 FOS → 實際 %s，%s"
        % (h_iptm["worst_target"],
           "命中" if h_iptm["worst_target"] == "FOS" else "**沒中**"))

    # --- H2 保留端 ---
    zg, zmk = z("M_R70A", "MAFG"), z("M_R70A", "MAFK")
    ends = {}
    for nm, t, zz in (("MAFG", "MAFG", zg), ("MAFK", "MAFK", zmk)):
        if t in dropped:
            ends[nm] = {"z": zz, "state": "no_power"}
        else:
            ends[nm] = {"z": zz, "state": ("pass" if np.isfinite(zz)
                                           and zz >= MIN_Z else "fail")}
    h2 = bool(ends["MAFG"]["state"] == "pass" and ends["MAFK"]["state"] == "pass")
    out["H2_retained"] = {"ends": ends, "pass": h2,
                          "partial_disclosure": "MAFG 的打亂對照分母我看過；MAFK 端是盲的"}
    log("H2 `M_R70A` MafG z = %.2f（%s）、MafK z = %.2f（%s）→ %s"
        % (zg, ends["MAFG"]["state"], zmk, ends["MAFK"]["state"],
           "過" if h2 else "不過"))

    # --- H3 一致性（描述性，這次兩邊同指標）---
    ch = collect_chai()
    out["H3_agreement"] = {"note": "AF3 iptm vs Chai-1 iptm，同一個量"}
    if not ch.empty:
        m = g.merge(ch, on=["target", "binder"], how="inner")
        if len(m) >= 6:
            r, p = spearmanr(m.iptm_mean, m.iptm_chai)
            out["H3_agreement"].update({"n_cells": int(len(m)),
                                        "spearman": float(r), "p": float(p)})
            log("H3 AF3 與 Chai-1 在 %d 格上的 Spearman = %.3f（p = %.2g）"
                % (len(m), r, p))

    # --- 總判定 ---
    if not a2:
        out["verdict"] = {"call": "no_cross_model_power",
                          "reason": ("AF3 重現不出 D1_best 在 FOSL1 上的缺口"
                                     if not floor_ok or d1 <= nat else ""),
                          "not_a_refutation_of_M_R70A": True}
        log("\n*** 判定：no_cross_model_power ***")
        log("    這**不是**對 `M_R70A` 的否證，是「這個工具在這個尺度上沒有解析度」。")
    elif h_iptm["all_pass"] and h2:
        out["verdict"] = {
            "call": "cross_model_confirmed",
            "caveat": ("分數是在閘門判否之後換的；"
                       "`M_R70A` 的「單一模型、單一指標」限制不得移除。"
                       "次要分數（全精度 ranking_score）%s"
                       % ("給出相同判定" if h_rs["all_pass"]
                          else "**給出相反判定**，必須明寫"))}
        log("\n*** 判定：cross_model_confirmed（附上面的保留）***")
    else:
        out["verdict"] = {"call": "cross_model_refuted",
                          "n_AP1_pass": h_iptm["n_pass"], "H2_pass": h2,
                          "action": "報告裡關於 M_R70A 的敘述必須降級"}
        log("\n*** 判定：cross_model_refuted ***")
        log("    依 290 預先註冊第 2 條：這是一次否證，寫進誠實清單。")

    json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
    log("寫出 %s.json、%s.csv" % (outstem, outstem))
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=OUT_DEFAULT)
    ap.add_argument("--outstem", default=f"{RES}/294_af3_iptm")
    a = ap.parse_args()
    return judge(a.indir, a.outstem)


if __name__ == "__main__":
    sys.exit(main())
