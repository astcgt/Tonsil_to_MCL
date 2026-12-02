#!/usr/bin/env python
"""步驟 338：把「不交叉 Jun 家族」交給實測能量 —— 換尺 ＋ 負向設計。

規則來自 `results/338_PREREGISTRATION.md`（2026-12-03 00:12，commit 8a5da70，
**寫在算任何設計分數之前**）。

三個問題：
  Q1 實測資料裡小 MAF 與 Jun 家族到底分不分得開（負責人的問題的實測版本）。
  Q2 設計要用的統計量，在同一組 602 對實測資料上**自己的** AUC 與可偵測尺度。
  Q3 在 a 位上窮舉，目標函數同時含「保住小 MAF」與「罰掉 Jun 家族」。

計分器沿用 `scripts/309_coupling_benchmark.py`（匯入，不重寫）。
表示法固定為**這把尺被校準的那一種**：兩邊都是 UniProt bZIP 標註的 40 殘基視窗
（步驟 310 已證明離開這個表示法，已知答案對照就不過）。

**零 GPU、零新運算。**
用法：env/protdes/bin/python -I scripts/338_negative_design.py
"""
# preflight-env: env/protdes
import argparse
import importlib.util as _u
import itertools
import json
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

SMAF = ["MAFG", "MAFK", "MAFF"]
JUN = ["JUN", "JUNB", "JUND"]
FOSF = ["FOS", "FOSL1", "FOSL2"]
AP1 = JUN + FOSF
PARTNERS = ["NFE2L2", "BACH1"]          # 小 MAF 的天然夥伴（P5 用）
TARGETS = SMAF + AP1 + PARTNERS

LARGE_MAF = ["MAF", "MAFB", "NRL", "MAFA"]
SCAFFOLDS = ["NFE2L2", "MAFG"]
PARALOG_A, PARALOG_B = "MAFG", "MAFK"   # G3 的人工製品對照（實測分不開的一對）
ALPHABET = ["I", "V", "L", "N", "K"]    # 表格涵蓋的五個，不多不少
NSHUF = 200
SHUF_SEED = 0
KD_CUT = 5000.0                          # 會結合的定義，沿用步驟 309
V7_FRACTION = 0.10                       # 小於可偵測尺度 10% → 無檢定力


def log(*a):
    print("[338]", *a, flush=True)


def _load(name, path):
    s = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = name
    s.loader.exec_module(m)
    return m


M309 = _load("_m309", f"{BASE}/scripts/309_coupling_benchmark.py")
M307 = M309._m307
M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
best_frame, positions, score_pair, ddg = (M309.best_frame, M309.positions,
                                          M309.score_pair, M309.ddg)


def stat_pair(s1, f1, s2, f2):
    """回傳 (sum, mean, k)：a–a′ 耦合能加總、每可計分對的平均、可計分對數。"""
    tot, k = score_pair(s1, f1, s2, f2, with_ge=False)
    return float(tot), (float(tot) / k if k else float("nan")), int(k)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--outstem", default=f"{RES}/338_negative_design")
    a_ = ap_.parse_args()

    out = {"prereg": "results/338_PREREGISTRATION.md",
           "prereg_commit": "8a5da70",
           "scorer": "步驟 309 的 score_pair（匯入，不重寫）",
           "representation": ("兩邊都是 UniProt bZIP 標註的 C 端 40 殘基視窗 —— "
                              "步驟 310 證明離開這個表示法已知答案對照就不過"),
           "energy_source": "Vinson, Acharya & Taparowsky, BBA 1759:4-12 (2006) Table 1",
           "truth_source": "Reinke 2013 via Potapov 2015 S2 Data (CC-BY)",
           "zero_gpu": True, "zero_new_compute": True,
           "added_at_implementation": [
               "定框穩定性（frame_stable）：設計序列改的是 a 位，而 7 框法是用 d 位的"
               "疏水性計分 —— 改了 a 位有可能讓 7 框法選到另一個框。每條設計都查，"
               "並另外報「只看定框仍穩定者」的最佳解。",
           ]}

    def write(rc):
        json.dump(out, open(f"{a_.outstem}.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    # ---------------- 視窗與定框 ----------------
    truth = M307.load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win, fr = {}, {}
    for g in sorted(set(names) | set(TARGETS) | set(SCAFFOLDS)):
        w, why = M307.zipper_window(g)
        if w:
            win[g], fr[g] = w, best_frame(w)[0]
    missing = [t for t in list(TARGETS) + list(SCAFFOLDS) if t not in win]
    if missing:
        out["verdict"] = {"call": "VOID_target_window_missing",
                          "reason": "取不到視窗：%s" % missing}
        return write(1)
    out["windows"] = {t: {"window": win[t], "frame": fr[t],
                          "a_layer": "".join(win[t][i] for i in
                                             positions(win[t], fr[t], "a"))}
                      for t in TARGETS}
    log("視窗 %d 個蛋白；小 MAF 的 a 位 %s，Jun %s，Fos %s，NFE2L2 %s"
        % (len(win), [out["windows"][t]["a_layer"] for t in SMAF],
           out["windows"]["JUN"]["a_layer"], out["windows"]["FOS"]["a_layer"],
           out["windows"]["NFE2L2"]["a_layer"]))

    # ================= Q1：實測資料裡的家族分界 =================
    def fam(x):
        if x in SMAF:
            return "sMAF"
        if x in LARGE_MAF:
            return "largeMAF"
        if x in JUN:
            return "Jun"
        if x in FOSF:
            return "Fos"
        if x in ("NFE2L1", "NFE2L2", "NFE2L3", "NFE2"):
            return "NFE2-like"
        if x in ("BACH1", "BACH2"):
            return "BACH"
        return None

    buckets = {}
    for r in truth:
        fa, fb = fam(r["p1"]), fam(r["p2"])
        if not fa or not fb:
            continue
        key = " x ".join(sorted([fa, fb]))
        b = buckets.setdefault(key, {"n": 0, "n_bind": 0, "pairs": []})
        b["n"] += 1
        b["n_bind"] += int(r["kd"] < KD_CUT)
        b["pairs"].append({"p1": r["p1"], "p2": r["p2"], "kd": r["kd"]})
    for b in buckets.values():
        b["pairs"] = sorted(b["pairs"], key=lambda z: z["kd"])[:6]
        b["bind_rate"] = b["n_bind"] / b["n"]
    smaf_ap1 = {k: v for k, v in buckets.items()
                if k in ("Fos x sMAF", "Jun x sMAF")}
    n_sa = sum(v["n"] for v in smaf_ap1.values())
    n_sa_b = sum(v["n_bind"] for v in smaf_ap1.values())
    smaf_partner = {k: v for k, v in buckets.items()
                    if k in ("NFE2-like x sMAF", "BACH x sMAF", "sMAF x sMAF")}
    n_sp = sum(v["n"] for v in smaf_partner.values())
    n_sp_b = sum(v["n_bind"] for v in smaf_partner.values())
    out["Q1_measured_family_separation"] = {
        "kd_cut_nM": KD_CUT,
        "by_family_pair": buckets,
        "small_MAF_x_AP1": {"n": n_sa, "n_bind": n_sa_b,
                            "bind_rate": (n_sa_b / n_sa) if n_sa else None},
        "small_MAF_x_own_partners": {
            "n": n_sp, "n_bind": n_sp_b,
            "bind_rate": (n_sp_b / n_sp) if n_sp else None},
        "reading": ("這一段是**已發表的實測親和力**，不是我們的模型輸出。"
                    "它回答的是「介面相似，功能是不是一樣」這個問題的二聚化層級。"),
    }
    log("Q1 實測：小 MAF × Jun/Fos %d 對中會結合 %d 對（%.0f%%）；"
        "小 MAF × 自己的夥伴（NFE2 類／BACH／小 MAF）%d 對中 %d 對（%.0f%%）"
        % (n_sa, n_sa_b, 100 * n_sa_b / max(n_sa, 1),
           n_sp, n_sp_b, 100 * n_sp_b / max(n_sp, 1)))
    for k in sorted(buckets):
        if "MAF" in k:
            log("   %-22s n=%-3d 會結合 %-3d  最強 %s"
                % (k, buckets[k]["n"], buckets[k]["n_bind"],
                   ", ".join("%s–%s %.0f nM" % (p["p1"], p["p2"], p["kd"])
                             for p in buckets[k]["pairs"][:3])))

    # ================= Q2：兩種算法各自的校準 =================
    rows = []
    for r in truth:
        p1, p2 = r["p1"], r["p2"]
        if p1 not in win or p2 not in win:
            continue
        s, m, k = stat_pair(win[p1], fr[p1], win[p2], fr[p2])
        if k == 0:
            continue
        rows.append({"p1": p1, "p2": p2, "kd": r["kd"],
                     "binds": int(r["kd"] < KD_CUT),
                     "sum": s, "mean": m, "k": k})
    bench = pd.DataFrame(rows)
    y = bench["binds"].to_numpy()
    cal = {}
    for stat in ("sum", "mean"):
        # 會結合 = 分數低（去穩定少），所以 AUC 用 −score
        sc = -bench[stat].to_numpy()
        au = M307.auc(y, sc)
        lo, hi, nboot = M307.auc_ci(y, sc)
        mb = float(bench.loc[bench.binds == 1, stat].mean())
        mn = float(bench.loc[bench.binds == 0, stat].mean())
        cal[stat] = {"auc": float(au), "ci95": [float(lo), float(hi)],
                     "mean_binders": mb, "mean_nonbinders": mn,
                     "detectable_scale": mn - mb,
                     "v7_min": V7_FRACTION * (mn - mb),
                     "boot_used": int(nboot),
                     "n_pairs": int(len(bench)),
                     "n_binders": int(y.sum()),
                     "n_nonbinders": int(len(y) - y.sum())}
        log("Q2 %-4s AUC %.3f [%.3f, %.3f]；會結合平均 %+.2f、不結合 %+.2f → "
            "可偵測尺度 %.2f（V7 門檻 %.3f）"
            % (stat, au, lo, hi, mb, mn, mn - mb, cal[stat]["v7_min"]))
    out["Q2_calibration"] = cal

    # ---------------- G1：已知答案，兩側 ----------------
    g1 = {}
    for stat in ("sum", "mean"):
        i = 0 if stat == "sum" else 1
        nrf = float(np.mean([stat_pair(win["NFE2L2"], fr["NFE2L2"],
                                       win[t], fr[t])[i] for t in SMAF]))
        nb = [stat_pair(win[r["p1"]], fr[r["p1"]], win[r["p2"]], fr[r["p2"]])[i]
              for r in truth
              if r["kd"] >= KD_CUT
              and ((r["p1"] in SMAF and r["p2"] in AP1)
                   or (r["p2"] in SMAF and r["p1"] in AP1))
              and r["p1"] in win and r["p2"] in win]
        nb = [v for v in nb if np.isfinite(v)]
        checks = {
            "auc_ci_lower_above_half": bool(cal[stat]["ci95"][0] > 0.5),
            "NFE2L2_vs_sMAF_on_binding_side": bool(nrf < 0),
            "NFE2L2_vs_sMAF_value": nrf,
            "measured_nonbinders_sMAFxAP1_mean": float(np.mean(nb)) if nb else None,
            "measured_nonbinders_n": len(nb),
            "measured_nonbinders_on_nonbinding_side":
                bool(nb and np.mean(nb) > 0),
        }
        checks["pass"] = bool(checks["auc_ci_lower_above_half"]
                              and checks["NFE2L2_vs_sMAF_on_binding_side"]
                              and checks["measured_nonbinders_on_nonbinding_side"])
        g1[stat] = checks
        log("G1 %-4s AUC下界>0.5 %s｜NFE2L2–小MAF %+.2f（要 <0）%s｜"
            "實測不結合的小MAF×AP-1 平均 %+.2f（n=%d，要 >0）%s → %s"
            % (stat, "✓" if checks["auc_ci_lower_above_half"] else "✗",
               nrf, "✓" if checks["NFE2L2_vs_sMAF_on_binding_side"] else "✗",
               checks["measured_nonbinders_sMAFxAP1_mean"] or float("nan"),
               checks["measured_nonbinders_n"],
               "✓" if checks["measured_nonbinders_on_nonbinding_side"] else "✗",
               "過" if checks["pass"] else "**不過**"))
    out["G1_known_answer"] = g1
    usable = [s for s in ("sum", "mean") if g1[s]["pass"]]
    out["usable_statistics"] = usable
    if not usable:
        out["verdict"] = {"call": "VOID_no_usable_statistic",
                          "reason": "兩種算法的已知答案對照都不過，本步驟不產生設計結論"}
        log("*** 判定：VOID_no_usable_statistic ***")
        return write(1)

    # ---------------- 天然模板的邊際（V4 可達參照） ----------------
    def margin_of(seq, frame, stat):
        i = 0 if stat == "sum" else 1
        sm = [stat_pair(seq, frame, win[t], fr[t])[i] for t in SMAF]
        ap = [stat_pair(seq, frame, win[t], fr[t])[i] for t in AP1]
        return float(np.mean(ap) - np.mean(sm)), float(np.mean(sm)), float(np.mean(ap))

    nat = {}
    for t in SMAF + PARTNERS:
        nat[t] = {s: dict(zip(("margin", "sMAF", "AP1"),
                              margin_of(win[t], fr[t], s)))
                  for s in ("sum", "mean")}
    out["V4_natural_reference"] = {
        "what": "天然 40 殘基視窗在同一把尺、同一種表示法下的邊際",
        "per_template": nat,
        "known_achievable_margin_sum": nat["MAFG"]["sum"]["margin"],
    }
    log("V4 天然可達參照：MAFG %+.2f（sum）／%+.2f（mean）；NFE2L2 %+.2f／%+.2f"
        % (nat["MAFG"]["sum"]["margin"], nat["MAFG"]["mean"]["margin"],
           nat["NFE2L2"]["sum"]["margin"], nat["NFE2L2"]["mean"]["margin"]))

    # ---------------- G2：虛無 ----------------
    g2 = {}
    for sc_name in SCAFFOLDS:
        rng = np.random.default_rng(SHUF_SEED)
        arr = np.frombuffer(win[sc_name].encode(), dtype="S1")
        vals = {"sum": [], "mean": []}
        for _ in range(NSHUF):
            sh = "".join(x.decode() for x in rng.permutation(arr))
            f2 = best_frame(sh)[0]
            for s in ("sum", "mean"):
                vals[s].append(margin_of(sh, f2, s)[0])
        g2[sc_name] = {}
        for s in ("sum", "mean"):
            v = np.asarray([x for x in vals[s] if np.isfinite(x)], float)
            shp = M306.shape(v)
            g2[sc_name][s] = {
                "n": int(len(v)), "sd": float(v.std(ddof=1)),
                "mean": float(v.mean()),
                "shape_verdict": shp["shape_verdict"],
                "shape_verdict_why": shp["shape_verdict_why"],
                "max_gap": shp["max_gap"], "main_n": shp["main_n"],
                "main_sd": shp["main_sd"],
                "gap_crit_95": shp["gap_crit_95"],
                "gap_over_main_sd": shp["gap_over_main_sd"],
                "pass": bool(v.std(ddof=1) > 0)}
    out["G2_null"] = {"n_shuffles": NSHUF, "seed": SHUF_SEED,
                      "null_is_pipeline_level": "打亂後重新定框再計分",
                      "per_scaffold": g2,
                      "pass": bool(all(g2[c][s]["pass"]
                                       for c in SCAFFOLDS for s in ("sum", "mean")))}
    if not out["G2_null"]["pass"]:
        out["verdict"] = {"call": "VOID_null_degenerate", "reason": "虛無 sd = 0"}
        log("*** 判定：VOID_null_degenerate ***")
        return write(1)
    log("G2 虛無 sd %s → 過"
        % {c: {s: round(g2[c][s]["sd"], 3) for s in ("sum", "mean")}
           for c in SCAFFOLDS})

    # ================= Q3：負向設計（窮舉 a 位） =================
    des_rows = []
    n_cells = 0
    for sc_name in SCAFFOLDS:
        seq0, f0 = win[sc_name], fr[sc_name]
        apos = positions(seq0, f0, "a")
        # 每個位置 × 每個候選殘基 × 每個標的，先把能量查好
        tgt_a = {t: [win[t][i] for i in positions(win[t], fr[t], "a")]
                 for t in TARGETS}
        npair = {t: min(len(apos), len(tgt_a[t])) for t in TARGETS}
        tab = {}
        for i in range(len(apos)):
            for x in ALPHABET:
                for t in TARGETS:
                    v = (ddg(x, tgt_a[t][i]) if i < npair[t] else None)
                    tab[(i, x, t)] = v
        for combo in itertools.product(ALPHABET, repeat=len(apos)):
            n_cells += 1
            sums, ks = {}, {}
            for t in TARGETS:
                tot, k = 0.0, 0
                for i, x in enumerate(combo):
                    v = tab[(i, x, t)]
                    if v is not None:
                        tot += v
                        k += 1
                sums[t], ks[t] = tot, k
            rec = {"scaffold": sc_name, "a_layer": "".join(combo)}
            for s in ("sum", "mean"):
                val = {t: (sums[t] if s == "sum"
                           else (sums[t] / ks[t] if ks[t] else np.nan))
                       for t in TARGETS}
                sm = float(np.mean([val[t] for t in SMAF]))
                apv = float(np.mean([val[t] for t in AP1]))
                jun = float(np.mean([val[t] for t in JUN]))
                fos = float(np.mean([val[t] for t in FOSF]))
                par = float(np.mean([val[t] for t in PARTNERS]))
                rec[f"{s}_sMAF"] = sm
                rec[f"{s}_AP1"] = apv
                rec[f"{s}_Jun"] = jun
                rec[f"{s}_Fos"] = fos
                rec[f"{s}_partners"] = par
                rec[f"{s}_margin"] = apv - sm
                rec[f"{s}_keep"] = bool(sm < 0)
            des_rows.append(rec)
    des = pd.DataFrame(des_rows)
    expected = len(SCAFFOLDS) * len(ALPHABET) ** 6
    out["Q3_coverage"] = {"n_designs": int(len(des)), "expected": expected,
                          "complete": bool(len(des) == expected == n_cells)}
    log("Q3 窮舉 %d 條（預期 %d）→ %s"
        % (len(des), expected, "零缺漏" if out["Q3_coverage"]["complete"]
           else "**有缺漏**"))
    if not out["Q3_coverage"]["complete"]:
        out["verdict"] = {"call": "VOID_incomplete_enumeration",
                          "reason": "窮舉有缺漏"}
        return write(1)

    # 定框穩定性（實作時補上）
    def frame_stable(sc_name, combo):
        seq0, f0 = win[sc_name], fr[sc_name]
        apos = positions(seq0, f0, "a")
        s = list(seq0)
        for i, p in enumerate(apos):
            s[p] = combo[i]
        return best_frame("".join(s))[0] == f0

    des["frame_stable"] = [frame_stable(r.scaffold, r.a_layer)
                           for r in des.itertuples()]
    out["frame_stability"] = {
        "added_at_implementation": True,
        "n_stable": int(des.frame_stable.sum()), "n_total": int(len(des)),
        "why": ("7 框法用 d 位的疏水性計分，改 a 位有可能讓它選到另一個框；"
                "框一變，分數的意義就變了"),
    }
    log("定框穩定的設計 %d / %d"
        % (out["frame_stability"]["n_stable"], len(des)))

    # 最佳解（兩種算法都要過，且 keep 約束成立）
    best = {}
    for s in usable:
        ok = des[des[f"{s}_keep"]]
        for tag, sub in (("all", ok), ("frame_stable", ok[ok.frame_stable])):
            if not len(sub):
                best[f"{s}_{tag}"] = None
                continue
            r = sub.loc[sub[f"{s}_margin"].idxmax()]
            best[f"{s}_{tag}"] = {
                "scaffold": r.scaffold, "a_layer": r.a_layer,
                "margin": float(r[f"{s}_margin"]),
                "sMAF": float(r[f"{s}_sMAF"]), "AP1": float(r[f"{s}_AP1"]),
                "Jun": float(r[f"{s}_Jun"]), "Fos": float(r[f"{s}_Fos"]),
                "partners": float(r[f"{s}_partners"]),
                "frame_stable": bool(r.frame_stable),
                "margin_vs_detectable_scale":
                    float(r[f"{s}_margin"]) / cal[s]["detectable_scale"],
                "margin_vs_natural_MAFG":
                    float(r[f"{s}_margin"]) / nat["MAFG"][s]["margin"],
            }
    out["Q3_best"] = best
    for k, v in best.items():
        if v:
            log("Q3 最佳（%s）%s 骨架 a 位 %s：邊際 %+.2f（可偵測尺度的 %.2f 倍、"
                "天然 MAFG 的 %.2f 倍）；小 MAF %+.2f、Jun %+.2f、Fos %+.2f、"
                "天然夥伴 %+.2f"
                % (k, v["scaffold"], v["a_layer"], v["margin"],
                   v["margin_vs_detectable_scale"], v["margin_vs_natural_MAFG"],
                   v["sMAF"], v["Jun"], v["Fos"], v["partners"]))

    # ---------------- G3：人工製品對照（分開 MAFG 與 MAFK） ----------------
    g3 = {}
    for s in usable:
        i = 0 if s == "sum" else 1
        vals = []
        for sc_name in SCAFFOLDS:
            seq0, f0 = win[sc_name], fr[sc_name]
            apos = positions(seq0, f0, "a")
            for combo in itertools.product(ALPHABET, repeat=len(apos)):
                sq = list(seq0)
                for j, p in enumerate(apos):
                    sq[p] = combo[j]
                sq = "".join(sq)
                g = stat_pair(sq, f0, win[PARALOG_A], fr[PARALOG_A])[i]
                k = stat_pair(sq, f0, win[PARALOG_B], fr[PARALOG_B])[i]
                if np.isfinite(g) and np.isfinite(k) and g < 0:
                    vals.append({"scaffold": sc_name, "a_layer": "".join(combo),
                                 "on_target": g, "off_target": k, "margin": k - g})
        v = pd.DataFrame(vals)
        bestp = v.loc[v.margin.idxmax()] if len(v) else None
        scale = cal[s]["detectable_scale"]
        g3[s] = {
            "pair": [PARALOG_A, PARALOG_B],
            "n_designs_meeting_keep_on_target": int(len(v)),
            "best_paralog_margin": float(bestp.margin) if bestp is not None else None,
            "best_a_layer": bestp.a_layer if bestp is not None else None,
            "detectable_scale": scale,
            "ratio_to_scale": (float(bestp.margin) / scale) if bestp is not None else None,
            # **三態，不是兩態**：對照集空的時候「不過」是錯的判法 ——
            # 那代表對照沒有東西可判（沒有設計滿足 on-target 約束），
            # 不是「偵測到人工製品」。這個分支是 338_gatetest.py 的情境 5 抓出來的。
            "status": ("不適用" if bestp is None
                       else ("過" if bestp.margin < scale else "不過")),
            "pass": bool(bestp is not None and bestp.margin < scale),
            "mechanism_note": ("`MAFK` 的 a 位第 2 個是 R，**不在表格裡** —— "
                               "所以 MAFG／MAFK 的可計分對數不同（5 對 4），"
                               "任何非零邊際要先當成涵蓋差異而不是化學差異。"),
        }
        log("G3 人工製品對照（%s）：最佳 %s−%s 邊際 %s（可偵測尺度 %.2f 的 %.2f 倍）→ %s"
            % (s, PARALOG_A, PARALOG_B,
               ("%+.2f" % bestp.margin) if bestp is not None else "無",
               scale, g3[s]["ratio_to_scale"] or float("nan"),
               g3[s]["status"] if g3[s]["status"] != "不過" else "**不過**"))
    out["G3_artefact_control"] = g3
    if any(g3[s]["status"] == "不過" for s in usable):
        out["verdict"] = {
            "call": "VOID_margins_are_artefact",
            "reason": ("同一套窮舉也能在「實測分不開、本專案列為需要濕實驗」的"
                       "MAFG／MAFK 上造出 ≥ 可偵測尺度的邊際 → Q3 的邊際不可信"),
            "Q1_still_stands": "Q1 是已發表的實測資料，不受本判定影響",
        }
        log("*** 判定：VOID_margins_are_artefact ***")
        des.to_csv(f"{a_.outstem}.csv.gz", index=False)  # 31250 列，壓縮存放
        return write(1)

    # ---------------- 事後敏感度：Asn 用量 vs 邊際 ----------------
    # **這一段是看到無約束最佳解之後才加的**（最佳解在六個 a 位裡放了四個 Asn）。
    # 理由：Vinson 表格量的是**耦合能**（相對 A↔A 的 ΔΔΔG_int），
    # 是「配不配」的量，**不含絕對穩定度**。核心塞四個 Asn 在絕對穩定度上
    # 很可能根本不折疊，而這把尺沒有那一項 —— 最佳化器會直接走進
    # 「很專一但不折疊」。天然拉鍊的用量是**一個** Asn（小 MAF 的 a 位 KKVNLY）。
    # 所以把整條權衡曲線報出來（不挑點、不訂新門檻），讓讀者自己看代價。
    des["n_asn"] = [s.count("N") for s in des.a_layer]
    curve = {}
    for s in usable:
        ok = des[des[f"{s}_keep"] & des.frame_stable]
        rowsc = []
        for n in range(0, 7):
            sub = ok[ok.n_asn == n]
            if not len(sub):
                rowsc.append({"n_asn": n, "n_designs": 0})
                continue
            r = sub.loc[sub[f"{s}_margin"].idxmax()]
            rowsc.append({
                "n_asn": n, "n_designs": int(len(sub)),
                "best_a_layer": r.a_layer, "scaffold": r.scaffold,
                "margin": float(r[f"{s}_margin"]),
                "sMAF": float(r[f"{s}_sMAF"]),
                "Jun": float(r[f"{s}_Jun"]), "Fos": float(r[f"{s}_Fos"]),
                "partners": float(r[f"{s}_partners"]),
                "margin_vs_detectable_scale":
                    float(r[f"{s}_margin"]) / cal[s]["detectable_scale"],
                "margin_vs_natural_MAFG":
                    float(r[f"{s}_margin"]) / nat["MAFG"][s]["margin"]})
        curve[s] = rowsc
    out["post_hoc_asn_tradeoff"] = {
        "added_after_seeing_result": True,
        "why": ("耦合能是專一性的量，不是絕對穩定度；核心多個 Asn 在絕對穩定度上"
                "很可能不折疊，而這把尺沒有那一項。天然拉鍊只用一個 Asn。"),
        "natural_sMAF_a_layer_asn_count": out["windows"]["MAFG"]["a_layer"].count("N"),
        "curve": curve,
        "does_not_change_verdict": ("判定講的是『邊際在這把尺上達得到』，"
                                    "由無約束最佳解確立；本段只報代價曲線"),
    }
    log("事後權衡（sum，定框穩定且 keep 成立）：")
    for r in curve.get("sum", []):
        if r.get("n_designs"):
            log("   Asn %d 個：最佳 %s（%s）邊際 %+.2f（尺度的 %.2f 倍）"
                "｜小 MAF %+.2f、Jun %+.2f、夥伴 %+.2f"
                % (r["n_asn"], r["best_a_layer"], r["scaffold"], r["margin"],
                   r["margin_vs_detectable_scale"], r["sMAF"], r["Jun"],
                   r["partners"]))

    # ---------------- 事先預測 ----------------
    b = best.get("sum_frame_stable") or best.get("sum_all")
    smaf_a = out["windows"]["MAFG"]["a_layer"]
    nrf_a = out["windows"]["NFE2L2"]["a_layer"]

    def ident(x, y):
        return sum(1 for p, q in zip(x, y) if p == q) / len(y)

    n_sel = None
    if b:
        # P3：小 MAF 是 K/R 而 Jun 是 I/V 的 a 位上，有沒有放 N
        jun_a = out["windows"]["JUN"]["a_layer"]
        idx = [i for i in range(len(smaf_a))
               if smaf_a[i] in "KR" and jun_a[i] in "IV"]
        n_sel = {"positions": idx,
                 "designed": "".join(b["a_layer"][i] for i in idx),
                 "all_N": bool(idx and all(b["a_layer"][i] == "N" for i in idx))}
    preds = [
        {"id": "P1", "text": "G1 兩種算法都過", "conf": 0.75,
         "hit": bool(len(usable) == 2), "observed": usable},
        {"id": "P2", "text": "最佳設計的邊際 ≥ 天然 MAFG 的 +4.40", "conf": 0.70,
         "hit": bool(b and b["margin"] >= nat["MAFG"]["sum"]["margin"]),
         "observed": b["margin"] if b else None},
        {"id": "P3", "text": "最佳設計在「小 MAF 是 K/R、Jun 是 I/V」的 a 位上放 N",
         "conf": 0.80, "hit": bool(n_sel and n_sel["all_N"]),
         "observed": n_sel},
        {"id": "P4", "text": "G3 人工製品對照會過", "conf": 0.60,
         "hit": bool(all(g3[s]["status"] == "過" for s in usable)),
         "observed": {s: g3[s]["best_paralog_margin"] for s in usable}},
        {"id": "P5", "text": "最佳設計對 NFE2L2／BACH1 沒有選擇性（也會結合）",
         "conf": 0.75, "hit": bool(b and b["partners"] < 0),
         "observed": b["partners"] if b else None},
        {"id": "P6", "text": "最佳設計的 a 位更像小 MAF 自己的拉鍊而不是 NFE2L2",
         "conf": 0.65,
         "hit": bool(b and ident(b["a_layer"], smaf_a) > ident(b["a_layer"], nrf_a)),
         "observed": {"vs_MAFG_a_layer": ident(b["a_layer"], smaf_a) if b else None,
                      "vs_NFE2L2_a_layer": ident(b["a_layer"], nrf_a) if b else None,
                      "MAFG_a_layer": smaf_a, "NFE2L2_a_layer": nrf_a}},
    ]
    out["predictions"] = {"rows": preds, "n_hit": sum(1 for p in preds if p["hit"]),
                          "n_total": len(preds)}
    for p in preds:
        log("預測 %s（信心 %.0f%%）：%s → %s"
            % (p["id"], 100 * p["conf"], p["text"], "中" if p["hit"] else "**不中**"))

    # ---------------- 判定 ----------------
    scale = cal["sum"]["detectable_scale"]
    if b and b["margin"] >= scale:
        call = "negative_design_feasible_on_measured_energies"
        reason = ("在一把有實測區辨力的尺上（%s AUC %.3f [%.3f, %.3f]），"
                  "目標函數同時含『保住小 MAF』與『罰掉 Jun／Fos』的窮舉"
                  "找得到邊際 %+.2f kcal/mol 的序列，是可偵測尺度 %.2f 的 %.2f 倍、"
                  "天然 MAFG 拉鍊的 %.2f 倍，而且小 MAF 側仍在會結合側（%+.2f）。"
                  % ("sum", cal["sum"]["auc"], cal["sum"]["ci95"][0],
                     cal["sum"]["ci95"][1], b["margin"], scale,
                     b["margin_vs_detectable_scale"], b["margin_vs_natural_MAFG"],
                     b["sMAF"]))
    else:
        call = "no_margin_above_detectable_scale"
        reason = ("最佳邊際 %s 未達可偵測尺度 %.2f → 依 V7 判無檢定力。"
                  % (("%+.2f" % b["margin"]) if b else "無", scale))
    out["verdict"] = {
        "call": call, "reason": reason,
        "cannot_claim": [
            "不是「做出了有選擇性的黏合劑」：產出是一條 40 殘基肽的序列與它在"
            "實測能量尺上的邊際，沒有結構、沒有親和力、沒有任何實驗。",
            "邊際不是親和力也不是 ΔΔG 預測值（加總不完整、host 不同）。",
            "不取代也不復活現有 90 殘基設計的任何判定（236／244／294／295／301）。",
            "沒有分開小 MAF 旁系 —— G3 正是用來擋這句話的。",
            "**邊際是專一性，不是穩定度**：表格量的是相對 A↔A 的耦合能，"
            "不含絕對折疊自由能。無約束最佳解在六個核心位置放四個 Asn，"
            "天然拉鍊只放一個 —— 這把尺看不到「不折疊」這個失敗模式。",
            "Q1 的「不交叉」是二聚化層級的實測事實，不等於下游功能不重疊。",
        ]}
    log("*** 判定：%s ***" % call)
    log(reason)

    des.to_csv(f"{a_.outstem}.csv.gz", index=False)  # 31250 列，壓縮存放
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
