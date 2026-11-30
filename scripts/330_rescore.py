#!/usr/bin/env python
"""步驟 330：用在正確量測情境裡證明可達的守門，重新評分步驟 328 的既有樣本。

規則來自 `results/330_PREREGISTRATION.md`（負責人對 D-023 裁示 A）。

**零新運算** —— 用 328 已跑完的 140 個樣本，以及 314／297／327／290 的既有產物。

**只有一道守門被取代**：328 的 G3「模組對 template 的 RMSD < 5 Å」。
那個 5 Å 的可達性是在**模組單獨摺疊**那一格證明的（1.4745 Å），
而被判定的是**融合構築**那幾格 —— 同一個 template 在融合構築裡只到 7.321 Å，
所以連「template 確實生效」的那一臂自己都過不了，三個骨架因此全被判掉。

**G3′a（新）**：加 template 的臂，模組對 template 的 RMSD 必須比無 template 的臂低，
降幅 ≥ 該差值標準誤的 2 倍。可達性由 327 的 SPOP **融合**臂證明（10.20 倍），
**與被判定的量在同一個量測情境**。不會永遠放行：餵無 template 臂 → 降幅 0 → 判否
（本支會把這個自我檢定跑出來寫進輸出）。

G1／G2／G4／G5 與假說、主要量、門檻全部逐字沿用 328，**一個字都沒改**。
G1 因此仍會排除 TRIM21（提升 +6.3 < 10）；G1 本身可能有同一類的規格問題，
但那是從 328 的結果看來的，所以另立 D-025 請負責人裁示，本支不動它。

用法：
    env/tonsilmcl/bin/python -I scripts/330_rescore.py --verify_only
    env/tonsilmcl/bin/python -I scripts/330_rescore.py

結束碼：0 正常；1 守門判定作廢；2 非預期例外。
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import importlib.util as _u
import json
import os
import sys
import traceback

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
ROOT_290 = "/var/tmp/af3_290/out"      # 母體參照（分母）
ROOT_297 = "/var/tmp/af3_297/out"      # RNF4 無 template
ROOT_314 = "/var/tmp/af3_314/out"      # SPOP／TRIM21 無 template
ROOT_327 = "/var/tmp/af3_327/out"      # SPOP 加 template（保留率沿用）
ROOT_328 = "/var/tmp/af3_328/out"      # TRIM21／RNF4 加 template ＋ SPOP 批次對照

N_PER_CELL = 20
SMAF = ["MAFG", "MAFK", "MAFF"]
SCAF_ORDER = ("TRIM21", "RNF4", "SPOP")

# --- 沿用 328，一個字都沒改 ---
IFACE_P = 0.5
MIN_IFACE_POS = 10
RETAIN_MIN = 0.80
G1_MIN_PLDDT = 60.0
G1_MIN_GAIN = 10.0
G2_REF_SPOP_MAFG = 0.7493
G2_TOL = 0.02
REF_NO_TMPL = {
    "SPOP": {"MAFG": 0.9068, "MAFK": 0.9371, "MAFF": 0.9490},
    "TRIM21": {"MAFG": 0.682, "MAFK": 0.747, "MAFF": 0.555},
    "RNF4": {"MAFG": 0.9390, "MAFK": 0.9742, "MAFF": 0.9648},
}
REF_TMPL_SPOP = {"MAFG": 0.7493, "MAFK": 0.8527, "MAFF": 0.8387}
AFDB_MODULE = {"SPOP": 90.0, "TRIM21": 89.6, "RNF4": 91.6}

# --- 取代 328 的 G3 ---
G3A_MIN_SEM = 2.0            # 降幅至少要是差值標準誤的幾倍
G3B_MAX_CLOSURE_SPREAD = 2.0  # 封閉比例相差超過幾倍就宣告解析不對等
# 可達性參照（327 的 SPOP 融合臂，與被判定的量同情境；不是被判定的量本身）
G3A_REACH_REF = {"cell": "327 的 P1_MAFG（融合構築）",
                 "untemplated_rmsd": 20.839, "untemplated_sd": 3.134,
                 "templated_rmsd": 7.321, "templated_sd": 5.028, "n": 20,
                 "reduction": 13.518, "sem": 1.3248, "ratio": 10.20}

# G1／G3′a 用哪一格（沿用 328：逐骨架只用 MAFG，n = 20）
TMPL_ARM = {"SPOP": (ROOT_328, "Q_SPOP_MAFG_ctrl"),
            "TRIM21": (ROOT_328, "Q_TRIM21_MAFG"),
            "RNF4": (ROOT_328, "Q_RNF4_MAFG")}
UNTMPL_ARM = {"SPOP": (ROOT_314, "MAFG__S1_SPOP"),
              "TRIM21": (ROOT_314, "MAFG__T1_TRIM21c"),
              "RNF4": (ROOT_297, "MAFG__F2_RING_NLS")}
# 保留率的三個標的
RET_ARM = {"SPOP": (ROOT_327, "P1_%s"),
           "TRIM21": (ROOT_328, "Q_TRIM21_%s"),
           "RNF4": (ROOT_328, "Q_RNF4_%s")}


def _load(mod, path):
    s = _u.spec_from_file_location(mod, path)
    m = _u.module_from_spec(s)
    try:
        s.loader.exec_module(m)
    except SystemExit:
        pass
    return m


_m314 = _load("_m314", f"{BASE}/scripts/314_fusion2.py")
_m306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m327 = _load("_m327", f"{BASE}/scripts/327_templated.py")
_m328 = _load("_m328", f"{BASE}/scripts/328_three_scaffolds.py")


def log(*a):
    print("[330]", *a, flush=True)


def n_done(root, cell):
    return len(glob.glob(f"{root}/{cell}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def arm_stats(root, cell, name, sc):
    """一個臂的逐樣本量：模組 pLDDT、模組對 template 的 RMSD、黏合劑 pLDDT。

    這是 328 的 `module_stats` 的一般化版本 —— 原版把輸出根目錄寫死成 328 的
    `OUT`，所以量不到無 template 的臂（在 314／297 底下）。
    """
    d = sc[name]
    cd = _m327.pick(root, cell)
    if cd is None:
        return None
    ca = _m328.tmpl_ca(d["cif"])
    tgt = np.asarray([ca[d["uniprot_from"] + k] for k in range(len(d["frag"]))],
                     float)
    mod, rms, bnd = [], [], []
    for cif in sorted(glob.glob(f"{cd}/seed-*_sample-*/*_model.cif")):
        xyz, pl, _num = _m327.ca_and_plddt(cif, "B")
        if len(pl) < len(d["seq"]) - 5:
            continue
        i, n = d["module_off"], len(d["frag"])
        b = d["binder_off"]
        mod.append(float(np.mean(pl[i:i + n])))
        rms.append(_m327.kabsch_rmsd(xyz[i:i + n], tgt))
        bnd.append(float(np.mean(pl[b:b + 90])))
    if not rms:
        return None
    return (np.asarray(mod, float), np.asarray(rms, float),
            np.asarray(bnd, float))


def g3a(rms_untmpl, rms_tmpl):
    """G3′a：降幅是否達差值標準誤的 2 倍。回傳整組數字，不只回布林。"""
    mu, mt = float(np.mean(rms_untmpl)), float(np.mean(rms_tmpl))
    su = float(np.std(rms_untmpl, ddof=1)) if len(rms_untmpl) > 1 else float("nan")
    st = float(np.std(rms_tmpl, ddof=1)) if len(rms_tmpl) > 1 else float("nan")
    nu, nt = len(rms_untmpl), len(rms_tmpl)
    sem = float(np.sqrt(su ** 2 / nu + st ** 2 / nt))
    red = mu - mt
    ratio = red / sem if sem else float("nan")
    return {"untemplated_rmsd": mu, "untemplated_sd": su, "n_untemplated": nu,
            "templated_rmsd": mt, "templated_sd": st, "n_templated": nt,
            "reduction": red, "sem_of_difference": sem,
            "reduction_in_sem": ratio, "min_required_sem": G3A_MIN_SEM,
            "closure_fraction": red / mu if mu else float("nan"),
            "pass": bool(ratio == ratio and ratio >= G3A_MIN_SEM)}


def verify():
    tseq, bseq, sc = _m328.scaffolds()
    n0 = len(bseq[_m314.PARENT])
    log("黏合劑 %d 殘基；母體參照 %s" % (n0, _m314.PARENT))
    missing = []
    for name in SCAF_ORDER:
        d = sc[name]
        log("  %-7s 構築 %3d 殘基｜模組 %3d aa 在 0-based 第 %3d 位｜"
            "黏合劑位移 %3d｜template %s"
            % (name, len(d["seq"]), len(d["frag"]), d["module_off"],
               d["binder_off"], os.path.basename(d["cif"])))
        for role, (root, cell) in (("加 template", TMPL_ARM[name]),
                                   ("無 template", UNTMPL_ARM[name])):
            got = n_done(root, cell)
            flag = "" if got >= N_PER_CELL else "  ← **不足**"
            log("      %s %-22s %2d 樣本%s" % (role, cell, got, flag))
            if got < N_PER_CELL:
                missing.append(cell)
        root, pat = RET_ARM[name]
        for t in SMAF:
            got = n_done(root, pat % t)
            if got < N_PER_CELL:
                missing.append(pat % t)
    for t in SMAF:
        if n_done(ROOT_290, "%s__%s" % (t, _m314.PARENT)) < N_PER_CELL:
            missing.append("%s__%s（母體）" % (t, _m314.PARENT))
    if missing:
        raise SystemExit("[330] 這些格的樣本不足，不算：%s" % "、".join(missing))
    log("G0 過：所有要用的格都有 %d 樣本，零新運算" % N_PER_CELL)
    return tseq, bseq, sc, n0


def judge(outstem):
    tseq, bseq, sc, n0 = verify()
    out = {"prereg": "results/330_PREREGISTRATION.md",
           "basis": "負責人 2026-12-01 對 D-023 裁示 A",
           "new_compute": False,
           "question": ("在把 328 那道不可達的 RMSD 守門換成「在融合構築裡"
                        "template 有沒有把模組拉向自己」之後，三個骨架裡"
                        "哪些進得到比較、保留率排名如何"),
           "replaced_gate_only": "G3（328 的 RMSD < 5 Å）",
           "carried_over_verbatim": ["G1", "G2", "G4", "G5", "H1", "H2", "H3",
                                     "主要量", "門檻 0.80", "界面定義 0.5"],
           "G3A_reachability_reference": G3A_REACH_REF,
           "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2,
                  ensure_ascii=False, default=str)
        return rc

    # --- G4 覆蓋（verify 已擋，這裡留紀錄）---
    out["gates"]["G4_coverage"] = {"per_cell": N_PER_CELL, "pass": True}

    # --- G1（沿用）與 G3′a（取代）逐骨架 ---
    excluded, per = [], {}
    for name in SCAF_ORDER:
        st_t = arm_stats(*TMPL_ARM[name], name, sc)
        st_u = arm_stats(*UNTMPL_ARM[name], name, sc)
        if st_t is None or st_u is None:
            excluded.append(name)
            per[name] = {"error": "量不到"}
            continue
        mod_t, rms_t, bnd_t = st_t
        mod_u, rms_u, bnd_u = st_u
        base = float(np.mean(mod_u))
        gain = float(np.mean(mod_t)) - base
        ok1 = bool(np.mean(mod_t) >= G1_MIN_PLDDT and gain >= G1_MIN_GAIN)
        g = g3a(rms_u, rms_t)
        shm = _m306.shape(mod_t)
        per[name] = {
            "module_plddt": float(np.mean(mod_t)),
            "module_plddt_untemplated": base, "gain": gain,
            "afdb_reference": AFDB_MODULE[name],
            "resolution_deficit": AFDB_MODULE[name] - base,
            "binder_plddt": float(np.mean(bnd_t)),
            "binder_plddt_untemplated": float(np.mean(bnd_u)),
            "G3A": g, "G1_pass": ok1, "G3A_pass": g["pass"],
            "sd": shm["sd"], "range": float(np.ptp(mod_t)),
            "max_gap": shm["max_gap"], "main_sd": shm["main_sd"],
            "gap_over_main_sd": shm["gap_over_main_sd"],
            "gap_crit_95": shm["gap_crit_95"],
            "multimodal": bool(shm["suspected_multimodal"]),
            # 「有序」不等於「摺成 template 的構型」—— 逐臂記錄，不設門檻
            "note_ordered_is_not_template_conformation": (
                "模組 pLDDT 升到 %.1f，但對 template 的 RMSD 是 %.2f Å"
                % (float(np.mean(mod_t)), g["templated_rmsd"]))}
        log("%-7s G1 模組 pLDDT %5.1f（未加 %5.1f、提升 %+5.1f、AFDB %4.1f）→ %s"
            % (name, np.mean(mod_t), base, gain, AFDB_MODULE[name],
               "過" if ok1 else "**不過**"))
        log("        G3′a RMSD %5.2f → %5.2f Å｜降幅 %6.3f｜標準誤 %.4f｜"
            "%5.2f 倍（門檻 %.0f）｜封閉比例 %.4f → %s"
            % (g["untemplated_rmsd"], g["templated_rmsd"], g["reduction"],
               g["sem_of_difference"], g["reduction_in_sem"], G3A_MIN_SEM,
               g["closure_fraction"], "過" if g["pass"] else "**不過**"))
        if not (ok1 and g["pass"]):
            excluded.append(name)
            log("        → **排除在比較之外**")
    out["gates"]["per_scaffold"] = per
    out["excluded_scaffolds"] = excluded

    # --- 自我檢定：把無 template 臂當受測臂，G3′a 必須判否 ---
    selftest = {}
    for name in SCAF_ORDER:
        st_u = arm_stats(*UNTMPL_ARM[name], name, sc)
        if st_u is None:
            continue
        s = g3a(st_u[1], st_u[1])
        selftest[name] = {"reduction": s["reduction"],
                          "reduction_in_sem": s["reduction_in_sem"],
                          "pass": s["pass"],
                          "expected": False, "ok": bool(not s["pass"])}
    out["G3A_selftest_untemplated_as_test_arm"] = {
        "per_scaffold": selftest,
        "all_correctly_rejected": bool(selftest
                                       and all(v["ok"] for v in selftest.values())),
        "why": "降幅恰為 0 時必須判否，否則這道守門等於永遠放行"}
    log("\n自我檢定（無 template 臂當受測臂，應全部判否）：%s"
        % ("全部正確判否" if out["G3A_selftest_untemplated_as_test_arm"][
            "all_correctly_rejected"] else "**有放行，守門壞了**"))
    if not out["G3A_selftest_untemplated_as_test_arm"]["all_correctly_rejected"]:
        out["verdict"] = {"call": "VOID_gate_always_passes"}
        log("*** 判定：VOID_gate_always_passes ***")
        return write(1)

    included = [n for n in SCAF_ORDER if n not in excluded]
    if not included:
        out["verdict"] = {
            "call": "VOID_no_scaffold_passes_gates",
            "meaning": ("換掉不可達的門檻之後，仍然沒有骨架進到比較 —— "
                        "依預先註冊第 10 節，記為「這條判準下整條融合路線"
                        "不可比」，不得改寫成任何正向敘述")}
        log("*** 判定：VOID_no_scaffold_passes_gates ***")
        return write(1)

    # --- G3′b 封閉比例的對等性（只報告，不排除）---
    cl = {n: per[n]["G3A"]["closure_fraction"] for n in included}
    lo, hi = min(cl.values()), max(cl.values())
    spread = (hi / lo) if lo > 0 else float("inf")
    equal_res = bool(spread <= G3B_MAX_CLOSURE_SPREAD)
    out["gates"]["G3B_closure_comparability"] = {
        "closure_fraction": cl, "spread_ratio": spread,
        "max_allowed_spread": G3B_MAX_CLOSURE_SPREAD,
        "equal_resolution": equal_res, "is_gate": False,
        "consequence": ("解析程度對等，H1 的排名可當判定" if equal_res
                        else "**解析程度不對等**，H1 的排名只能當描述")}
    log("G3′b 封閉比例 %s｜相差 %.2f 倍（上限 %.0f）→ %s"
        % ({k: round(v, 4) for k, v in cl.items()}, spread,
           G3B_MAX_CLOSURE_SPREAD,
           "解析對等" if equal_res else "**解析不對等，排名降為描述**"))

    # --- 保留率（沿用 328 的算法）---
    rows = []
    for name in included:
        d = sc[name]
        for t in SMAF:
            if name == "SPOP":
                rows.append({"scaffold": name, "target": t,
                             "retention": REF_TMPL_SPOP[t],
                             "source": "步驟 327（沿用，由 G2 綁住）",
                             "ref_no_template": REF_NO_TMPL[name][t],
                             "delta": REF_TMPL_SPOP[t] - REF_NO_TMPL[name][t],
                             "n_iface_pos": 41 if t != "MAFF" else 40,
                             "n_seeds": 4})
                continue
            par = _m314.contact_profile(ROOT_290, f"{t}__{_m314.PARENT}", 0, n0)
            root, pat = RET_ARM[name]
            cur = _m314.contact_profile(root, pat % t, d["binder_off"], n0)
            if par is None or cur is None:
                out["verdict"] = {"call": "VOID_incomplete",
                                  "missing": [pat % t]}
                return write(1)
            pprof = par[0]
            iface = np.where(pprof >= IFACE_P)[0]
            base = float(pprof[iface].mean())
            val = float(cur[0][iface].mean())
            rows.append({"scaffold": name, "target": t,
                         "retention": val / base if base else float("nan"),
                         "source": "步驟 328（本次重新評分）",
                         "parent_iface_contact": base,
                         "templated_iface_contact": val,
                         "ref_no_template": REF_NO_TMPL[name][t],
                         "delta": (val / base if base else np.nan)
                                  - REF_NO_TMPL[name][t],
                         "n_iface_pos": int(len(iface)), "n_seeds": cur[1],
                         "per_seed_range": float(np.ptp(cur[2]))})
    out["rows"] = rows
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)

    # --- G5 界面支撐（沿用）---
    thin = df[df.n_iface_pos < MIN_IFACE_POS]
    out["gates"]["G5_iface_support"] = {
        "min_positions": MIN_IFACE_POS, "pass": bool(len(thin) == 0),
        "observed_range": [int(df.n_iface_pos.min()), int(df.n_iface_pos.max())]}
    if len(thin):
        out["verdict"] = {"call": "VOID_no_iface_support"}
        log("*** 判定：VOID_no_iface_support ***")
        return write(1)

    # --- G2 批次對照（沿用）---
    par = _m314.contact_profile(ROOT_290, "MAFG__%s" % _m314.PARENT, 0, n0)
    cur = _m314.contact_profile(ROOT_328, "Q_SPOP_MAFG_ctrl", 0, n0)
    if par is None or cur is None:
        out["verdict"] = {"call": "VOID_incomplete",
                          "missing": ["Q_SPOP_MAFG_ctrl"]}
        return write(1)
    iface = np.where(par[0] >= IFACE_P)[0]
    cv = float(cur[0][iface].mean()) / float(par[0][iface].mean())
    ok2 = bool(abs(cv - G2_REF_SPOP_MAFG) <= G2_TOL)
    out["gates"]["G2_batch_control"] = {
        "ctrl_retention": cv, "ref_327": G2_REF_SPOP_MAFG, "tolerance": G2_TOL,
        "deviation": cv - G2_REF_SPOP_MAFG, "pass": ok2}
    log("G2 批次對照：Q_SPOP_MAFG_ctrl 保留率 %.4f，327 是 %.4f（容差 %.2f）→ %s"
        % (cv, G2_REF_SPOP_MAFG, G2_TOL, "過" if ok2 else "**不過**"))
    if not ok2:
        out["verdict"] = {"call": "VOID_batch_mismatch",
                          "meaning": "SPOP 的三個值借自 327，批次不符就不可比"}
        log("*** 判定：VOID_batch_mismatch —— 整步不解讀 ***")
        return write(1)

    # --- H1／H2／H3（沿用 328 的假說）---
    log("\n保留率（門檻 %.2f）：" % RETAIN_MIN)
    for r in rows:
        log("  %-7s %-5s %.4f（未加 %.4f、變化 %+.4f）%s"
            % (r["scaffold"], r["target"], r["retention"],
               r["ref_no_template"], r["delta"],
               "**過**" if r["retention"] >= RETAIN_MIN else "**不過**"))
    mafg = {r["scaffold"]: r["retention"] for r in rows if r["target"] == "MAFG"}
    rank_t = [k for k, _v in sorted(mafg.items(), key=lambda x: -x[1])]
    rank_u = [k for k, _v in sorted(
        {n: REF_NO_TMPL[n]["MAFG"] for n in included}.items(),
        key=lambda x: -x[1])]
    out["H1_ranking"] = {"templated_by_MAFG": rank_t, "untemplated": rank_u,
                         "changed": bool(rank_t != rank_u),
                         "interpretable_as_verdict": equal_res,
                         "mafg_retention": mafg}
    allpass = {n: bool(all(r["retention"] >= RETAIN_MIN
                           for r in rows if r["scaffold"] == n))
               for n in included}
    out["H2_all_three_targets"] = {"threshold": RETAIN_MIN, "per_scaffold": allpass,
                                   "qualifying": [n for n, v in allpass.items() if v]}
    out["H3_deficit_vs_change"] = {
        n: {"resolution_deficit": per[n]["resolution_deficit"],
            "mafg_delta": next(r["delta"] for r in rows
                               if r["scaffold"] == n and r["target"] == "MAFG")}
        for n in included}

    # --- 尺度（V7）與一個描述性觀察，存進輸出讓稽核的數字查得到出處 ---
    d_mafg = {n: next(r["delta"] for r in rows
                      if r["scaffold"] == n and r["target"] == "MAFG")
              for n in included}
    if len(d_mafg) >= 2:
        vals = sorted(d_mafg.values())
        eff = float(vals[-1] - vals[0])
    else:
        eff = float("nan")
    out["V7_scale"] = {
        "effect": abs(eff),
        "what": "納入比較的骨架之間，MAFG 保留率變化量的差距",
        "known_detectable": 0.667,
        "known_detectable_what": "步驟 314 實測的真頭與打亂頭之差",
        "ratio": abs(eff) / 0.667}
    # 黏合劑自己的 pLDDT 變化 vs 保留率變化 —— **本步驟沒有事先註冊這一項**，
    # 只作描述性紀錄，因為它直接關係到步驟 329 正在測的那個機制。
    out["observation_binder_plddt_vs_retention"] = {
        "not_preregistered": True,
        "per_scaffold": {
            n: {"binder_plddt_change": (per[n]["binder_plddt"]
                                        - per[n]["binder_plddt_untemplated"]),
                "mafg_retention_change": d_mafg.get(n),
                "retention_computed": n in d_mafg}
            for n in SCAF_ORDER if "error" not in per[n]},
        "why": ("步驟 329 在測「鏈上有 template 會不會讓黏合劑被預測得差」。"
                "三個骨架的黏合劑 pLDDT 變化方向不一致，所以這個效應不是"
                "template 本身的必然結果，而與骨架有關")}
    # 公用稽核工具指出 306 的 shape() 在主群變異為 0 時會把雙峰判成非多峰。
    # 本步驟逐臂記錄主群 sd，讓那個盲點適不適用這批資料可以直接查。
    out["shape_blindspot_check"] = {
        "main_sd": {n: per[n].get("main_sd") for n in SCAF_ORDER
                    if "error" not in per[n]},
        "any_main_sd_zero": bool(any(
            (per[n].get("main_sd") == 0) for n in SCAF_ORDER
            if "error" not in per[n])),
        "why": ("主群 sd = 0 時 gap_over_main_sd 變 nan、多峰會被判否；"
                "本批若全部非零，那個盲點不適用")}

    q = out["H2_all_three_targets"]["qualifying"]
    out["verdict"] = {
        "call": ("scaffold_qualifies" if q else "no_scaffold_qualifies"),
        "included_scaffolds": included, "excluded_scaffolds": excluded,
        "qualifying": q,
        "comparison_is_two_way_not_three": bool("TRIM21" in excluded),
        "ranking_is_descriptive_only": bool(not equal_res),
        "meaning": (("這些骨架在三個小 MAF 上都 ≥ %.2f：%s" % (RETAIN_MIN, q)) if q
                    else ("納入比較的骨架都沒有在三個小 MAF 上都 ≥ %.2f —— "
                          "這條判準下融合路線不合格" % RETAIN_MIN))}
    log("\nH2 三標的全過的骨架：%s" % (q or "無"))
    log("判定：%s" % out["verdict"]["call"])
    log("\n*** 還沒完 —— 要寫 results/330_CONCLUSION_AUDIT.md 並通過 "
        "scripts/313_conclusion_audit.py --check 才可以把結論說出去 ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    return judge(f"{RES}/330_rescore")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        sys.exit(2)
