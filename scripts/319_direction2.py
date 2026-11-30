#!/usr/bin/env python
"""步驟 319：BACH1 方向風險，換一個貼近生物學的儀器再測一次。零新運算、零下載。

規則來自 `results/319_PREREGISTRATION.md`。

步驟 308 用 `NFE2L2` 的 **mRNA 量**當「NRF2 主導程度」的代理，得到
r = +0.0282、經驗 p = 0.513（無檢定力）。那個儀器從一開始就偏弱，理由是機制性的：
**NRF2 的核內活性主要由 KEAP1 介導的降解在轉譯後決定**，mRNA 量可以完全不變。
本步驟把第二項換成**七個經典 NRF2 標的的表現量 z 分數平均**，
並先用 KEAP1／NFE2L2 的突變狀態檢驗這個新分數到底有沒有在量 NRF2 活性（C3）。

**預測的符號與 308 完全相同**，而且依註冊**只換這一次** ——
若本步驟也沒過，判定是無檢定力、風險維持開放。

用法：env/tonsilmcl/bin/python -I scripts/319_direction2.py
"""
# preflight-env: env/tonsilmcl
import importlib.util as _u
import json
import math
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
DM = f"{BASE}/data/depmap"
EXPR = f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv"
EFF = f"{DM}/CRISPRGeneEffect.csv"
MUT = f"{DM}/OmicsSomaticMutations.csv"

MIN_LINES = 500                  # C1
N_NULL = 1000                    # C2
NULL_SEED = 0
REF_308_R = 0.0282               # C0：必須重現 308 的 H1
REF_308_TOL = 0.002
C3_ALPHA = 0.01                  # C3：儀器驗證的單尾 p 門檻
MAX_COMPONENT_SHARE = 0.50       # C4／V6

# NRF2 的七個經典標的。**刻意排除** SLC7A11（本專案自己的主軸，會循環）
# 與 MAFG/MAFF/MAFK（被判定的那條線本身）。
NRF2_TARGETS = ["NQO1", "GCLM", "GCLC", "TXNRD1", "HMOX1", "SRXN1", "AKR1C1"]
EXCLUDED = {"SLC7A11": "本專案自己的主軸，放進去會循環論證",
            "MAFG": "被判定的那條線本身",
            "MAFF": "被判定的那條線本身",
            "MAFK": "被判定的那條線本身"}

_sp = _u.spec_from_file_location("_m237", f"{BASE}/scripts/237_paralog_buffering.py")
_m237 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m237)
except SystemExit:
    pass

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[319]", *a, flush=True)


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 10 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan"), 0
    return float(np.corrcoef(x, y)[0, 1]), int(len(x))


def z(v):
    v = np.asarray(v, float)
    s = np.nanstd(v, ddof=1)
    return (v - np.nanmean(v)) / s if s > 0 else np.zeros_like(v)


def mannwhitney_u(a, b):
    """單尾（a > b）Mann-Whitney，常態近似含連續性校正與並列修正。"""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 3 or n2 < 3:
        return float("nan"), float("nan"), n1, n2
    allv = np.concatenate([a, b])
    order = np.argsort(allv, kind="mergesort")
    ranks = np.empty(len(allv), float)
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    r1 = ranks[:n1].sum()
    u1 = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    _, counts = np.unique(allv, return_counts=True)
    tie = float(np.sum(counts ** 3 - counts))
    n = n1 + n2
    var = (n1 * n2 / 12.0) * ((n + 1) - tie / (n * (n - 1.0)))
    if var <= 0:
        return float(u1), float("nan"), n1, n2
    zz = (u1 - mu - 0.5) / np.sqrt(var)
    p = 0.5 * math.erfc(zz / math.sqrt(2.0))       # 單尾 a > b（np.math 已移除）
    return float(u1), float(p), n1, n2


def load_mutations():
    """KEAP1 的 LikelyLoF 與 NFE2L2 的 Hotspot —— NRF2 組成性活化的細胞株。"""
    want = {"ModelID", "HugoSymbol", "LikelyLoF", "Hotspot"}
    hdr = pd.read_csv(MUT, nrows=0)
    cols = [c for c in hdr.columns if c in want]
    missing = want - set(cols)
    if missing:
        raise SystemExit("[319] 突變檔缺欄位：%s" % sorted(missing))
    df = pd.read_csv(MUT, usecols=cols, low_memory=False)
    df = df[df.HugoSymbol.isin(["KEAP1", "NFE2L2"])]

    def truthy(s):
        return s.astype(str).str.strip().str.lower().isin(("true", "yes", "1", "y"))

    keap = set(df.loc[(df.HugoSymbol == "KEAP1") & truthy(df.LikelyLoF), "ModelID"])
    nrf2 = set(df.loc[(df.HugoSymbol == "NFE2L2") & truthy(df.Hotspot), "ModelID"])
    return keap, nrf2, len(df)


def main():
    out = {"prereg": "results/319_PREREGISTRATION.md",
           "data": "DepMap 24Q4（本機）", "zero_gpu": True,
           "instrument": ("dom = z(log1p BACH1 TPM) − z(NRF2 活性分數)；"
                          "活性分數 = 七個經典 NRF2 標的表現量 z 分數的平均"),
           "nrf2_targets": NRF2_TARGETS,
           "excluded_genes_and_why": EXCLUDED,
           "sign_convention": ("gene effect 負值 = 依賴；"
                               "若 BACH1 主導使擋 MAFG 變無害 → 正相關"
                               "（與步驟 308 同向）"),
           "prior_attempt": {"step": 308, "r": 0.0282, "empirical_p": 0.513,
                             "verdict": "無檢定力，風險維持開放"},
           "commitments": ["預測符號與 308 相同",
                           "只換這一次儀器；若再失敗則判無檢定力，不再換第三個",
                           "C3 是可能失敗的決定性守門，答案是否不看 H1"]}

    def write(rc):
        json.dump(out, open(f"{RES}/319_direction2.json", "w"), indent=2,
                  ensure_ascii=False)
        return rc

    for p in (EXPR, EFF, MUT):
        if not os.path.exists(p):
            sys.exit("[319] 缺檔案：%s" % p)

    need = ["BACH1", "NFE2L2"] + NRF2_TARGETS
    X = _m237.load(EXPR, need)
    E = _m237.load(EFF, ["MAFG"])
    D = X.join(E["MAFG"].rename("eff_MAFG"), how="inner").dropna()
    out["C1_lines"] = {"n_lines": int(len(D)), "min_required": MIN_LINES,
                       "pass": bool(len(D) >= MIN_LINES)}
    log("C1 可用細胞株 %d（門檻 %d）→ %s"
        % (len(D), MIN_LINES, "過" if len(D) >= MIN_LINES else "**不過**"))
    if len(D) < MIN_LINES:
        out["verdict"] = {"call": "VOID_too_few_lines"}
        return write(1)

    # --- C0：用舊儀器重現 308 的 H1 ---
    old_ratio = np.log2((np.expm1(D["BACH1"]) + 1e-3) / (np.expm1(D["NFE2L2"]) + 1e-3))
    r_old, n_old = pearson(old_ratio, D["eff_MAFG"])
    ok0 = bool(np.isfinite(r_old) and abs(r_old - REF_308_R) <= REF_308_TOL)
    out["C0_reproduce_308"] = {"r": r_old, "reference": REF_308_R,
                               "tol": REF_308_TOL, "n": n_old, "pass": ok0}
    log("C0 用舊儀器重現 308：r = %+.4f（參考 %.4f，容差 %.3f）→ %s"
        % (r_old, REF_308_R, REF_308_TOL, "過" if ok0 else "**不過**"))
    if not ok0:
        out["verdict"] = {"call": "VOID_pipeline_mismatch"}
        return write(1)

    # --- 新儀器 ---
    act = np.mean(np.vstack([z(D[g].values) for g in NRF2_TARGETS]), axis=0)
    D = D.assign(nrf2_act=act)
    dom = z(D["BACH1"].values) - z(D["nrf2_act"].values)
    D = D.assign(dom=dom)

    # --- C4／V6：沒有單一標的可以主導活性分數 ---
    # 佔比 = cov(z_g, act) / (k · var(act))，k = 基因數。
    # **第一版漏了除以 k**，於是 SRXN1 算出 1.156 —— 佔比不可能 > 1，
    # 閘門因此擋下（0.50 的門檻沒有動，錯的是公式）。
    # 推導：act = (1/k)Σz_i ⇒ Σ_g cov(z_g, act) = k · var(act)，
    # 所以未除以 k 時各基因加總為 k 而不是 1。
    shares = {}
    k = len(NRF2_TARGETS)
    tot = float(np.var(act, ddof=1))
    for g in NRF2_TARGETS:
        zz = z(D[g].values)
        shares[g] = (float(np.cov(zz, act, ddof=1)[0, 1] / (k * tot))
                     if tot > 0 else float("nan"))
    worst = max(shares, key=shares.get)
    ok4 = bool(shares[worst] <= MAX_COMPONENT_SHARE)
    out["C4_component_share"] = {"shares": shares, "max_gene": worst,
                                 "max_share": shares[worst],
                                 "share_sum": float(sum(shares.values())),
                                 "limit": MAX_COMPONENT_SHARE, "pass": ok4,
                                 "formula": "cov(z_g, act) / (k · var(act))，k = 標的數"}
    log("C4 活性分數的變異來源：最大者 %s 佔 %.3f（上限 %.2f，七項加總 %.3f）→ %s"
        % (worst, shares[worst], MAX_COMPONENT_SHARE, sum(shares.values()),
           "過" if ok4 else "**不過（要寫明）**"))
    if not (0.98 <= sum(shares.values()) <= 1.02):
        raise SystemExit("[319] 變異佔比加總 %.4f 不等於 1 —— 公式有誤，不繼續"
                         % sum(shares.values()))

    # --- C3（決定性）：新分數有沒有在量 NRF2 活性 ---
    keap, nrf2hs, n_mut_rows = load_mutations()
    active = D.index.isin(keap | nrf2hs)
    _u1, p3, n_a, n_b = mannwhitney_u(D.loc[active, "nrf2_act"].values,
                                      D.loc[~active, "nrf2_act"].values)
    med_a = float(np.median(D.loc[active, "nrf2_act"])) if n_a else float("nan")
    med_b = float(np.median(D.loc[~active, "nrf2_act"])) if n_b else float("nan")
    ok3 = bool(np.isfinite(p3) and p3 < C3_ALPHA and med_a > med_b)
    # V7：同一批資料裡已知可偵測的效應
    r_known, n_known = pearson(D["NQO1"], D["GCLM"])
    out["C3_instrument_validated"] = {
        "n_keap1_lof": len(keap), "n_nfe2l2_hotspot": len(nrf2hs),
        "n_active_lines": int(n_a), "n_other_lines": int(n_b),
        "median_act_active": med_a, "median_act_other": med_b,
        "mannwhitney_one_sided_p": p3, "alpha": C3_ALPHA, "pass": ok3,
        "mutation_rows_read": int(n_mut_rows)}
    out["V7_known_detectable"] = {
        "statistic": "Pearson(NQO1, GCLM) 表現量，同一批細胞株",
        "r": r_known, "n": n_known,
        "detectable_r_at_alpha05": round(float(1.96 / np.sqrt(max(len(D) - 3, 1))), 4)}
    log("C3 儀器驗證：KEAP1 LoF %d 株、NFE2L2 Hotspot %d 株 → 活化組 %d 株 vs 其餘 %d 株"
        % (len(keap), len(nrf2hs), n_a, n_b))
    log("   NRF2 活性分數中位：活化組 %+.4f vs 其餘 %+.4f，單尾 p = %.3g → %s"
        % (med_a, med_b, p3, "過" if ok3 else "**不過**"))
    log("V7 已知可偵測效應：Pearson(NQO1, GCLM) = %+.3f（n=%d）；"
        "本 n 下 α=0.05 的可偵測 r 約 %.3f"
        % (r_known, n_known, out["V7_known_detectable"]["detectable_r_at_alpha05"]))
    if not ok3:
        out["verdict"] = {
            "call": "VOID_instrument_not_validated",
            "meaning": ("新分數沒有隨 KEAP1／NFE2L2 的突變狀態升高，"
                        "所以它不是在量 NRF2 活性 —— 依預先註冊，H1 不解讀")}
        log("*** 判定：VOID_instrument_not_validated —— H1 不解讀 ***")
        return write(1)

    # --- H1 ---
    r1, n1 = pearson(D["dom"], D["eff_MAFG"])
    out["H1"] = {"r": r1, "n": n1,
                 "statistic": "Pearson(dom, MAFG gene effect)",
                 "vs_step308_r": REF_308_R, "larger_than_308": bool(r1 > REF_308_R)}
    log("\nH1 dom vs MAFG gene effect：Pearson r = %+.4f（n=%d）；308 是 %+.4f"
        % (r1, n1, REF_308_R))

    # --- C2 經驗虛無：把 BACH1 換成 1000 個隨機基因 ---
    hdr = pd.read_csv(EXPR, nrows=0)
    pool = [c for c in hdr.columns[1:]
            if c.split(" (")[0] not in set(need) | set(EXCLUDED)]
    rng = np.random.default_rng(NULL_SEED)
    pick = list(rng.choice(len(pool), size=min(N_NULL, len(pool)), replace=False))
    cols = [pool[i] for i in pick]
    blocks = []
    for i in range(0, len(cols), 200):
        blocks.append(pd.read_csv(EXPR, usecols=[hdr.columns[0]] + cols[i:i + 200])
                      .set_index(hdr.columns[0]))
    R = pd.concat(blocks, axis=1).reindex(D.index)
    zact = z(D["nrf2_act"].values)
    eff = D["eff_MAFG"].values
    null_r = []
    for c in cols:
        v = R[c].values
        if not np.isfinite(v).sum() or np.nanstd(v) == 0:
            continue
        rr, nn = pearson(z(v) - zact, eff)
        if np.isfinite(rr):
            null_r.append(rr)
    null_r = np.asarray(null_r, float)
    sh = _m306.shape(null_r)
    pct = float((null_r < r1).mean())
    emp_p = float(2 * min(pct, 1 - pct))
    out["C2_empirical_null"] = {
        "n_null_genes": int(len(null_r)), "seed": NULL_SEED,
        "null_median": float(np.median(null_r)),
        "null_sd": sh["sd"], "null_max_gap": sh["max_gap"],
        "null_main_sd": sh["main_sd"], "null_gap_over_main_sd": sh["gap_over_main_sd"],
        "null_gap_crit_95": sh["gap_crit_95"],
        "suspected_multimodal": sh["suspected_multimodal"],
        "null_p95": float(np.quantile(null_r, 0.95)),
        "percentile_of_H1": pct, "empirical_p_two_sided": emp_p}
    log("C2 經驗虛無（%d 個隨機基因）：中位 %+.4f、sd %.4f、p95 %+.4f"
        % (len(null_r), np.median(null_r), sh["sd"], np.quantile(null_r, 0.95)))
    log("   形狀：間隔／主群 sd = %.2f，臨界 %.2f → %s"
        % (sh["gap_over_main_sd"], sh["gap_crit_95"],
           "疑似多峰，不以 sd 為尺" if sh["suspected_multimodal"] else "非多峰"))
    log("   H1 的百分位 %.3f、雙尾經驗 p = %.3f" % (pct, emp_p))

    # --- H2 次要：二元切分 ---
    _u2, p2, n2a, n2b = mannwhitney_u(-D.loc[active, "eff_MAFG"].values,
                                      -D.loc[~active, "eff_MAFG"].values)
    out["H2_binary"] = {
        "hypothesis": "NRF2 組成性活化的細胞株對 MAFG 依賴更深（gene effect 更負）",
        "median_eff_active": float(np.median(D.loc[active, "eff_MAFG"])),
        "median_eff_other": float(np.median(D.loc[~active, "eff_MAFG"])),
        "n_active": int(n2a), "n_other": int(n2b),
        "mannwhitney_one_sided_p": p2,
        "note": "事先聲明不設門檻，只報效應與 p"}
    log("H2 MAFG gene effect 中位：活化組 %+.4f vs 其餘 %+.4f，單尾 p = %.3g（描述性）"
        % (out["H2_binary"]["median_eff_active"],
           out["H2_binary"]["median_eff_other"], p2))

    # --- 事後描述性分解（**不改任何判定**，判定由上面的事先規則決定）---
    # 為什麼需要這一段：經驗虛無的中位數與 H1 幾乎相同，而虛無的每一次抽樣都
    # **共用同一個 NRF2 活性項**。所以要直接量「活性項單獨貢獻多少」，
    # 否則「r 從 0.028 升到 0.059」會被誤讀成換儀器有效。
    r_bach_only, _ = pearson(z(D["BACH1"].values), eff)
    r_act_only, _ = pearson(-zact, eff)
    out["posthoc_decomposition"] = {
        "label": "事後描述性，不改判定",
        "r_dom": r1,
        "r_bach1_term_alone": r_bach_only,
        "r_minus_nrf2_activity_term_alone": r_act_only,
        "null_median": float(np.median(null_r)),
        "bach1_own_contribution": float(r1 - np.median(null_r)),
        "reading": ("虛無的每一次抽樣都共用同一個 NRF2 活性項，"
                    "所以虛無中位數就是那一項單獨能給的相關性。"
                    "H1 與虛無中位數的差，才是 BACH1 本身的貢獻。")}
    log("\n事後分解（描述性，不改判定）：BACH1 項單獨 r = %+.4f、"
        "負的活性項單獨 r = %+.4f、合成 dom r = %+.4f、虛無中位 %+.4f"
        % (r_bach_only, r_act_only, r1, np.median(null_r)))
    log("   → H1 減虛無中位 = %+.4f，這才是 BACH1 本身的貢獻"
        % (r1 - float(np.median(null_r))))

    passed = bool(r1 > 0 and emp_p < 0.05)
    out["verdict"] = {
        "call": ("direction_risk_detected" if passed
                 else "direction_risk_still_not_detected"),
        "r": r1, "empirical_p": emp_p,
        "meaning": ("方向風險的相關性成立（細胞株層級，非因果）"
                    if passed else
                    "換對儀器之後仍未達經驗顯著；依預先註冊判**無檢定力、"
                    "風險維持開放**，且不再換第三個儀器。"
                    "**不得解讀為風險不存在。**")}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    log("提醒：結論要先寫 results/319_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
