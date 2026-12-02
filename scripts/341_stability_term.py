#!/usr/bin/env python
"""步驟 341：給耦合能這把尺補上「絕對穩定度」那一項，或證明補不上。

規則來自 `results/341_PREREGISTRATION.md`（算任何數字之前提交，commit 4088bcb）。
真值與表示法與步驟 307／309／338 **完全相同**（40 殘基 bZIP 視窗，
`Reinke 2013` via `Potapov 2015` S2，CC-BY）。**零 GPU。**

三張表全部單位 kcal/mol、方向統一為「正值 = 去穩定」：
  a–a′   `Vinson, Acharya & Taparowsky, BBA 1759:4-12 (2006)` Table 1（本機 `300` 的 AA）
  g↔e′   `Krylov et al.` via 同表（本機 `300` 的 GE）
  HP     `Pace & Scholtz, Biophys J 75:422-427 (1998)`（下方 HP，逐字取回）

**不照抄 bCIPA 的擬合係數**，三個理由寫在預先註冊第 2 節：
`Mason 2006 PNAS` 自己說「係數的量級差異來自三項所用的尺不同」、
`Williams 1987` 的螺旋傾向表取不到逐字數值、
`InsiliCoil 2025` 的係數與 Mason 的不同且同頁兩式相差 273.15。

用法：env/protdes/bin/python -I scripts/341_stability_term.py
"""
# preflight-env: env/protdes
import argparse
import importlib.util as _u
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

# --- Pace & Scholtz, Biophys J 75:422-427 (1998)，DOI 10.1016/s0006-3495(98)77529-0 ---
# 摘要逐字取回（摘要是文字不是圖）。單位 kcal/mol、Ala = 0、**數值越大越不利於螺旋**
# （= 正值為去穩定，與另兩張表同向）。原文定義域：
# 「solvent-exposed residues in the middle positions of alpha-helices」。
HP = {
    "A": 0.00, "L": 0.21, "R": 0.21, "M": 0.24, "K": 0.26, "Q": 0.39,
    "E": 0.40, "I": 0.41, "W": 0.49, "S": 0.50, "Y": 0.53, "F": 0.54,
    "V": 0.61, "H": 0.61, "N": 0.65, "T": 0.66, "C": 0.68, "D": 0.69,
    "G": 1.00,
}
HP_SOURCE = "Pace & Scholtz, Biophys J 75:422-427 (1998) abstract (19 residues, Ala = 0)"
HP_NO_VALUE = ["P"]          # 原文排除 Pro；含 Pro 的視窗由 G3 處理
HP_FLAGGED = {"Y": "取回文字為「0. 53」（中間有空格），記為 0.53，待與 PDF 核對"}
HP_DOMAIN_MISMATCH = ("這張尺是對「暴露在螺旋中段」的殘基量的，而拉鍊核心 a／d 位是"
                      "**埋藏**的 —— 預先註冊 V5 已把這一條列為已知錯配，"
                      "所以 HP 只對整個視窗取平均，不單獨用在核心位。")

MIN_HP_COVERAGE = 0.95       # G3
AUC_TOL = 0.001              # G1
NSHUF = 1000                 # G2
BOOT = 10000
NFOLD = 10                   # M3
SEED = 0

# 已知答案（來自已提交的 results/309_coupling_benchmark.json）
KNOWN = {"M0": 0.8074340527577938, "M1": 0.7695443645083933}
KNOWN_SRC = "results/309_coupling_benchmark.json G3_discrimination"

MODELS = ["M0", "M1", "M2", "M3"]        # G4：註冊順序，全部都要報

# 步驟 338 的設計空間（為了 Q2 重排，逐字沿用）
SMAF = ["MAFG", "MAFK", "MAFF"]
JUNF = ["JUN", "JUNB", "JUND"]
FOSF = ["FOS", "FOSL1", "FOSL2"]
AP1 = JUNF + FOSF
PARTNERS = ["NFE2L2", "BACH1"]
TARGETS338 = SMAF + AP1 + PARTNERS
SCAFFOLDS = ["NFE2L2", "MAFG"]
ALPHABET = ["I", "V", "L", "N", "K"]
WINNER_338 = ("NFE2L2", "NNVNLN")        # results/338_negative_design.json Q3_best.sum_all


def _load(name, path):
    sp = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = name
    sp.loader.exec_module(m)
    return m


M309 = _load("_m309", f"{BASE}/scripts/309_coupling_benchmark.py")
M307 = M309._m307
M300 = M309._m300
M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")


def log(*a):
    print("[341]", *a, flush=True)


# ---------------------------------------------------------------- 分數

def hp_window(seq):
    """回傳 (視窗平均 HP, 可查到值的比例, 查不到的殘基)。"""
    vals = [HP[c] for c in seq if c in HP]
    miss = sorted({c for c in seq if c not in HP})
    cov = len(vals) / len(seq) if seq else 0.0
    return (float(np.mean(vals)) if vals else float("nan")), cov, miss


def fast_auc(y, s):
    """秩次法 AUC（含 ties 的 0.5 計分），與 M307.auc 等價但 O(n log n)。"""
    y = np.asarray(y)
    s = np.asarray(s, float)
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    sv = s[order]
    ranks = np.empty(len(s), float)
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def terms_for_pair(s1, f1, s2, f2):
    """三項分開回傳：a–a′、g↔e′、HP（兩條鏈各一份的視窗平均相加）。"""
    aa, k = M309.score_pair(s1, f1, s2, f2, with_ge=False)
    tot_ge, _ = M309.score_pair(s1, f1, s2, f2, with_ge=True)
    ge = tot_ge - aa
    h1, c1, m1 = hp_window(s1)
    h2, c2, m2 = hp_window(s2)
    return {"aa": aa, "n_scorable_a": k, "ge_term": ge, "aa_ge": tot_ge,
            "hp": h1 + h2,
            "hp_cov": min(c1, c2), "hp_missing": sorted(set(m1) | set(m2)),
            "len1": len(s1), "len2": len(s2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outstem", default=f"{RES}/341_stability_term")
    ap.add_argument("--nshuf", type=int, default=NSHUF)
    ap.add_argument("--force-hp-cover", type=float, default=None,
                    help="僅供 scripts/341_gatetest.py 使用")
    ap.add_argument("--break-margin-symmetry", action="store_true",
                    help="僅供 scripts/341_gatetest.py 使用：把 binder 自己的 HP"
                         "只加到小 MAF 側（這正是會讓『平移是常數』變成假話的那種實作錯誤）")
    a_ = ap.parse_args()

    out = {
        "prereg": "results/341_PREREGISTRATION.md",
        "prereg_commit": "4088bcb",
        "zero_gpu": True,
        "representation": "兩邊都是 UniProt bZIP 標註的 C 端 40 殘基視窗（與 307／309／338 相同）",
        "truth_source": "Reinke 2013 via Potapov 2015 S2 Data (CC-BY)",
        "energy_sources": {
            "a_a_prime": "Vinson, Acharya & Taparowsky, BBA 1759:4-12 (2006) Table 1",
            "g_e_prime": "Krylov et al. via the same Table 1",
            "helix_propensity": HP_SOURCE,
        },
        "not_bCIPA": ("不照抄 bCIPA 的擬合係數：Mason 2006 自述係數量級取決於所用的尺，"
                      "Williams 1987 的表取不到逐字數值，InsiliCoil 2025 的係數與 Mason 不同"
                      "且同頁兩式相差 273.15。本步驟的分數**不得**稱為 bCIPA，也不預測 Tm。"),
        "hp_table": {"values": HP, "no_value_for": HP_NO_VALUE,
                     "flagged": HP_FLAGGED, "domain_mismatch": HP_DOMAIN_MISMATCH},
        "models": {
            "M0": "Σ a–a′（＝步驟 309 的 score_aa）",
            "M1": "M0 ＋ Σ g↔e′（＝步驟 309 的 score_aa_ge）",
            "M2": "M1 ＋ 兩條鏈各一份的視窗平均 HP 相加",
            "M3": "M2 三項各給一個權重，10 折交叉驗證，只報 held-out",
        },
    }

    def write(rc):
        json.dump(out, open(f"{a_.outstem}.json", "w"), indent=2, ensure_ascii=False)
        log("輸出：%s.json" % a_.outstem)
        return rc

    # ------------------------------------------------ 揭露：P1 不是盲預測
    out["prereg_defect_P1_not_blind"] = {
        "what": ("預先註冊的 P1 寫「M1 的 AUC 高於 M0，六成」，但 M1 **就是**步驟 309 的 "
                 "score_aa_ge，而它的 AUC 0.7695 早已在已提交的 "
                 "results/309_coupling_benchmark.json 裡。"),
        "consequence": "P1 不是盲預測，判定一律記 `不適用（註冊時答案已在 repo 內）`。",
        "repair": ("改成第二道已知答案檢查：M1 必須重現 0.7695（容差 ±0.001）。"
                   "註冊時沒想到這一點，是我的規格錯誤，記進誠實清單。"),
        "known_M1_auc": KNOWN["M1"], "source": KNOWN_SRC,
    }
    log("揭露：P1 不是盲預測（M1 的 AUC 0.7695 已在 309 的輸出裡）→ 改判「不適用」")

    # ------------------------------------------------ 真值與視窗
    truth = M307.load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win, fr = {}, {}
    for g in names:
        w, _why = M307.zipper_window(g)
        if w:
            win[g] = w
            fr[g] = M309.best_frame(w)[0]
    # 步驟 338 的標的不一定出現在真值配對裡（MAFK／JUND／FOSL2 就沒有）。
    # **另存一份**，不混進 win，否則真值的可計分對數會變、G1 就重現不了。
    win338, fr338 = dict(win), dict(fr)
    for g in TARGETS338:
        if g in win338:
            continue
        w, _why = M307.zipper_window(g)
        if w:
            win338[g] = w
            fr338[g] = M309.best_frame(w)[0]
    log("真值 %d 對；可取到視窗的蛋白 %d 個（Q2 用 %d 個）"
        % (len(truth), len(win), len(win338)))

    rows = []
    for r in truth:
        p1, p2 = r["p1"], r["p2"]
        if p1 not in win or p2 not in win:
            continue
        t = terms_for_pair(win[p1], fr[p1], win[p2], fr[p2])
        t.update({"p1": p1, "p2": p2, "name": "%s__%s" % (p1, p2),
                  "kd": r["kd"], "binder": int(r["kd"] < M309.KD_CUT)})
        rows.append(t)
    df = pd.DataFrame(rows)
    sc = df[df.n_scorable_a > 0].copy()
    out["coverage"] = {"n_pairs_truth": int(len(truth)),
                       "n_pairs_with_windows": int(len(df)),
                       "n_scorable": int(len(sc)),
                       "n_binders": int(sc["binder"].sum()),
                       "n_nonbinders": int((1 - sc["binder"]).sum()),
                       "window_lengths": sorted({int(x) for x in sc["len1"]}
                                                | {int(x) for x in sc["len2"]})}
    log("可計分 %d 對（會結合 %d、不結合 %d）"
        % (len(sc), sc["binder"].sum(), (1 - sc["binder"]).sum()))

    # ------------------------------------------------ G3：HP 覆蓋
    cov = sc["hp_cov"].values.astype(float)
    if a_.force_hp_cover is not None:
        cov = np.full(len(sc), float(a_.force_hp_cover))
        sc["hp_cov"] = cov
    ok = cov >= MIN_HP_COVERAGE
    miss_counts = {}
    for ms in sc["hp_missing"]:
        for c in ms:
            miss_counts[c] = miss_counts.get(c, 0) + 1
    out["G3_hp_coverage"] = {
        "min_required": MIN_HP_COVERAGE,
        "n_pairs_ok": int(ok.sum()), "n_pairs_excluded": int((~ok).sum()),
        "min_coverage_seen": float(np.min(cov)) if len(cov) else float("nan"),
        "median_coverage": float(np.median(cov)) if len(cov) else float("nan"),
        "residues_without_hp_value_seen": miss_counts,
        "pass": bool(ok.any()),
    }
    log("G3 HP 覆蓋：%d/%d 對達標（最低 %.3f）；查不到值的殘基 %s → %s"
        % (ok.sum(), len(sc), out["G3_hp_coverage"]["min_coverage_seen"],
           miss_counts or "無", "過" if out["G3_hp_coverage"]["pass"] else "**不過**"))
    if not out["G3_hp_coverage"]["pass"]:
        out["verdict"] = {"call": "VOID_hp_coverage_too_low",
                          "reason": "沒有任何一對的視窗 HP 覆蓋達 0.95，M2／M3 無法計算"}
        log("*** 判定：VOID_hp_coverage_too_low ***")
        return write(1)

    # ------------------------------------------------ 四個模型的分數
    # 分數越負越可能結合 → 排序用 −分數
    # **不四捨五入**：M0 的分數在 602 對裡有 398 對與別人同分（捨到 10 位後變 452 對，
    # 多出來的 54 對是捨入造出來的），任何捨入都會造出 309 沒有的同分，
    # 已知答案就重現不了（實測：捨到 10 位會讓 M0 的 AUC 從 0.807434 掉到 0.806935）。
    # M1 直接取 score_pair(with_ge=True) 的總和，不用 aa + (總和 − aa) 繞一圈，
    # 這樣與步驟 309 的 score_aa_ge 逐位元相同。
    y = sc["binder"].values.astype(int)
    s_m0 = sc["aa"].values.astype(float)
    s_m1 = sc["aa_ge"].values.astype(float)
    s_m2 = s_m1 + sc["hp"].values.astype(float)
    out["no_rounding_why"] = (
        "分數不捨入：M0 有 398 對同分，捨到 10 位會變成 452 對 —— "
        "捨入造出 309 沒有的同分，已知答案就重現不了。數字見 rounding_counterexample。")
    # 把「捨入會壞掉」當成一個量測，而不是一句話：實際算一次捨到 10 位的 M0。
    _r10 = np.round(s_m0, 10)
    out["rounding_counterexample"] = {
        "m0_auc_unrounded": float(M307.auc(y, -s_m0)),
        "m0_auc_rounded_10dp": float(M307.auc(y, -_r10)),
        "n_tied_pairs_unrounded": int(len(s_m0) - len(np.unique(s_m0))),
        "n_tied_pairs_rounded_10dp": int(len(_r10) - len(np.unique(_r10))),
        "why": "捨入造出 309 沒有的同分，所以已知答案重現不了 —— 故本步驟不捨入。"}
    # M2／M3 只用 HP 覆蓋達標的子集
    sub = ok

    # fast_auc 與 M307.auc 的等價性自檢（不是守門，是程式自檢）
    chk = [(fast_auc(y, -s_m0), M307.auc(y, -s_m0)),
           (fast_auc(y, -s_m1), M307.auc(y, -s_m1))]
    out["auc_implementation_crosscheck"] = {
        "max_abs_diff": float(max(abs(a - b) for a, b in chk)),
        "note": "秩次法與 307 的 Mann-Whitney 實作比對；兩者相同才用快版做重抽樣"}
    if out["auc_implementation_crosscheck"]["max_abs_diff"] > 1e-12:
        out["verdict"] = {"call": "VOID_auc_implementations_disagree"}
        log("*** 判定：VOID_auc_implementations_disagree ***")
        return write(1)

    # M3：三項加權，10 折交叉驗證，只報 held-out
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler

    X = np.column_stack([sc["aa"].values, sc["ge_term"].values,
                         sc["hp"].values]).astype(float)

    def cv_scores(Xf, yf, seed=SEED):
        """回傳 held-out 決策分數（越大越像會結合）。"""
        oof = np.full(len(yf), np.nan)
        skf = StratifiedKFold(n_splits=NFOLD, shuffle=True, random_state=seed)
        for tr, te in skf.split(Xf, yf):
            scaler = StandardScaler().fit(Xf[tr])
            clf = LogisticRegression(max_iter=2000)
            clf.fit(scaler.transform(Xf[tr]), yf[tr])
            oof[te] = clf.decision_function(scaler.transform(Xf[te]))
        return oof

    s_m3_oof = np.full(len(y), np.nan)
    s_m3_oof[sub] = cv_scores(X[sub], y[sub])

    scores = {"M0": (-s_m0, np.ones(len(y), bool)),
              "M1": (-s_m1, np.ones(len(y), bool)),
              "M2": (-s_m2, sub),
              "M3": (s_m3_oof, sub)}

    res = {}
    for m in MODELS:
        v, mask = scores[m]
        au = M307.auc(y[mask], v[mask])
        lo, hi, nb = M307.auc_ci(y[mask], v[mask], b=BOOT, seed=SEED)
        res[m] = {"auc": au, "ci95": [lo, hi], "boot_used": nb,
                  "n_pairs": int(mask.sum()),
                  "discriminates": bool(np.isfinite(lo) and lo > 0.5)}
        log("%s：AUC = %.4f，95%% 區間 [%.4f, %.4f]（n=%d）→ %s"
            % (m, au, lo, hi, mask.sum(),
               "有區辨力" if res[m]["discriminates"] else "**沒有證據**"))
    out["G4_all_models_reported"] = {
        "registered_order": MODELS,
        "all_present": bool(all(m in res for m in MODELS)),
        "note": "預先註冊 G4：四個模型全部報出，不得事後只報最好的"}
    out["model_auc"] = res

    # M3 的係數（只為解讀，標明是全資料配適）
    scaler = StandardScaler().fit(X[sub])
    clf = LogisticRegression(max_iter=2000).fit(scaler.transform(X[sub]), y[sub])
    out["M3_coefficients_full_fit"] = {
        "features": ["aa", "ge", "hp"],
        "standardised_coef": [float(c) for c in clf.coef_[0]],
        "intercept": float(clf.intercept_[0]),
        "feature_sd": [float(s) for s in scaler.scale_],
        "caveat": ("這組係數是在全部資料上配適的，**不可**與 held-out AUC 並列當成效能；"
                   "只用來看三項各佔多少權重。正號 = 該項越大越像會結合。")}
    log("M3 標準化係數（aa, ge, hp）= %s"
        % ["%+.3f" % c for c in clf.coef_[0]])

    # ------------------------------------------------ G1：已知答案
    g1 = {}
    for m in ("M0", "M1"):
        d = abs(res[m]["auc"] - KNOWN[m])
        g1[m] = {"observed": res[m]["auc"], "known": KNOWN[m],
                 "abs_diff": float(d), "tol": AUC_TOL, "pass": bool(d <= AUC_TOL)}
        log("G1 %s：觀測 %.6f vs 已知 %.6f（差 %.2e）→ %s"
            % (m, res[m]["auc"], KNOWN[m], d, "過" if g1[m]["pass"] else "**不過**"))
    g1["source"] = KNOWN_SRC
    g1["pass"] = bool(g1["M0"]["pass"] and g1["M1"]["pass"])
    out["G1_known_answer"] = g1
    if not g1["pass"]:
        out["verdict"] = {"call": "VOID_baseline_not_reproduced",
                          "reason": "M0／M1 沒有重現步驟 309 的 AUC，表示表示法或真值接錯了"}
        log("*** 判定：VOID_baseline_not_reproduced ***")
        return write(1)

    # ------------------------------------------------ G2：打亂標籤的虛無
    rng = np.random.default_rng(SEED)
    null = {m: [] for m in MODELS}
    for _ in range(a_.nshuf):
        yp = rng.permutation(y)
        for m in ("M0", "M1", "M2"):
            v, mask = scores[m]
            null[m].append(fast_auc(yp[mask], v[mask]))
        o = np.full(len(y), np.nan)
        o[sub] = cv_scores(X[sub], yp[sub])
        null["M3"].append(fast_auc(yp[sub], o[sub]))
    g2 = {}
    for m in MODELS:
        v = np.asarray([x for x in null[m] if np.isfinite(x)], float)
        lo, hi = float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))
        shp = M306.shape(v)
        g2[m] = {"n": int(len(v)), "mean": float(v.mean()),
                 "sd": float(v.std(ddof=1)), "ci95": [lo, hi],
                 "contains_half": bool(lo <= 0.5 <= hi),
                 "shape_verdict": shp["shape_verdict"],
                 "shape_verdict_why": shp["shape_verdict_why"],
                 "max_gap": shp["max_gap"], "main_sd": shp["main_sd"],
                 "gap_crit_95": shp["gap_crit_95"],
                 "sd_nonzero": bool(v.std(ddof=1) > 1e-9)}
        log("G2 %s 虛無：平均 %.4f、sd %.4f、區間 [%.4f, %.4f] 含 0.5 %s｜形狀 %s"
            % (m, v.mean(), v.std(ddof=1), lo, hi,
               "✓" if g2[m]["contains_half"] else "✗", g2[m]["shape_verdict"]))
    g2["nshuf"] = int(a_.nshuf)
    g2["pass"] = bool(all(g2[m]["contains_half"] and g2[m]["sd_nonzero"]
                          for m in MODELS))
    out["G2_null"] = g2
    if not g2["pass"]:
        out["verdict"] = {"call": "VOID_null_not_centred",
                          "reason": "打亂標籤後的 AUC 區間沒有含 0.5（或虛無退化），AUC 的算法有偏"}
        log("*** 判定：VOID_null_not_centred ***")
        return write(1)

    # ------------------------------------------------ V7：ΔAUC 相對 M0
    rng = np.random.default_rng(SEED)
    idx_all = np.arange(len(y))
    delta = {m: [] for m in ("M1", "M2", "M3")}
    for _ in range(BOOT):
        i = rng.integers(0, len(idx_all), len(idx_all))
        yi = y[i]
        if len(set(yi.tolist())) < 2:
            continue
        base = fast_auc(yi, -s_m0[i])
        for m in ("M1", "M2", "M3"):
            v, mask = scores[m]
            keep = mask[i]
            if keep.sum() < 20 or len(set(yi[keep].tolist())) < 2:
                delta[m].append(np.nan)
                continue
            delta[m].append(fast_auc(yi[keep], v[i][keep]) - base)
    v7 = {}
    for m in ("M1", "M2", "M3"):
        v = np.asarray([x for x in delta[m] if np.isfinite(x)], float)
        lo, hi = float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))
        point = res[m]["auc"] - res["M0"]["auc"]
        v7[m] = {"delta_auc_point": float(point), "ci95": [lo, hi],
                 "n_boot": int(len(v)),
                 "verdict": ("沒有改善（區間含 0）" if lo <= 0 <= hi
                             else ("改善" if lo > 0 else "變差"))}
        log("V7 %s − M0：%+.4f，95%% 區間 [%+.4f, %+.4f] → %s"
            % (m, point, lo, hi, v7[m]["verdict"]))
    out["V7_delta_auc_vs_M0"] = v7
    out["V7_rule"] = "預先註冊 V7：區間含 0 一律判「沒有改善」，不得因點估計較高就說有改善"

    # ------------------------------------------------ V6：逐項貢獻
    out["V6_term_contributions"] = {
        "mean_abs_aa": float(np.mean(np.abs(sc["aa"].values))),
        "mean_abs_ge": float(np.mean(np.abs(sc["ge_term"].values))),
        "mean_abs_hp": float(np.mean(np.abs(sc["hp"].values))),
        "sd_aa": float(np.std(sc["aa"].values, ddof=1)),
        "sd_ge": float(np.std(sc["ge_term"].values, ddof=1)),
        "sd_hp": float(np.std(sc["hp"].values, ddof=1)),
        "reading": ("HP 項是『視窗平均』而 a–a′ 是『6 個位置相加』 —— 兩者量級本來就差一個"
                    "數量級以上。這是註冊時定下的選擇，後果寫在 registered_spec_weakness。")}
    out["registered_spec_weakness_hp_is_a_mean"] = {
        "what": ("註冊把 HP 定成視窗平均（除以 40），而 a–a′ 是 6 個位置的和。"
                 "所以不加權相加時 HP 幾乎不可能改變排序。"),
        "why_it_was_registered_that_way": ("bCIPA 也是用平均，但它乘一個很大的係數（Mason 189.8）。"
                                           "我拿掉係數卻留下平均，等於把 HP 縮小了約 40/2 倍。"),
        "how_it_is_handled": "M3 的配適權重就是在問這個；另有一個事後診斷（下方）用視窗總和。",
        "recorded_as": "規格錯誤，記進誠實清單",
    }

    # ------------------------------------------------ Q2：重排步驟 338 的設計
    q2 = {"what": "把 g↔e′ 與 HP 加進去之後，步驟 338 的 4-Asn 冠軍還是冠軍嗎",
          "winner_338": {"scaffold": WINNER_338[0], "a_layer": WINNER_338[1]}}
    miss338 = [t for t in TARGETS338 if t not in win338]
    if miss338:
        q2["status"] = "跳過：取不到視窗的標的 %s" % miss338
    else:
        tgt_a = {t: [win338[t][i] for i in M309.positions(win338[t], fr338[t], "a")]
                 for t in TARGETS338}
        rows338 = []
        for sc_name in SCAFFOLDS:
            seq0, f0 = win338[sc_name], fr338[sc_name]
            apos = M309.positions(seq0, f0, "a")
            npair = {t: min(len(apos), len(tgt_a[t])) for t in TARGETS338}
            tab = {(i, x, t): (M309.ddg(x, tgt_a[t][i]) if i < npair[t] else None)
                   for i in range(len(apos)) for x in ALPHABET for t in TARGETS338}
            # 設計不動 g／e 位，也不動視窗以外 —— 但 HP 會因 a 位換殘基而變
            ge_const = {t: (M309.score_pair(seq0, f0, win338[t], fr338[t], with_ge=True)[0]
                            - M309.score_pair(seq0, f0, win338[t], fr338[t],
                                              with_ge=False)[0])
                        for t in TARGETS338}
            hp_tgt = {t: hp_window(win338[t])[0] for t in TARGETS338}
            for combo in itertools.product(ALPHABET, repeat=len(apos)):
                seq = list(seq0)
                for i, x in zip(apos, combo):
                    seq[i] = x
                seq = "".join(seq)
                hp_self = hp_window(seq)[0]
                val0, val1, val2 = {}, {}, {}
                for t in TARGETS338:
                    tot = 0.0
                    for i, x in enumerate(combo):
                        v = tab[(i, x, t)]
                        if v is not None:
                            tot += v
                    val0[t] = tot
                    val1[t] = tot + ge_const[t]
                    val2[t] = val1[t] + hp_tgt[t] + (
                        hp_self if not (a_.break_margin_symmetry
                                        and t in AP1) else 0.0)
                rec = {"scaffold": sc_name, "a_layer": "".join(combo),
                       "n_asn": combo.count("N"), "hp_self": hp_self}
                for tag, val in (("M0", val0), ("M1", val1), ("M2", val2)):
                    sm = float(np.mean([val[t] for t in SMAF]))
                    apv = float(np.mean([val[t] for t in AP1]))
                    rec[f"{tag}_sMAF"] = sm
                    rec[f"{tag}_margin"] = apv - sm
                rows338.append(rec)
        des = pd.DataFrame(rows338)
        expected = len(SCAFFOLDS) * len(ALPHABET) ** 6
        q2["n_designs"] = int(len(des))
        q2["complete"] = bool(len(des) == expected)
        # 代數事實：binder 自己的 HP 在邊際裡抵銷，標的的 HP 與 g↔e′ 都與設計無關
        shift = {}
        for sc_name in SCAFFOLDS:
            d = des[des.scaffold == sc_name]
            for tag in ("M1", "M2"):
                dd = (d[f"{tag}_margin"] - d["M0_margin"]).values
                shift[f"{sc_name}:{tag}-M0"] = {
                    "mean": float(dd.mean()),
                    "max_abs_deviation_from_constant": float(np.max(np.abs(dd - dd.mean()))),
                }
        q2["margin_shift_is_constant_within_scaffold"] = shift
        q2["algebraic_reason"] = (
            "邊際 = 平均(AP-1) − 平均(小 MAF)。binder 自己的 HP 對每個標的都一樣，"
            "**在相減時完全抵銷**；標的的 HP 與 g↔e′ 只跟標的和骨架有關，"
            "跟被設計的 6 個 a 位無關。所以新增兩項對**同一個骨架**內的每一條設計"
            "都加同一個常數 → 同骨架內的排序**完全不動**。"
            "兩個骨架拿到的常數不同，所以唯一會變的是『整個骨架相對另一個骨架』的位置，"
            "不是骨架內哪一條設計比較好。")
        rk = {}
        top = int(np.ceil(0.01 * len(des)))
        for tag in ("M0", "M1", "M2"):
            des[f"{tag}_rank"] = des[f"{tag}_margin"].rank(ascending=False,
                                                           method="min")
            w = des[(des.scaffold == WINNER_338[0]) & (des.a_layer == WINNER_338[1])]
            per_sc = {}
            for sc_name in SCAFFOLDS:
                d = des[des.scaffold == sc_name]
                per_sc[sc_name] = {
                    "best_a_layer": str(d.loc[d[f"{tag}_margin"].idxmax(), "a_layer"]),
                    "best_margin": float(d[f"{tag}_margin"].max()),
                    "best_n_asn": int(d.loc[d[f"{tag}_margin"].idxmax(), "n_asn"])}
            rk[tag] = {"winner_rank_global": int(w[f"{tag}_rank"].iloc[0]),
                       "winner_margin": float(w[f"{tag}_margin"].iloc[0]),
                       "top1pct_cutoff_rank": top,
                       "best_per_scaffold": per_sc}
        q2["ranking"] = rk
        # 同骨架內的 Spearman。**原始值不是恰好 1**（實測 0.9999996）：
        # 平移雖然是常數（偏離 ~5e-15），但同分的設計很多，浮點殘渣會把本來
        # 相同的邊際變成有大小之分，於是同分組內的順序被任意打破。
        # 所以另報一個「捨到 9 位之後」的版本 —— 9 位遠低於能量表的 0.1 kcal/mol
        # 解析度，捨入不會抹掉任何真實差異，只會把假的差異收回同分。
        TIE_ROUND = 9
        sp_raw, sp_round, n_tied = {}, {}, {}
        for sc_name in SCAFFOLDS:
            d = des[des.scaffold == sc_name]
            m0, m2 = d.M0_margin.values, d.M2_margin.values
            sp_raw[sc_name] = float(M307.spearman(m0, m2))
            sp_round[sc_name] = float(M307.spearman(np.round(m0, TIE_ROUND),
                                                    np.round(m2, TIE_ROUND)))
            n_tied[sc_name] = int(len(m0) - len(np.unique(np.round(m0, TIE_ROUND))))
        q2["spearman_within_scaffold_M0_vs_M2"] = sp_raw
        q2["spearman_within_scaffold_M0_vs_M2_rounded"] = sp_round
        q2["tie_round_decimals"] = TIE_ROUND
        q2["n_designs_sharing_a_tied_margin"] = n_tied
        q2["why_raw_spearman_is_not_exactly_one"] = (
            "同骨架內有 %s 條設計的 M0 邊際與別人完全同分。平移常數的浮點殘渣"
            "（~5e-15）把這些同分打破成有序，所以原始 Spearman 差 1 大約 4e-7。"
            "捨到 %d 位之後是 %s —— 那才是代數上該有的答案。"
            % (n_tied, TIE_ROUND, ["%.12f" % v for v in sp_round.values()]))
        q2["spearman_global_M0_vs_M2"] = float(M307.spearman(des.M0_margin.values,
                                                             des.M2_margin.values))
        s0 = set(des.nsmallest(top, "M0_rank").index)
        s2 = set(des.nsmallest(top, "M2_rank").index)
        q2["top1pct_overlap"] = len(s0 & s2) / top
        q2["winner_still_in_top1pct_under_M2"] = bool(
            rk["M2"]["winner_rank_global"] <= top)
        q2["reading"] = (
            "註冊的目標函數（邊際）在**同一個骨架內看不到**新增的兩項，"
            "所以「加上穩定度項會把 4-Asn 冠軍擠掉」在這個目標函數下不可能成立 ——"
            "這不是實證結果，是代數結果。冠軍的全域排名會動（第 1 → 第 %d），"
            "但那是另一個骨架整批被平移上去，不是它自己被穩定度扣分。"
            "要讓穩定度咬得住，必須把**絕對**分數放進目標函數，見下方事後診斷。"
            % rk["M2"]["winner_rank_global"])
        log("Q2：%d 條設計；同骨架內邊際只被平移常數（最大偏離 %.2e，收同分後 Spearman %s）；"
            "冠軍全域排名 M0 第 %d → M2 第 %d（前 1%% 門檻 第 %d）"
            % (len(des), max(v["max_abs_deviation_from_constant"]
                             for v in shift.values()),
               ["%.9f" % v for v in
                q2["spearman_within_scaffold_M0_vs_M2_rounded"].values()],
               rk["M0"]["winner_rank_global"], rk["M2"]["winner_rank_global"], top))

        # 事後診斷（看到結果之後才加，明標）
        post = {"added_after_seeing_result": True,
                "why": ("邊際抵銷掉 HP，所以換一個會受穩定度影響的量：**on-target 絕對分數** "
                        "（小 MAF 側的 M2 分數，越負越穩定）。這**不是**註冊的判準。")}
        for tag in ("M0", "M2"):
            r = des[f"{tag}_sMAF"].rank(ascending=True, method="min")
            des[f"{tag}_ontarget_rank"] = r
            w = des[(des.scaffold == WINNER_338[0]) & (des.a_layer == WINNER_338[1])]
            post[f"{tag}_on_target"] = {
                "winner_rank": int(w[f"{tag}_ontarget_rank"].iloc[0]),
                "winner_score": float(w[f"{tag}_sMAF"].iloc[0]),
                "best_a_layer": str(des.loc[des[f"{tag}_sMAF"].idxmin(), "a_layer"]),
                "best_score": float(des[f"{tag}_sMAF"].min()),
                "best_n_asn": int(des.loc[des[f"{tag}_sMAF"].idxmin(), "n_asn"])}
        # HP 若用「視窗總和」而不是平均（註冊是平均；這裡只作診斷）
        nres = len(win338[WINNER_338[0]])
        des["hp_self_sum"] = des.hp_self * nres
        wrow = des[(des.scaffold == WINNER_338[0]) & (des.a_layer == WINNER_338[1])]
        sc0 = des[(des.scaffold == WINNER_338[0])
                  & (des.a_layer == "".join(
                      [win338[WINNER_338[0]][i] for i in
                       M309.positions(win338[WINNER_338[0]], fr338[WINNER_338[0]], "a")]))]
        post["hp_as_window_sum"] = {
            "n_residues": int(nres),
            "winner_hp_sum": float(wrow.hp_self_sum.iloc[0]),
            "scaffold_native_a_layer_hp_sum": (float(sc0.hp_self_sum.iloc[0])
                                               if len(sc0) else None),
            "difference": (float(wrow.hp_self_sum.iloc[0] - sc0.hp_self_sum.iloc[0])
                           if len(sc0) else None),
            "reading": ("把 4 個 Asn 放進核心，整個視窗的 HP 總和上升這麼多 kcal/mol"
                        "（正值 = 去穩定）。拿它跟邊際 +12.59 並排看，就知道這把尺為什麼"
                        "不會自己擋下 4-Asn：量級差太多，而且邊際根本看不到它。")}
        q2["post_hoc_on_target_and_hp_sum"] = post
        # 31,250 列 × 多欄約 5.4 MB，依 repo 慣例大檔壓縮（見 results/52_*.csv.gz）
        des.to_csv(f"{a_.outstem}_designs.csv.gz", index=False,
                   compression={"method": "gzip", "mtime": 0})
        q2["designs_csv"] = "results/341_stability_term_designs.csv.gz"
    out["Q2_rerank_338"] = q2

    # ------------------------------------------------ Q3：絕對自由能
    out["Q3_absolute_free_energy"] = {
        "can_we": False,
        "why": [
            "三張表全部是**相對**量：a–a′／g↔e′ 相對 A↔A，HP 相對 Ala。相對量相加還是相對量。",
            "Tm 不等於 ΔG。要從 Tm 換到 ΔG 需要 ΔH 與濃度依賴性，我們兩個都沒有。",
            "本專案沒有自己量到的任何熱力學資料可以錨定絕對值。",
            "表格的 host 構築（A-RR34／B-EE34）不是我們的序列，截距不可移植。",
        ],
        "what_we_can_say": "只能說『在這把尺上誰比誰更可能結合』（AUC），不能說 Kd 或 ΔG。",
    }

    # ------------------------------------------------ 預測判定
    preds = []

    def pred(pid, text, conf, hit, observed, note=None):
        r = {"id": pid, "text": text, "conf": conf, "hit": hit,
             "observed": observed}
        if note:
            r["note"] = note
        preds.append(r)

    pred("P1", "M1 的 AUC 高於 M0", 0.60, None,
         {"M1": res["M1"]["auc"], "M0": res["M0"]["auc"]},
         "不適用：註冊時這個數字已在已提交的 309 輸出裡，不是盲預測（見 prereg_defect_P1_not_blind）")
    pred("P2", "M2 的 AUC 高於 M1", 0.50,
         bool(res["M2"]["auc"] > res["M1"]["auc"]),
         {"M2": res["M2"]["auc"], "M1": res["M1"]["auc"],
          "delta_vs_M0_verdict": v7["M2"]["verdict"]})
    if "ranking" in q2:
        top = q2["ranking"]["M2"]["top1pct_cutoff_rank"]
        pred("P3", "加上 HP 之後，338 的 4-Asn 冠軍掉出前 1%", 0.85,
             bool(q2["ranking"]["M2"]["winner_rank_global"] > top),
             {"winner_rank_M2": q2["ranking"]["M2"]["winner_rank_global"],
              "top1pct_cutoff_rank": top},
             "不中。同骨架內**代數上不可能中**（HP 在邊際相減時抵銷）；"
             "全域排名確實從第 1 掉到第 21，但那是另一個骨架整批被平移上去，"
             "不是穩定度扣了這條設計的分。")
        bn = q2["post_hoc_on_target_and_hp_sum"]["M2_on_target"]["best_n_asn"]
        pred("P4", "重排後的冠軍 Asn 數 ≤ 2", 0.70, None,
             {"margin_objective_winner_n_asn": WINNER_338[1].count("N"),
              "post_hoc_on_target_winner_n_asn": bn},
             "不適用：註冊沒寫清楚「重排」用哪個目標函數，而邊際目標函數下排序不變")
    pred("P5", "給不出絕對二聚化自由能", 0.95, True,
         out["Q3_absolute_free_energy"]["why"])
    pred("P6", "M3 的 held-out AUC 不超過 0.90", 0.70,
         bool(res["M3"]["auc"] <= 0.90), {"M3_auc": res["M3"]["auc"]})
    out["predictions"] = {
        "rows": preds,
        "n_hit": sum(1 for p in preds if p["hit"] is True),
        "n_miss": sum(1 for p in preds if p["hit"] is False),
        "n_not_applicable": sum(1 for p in preds if p["hit"] is None)}
    for p in preds:
        log("預測 %s（信心 %.2f）→ %s" % (p["id"], p["conf"],
                                      {True: "中", False: "不中",
                                       None: "不適用"}[p["hit"]]))

    # ------------------------------------------------ 判定
    improved = [m for m in ("M1", "M2", "M3") if v7[m]["verdict"] == "改善"]
    worse = [m for m in ("M1", "M2", "M3") if v7[m]["verdict"] == "變差"]
    if improved:
        call = "stability_term_improves_discrimination"
        reason = ("加項之後對實測資料的區辨力有改善（%s），ΔAUC 的 95%% 區間不含 0。"
                  % "、".join(improved))
    else:
        call = "stability_term_does_not_improve_discrimination"
        reason = ("四個模型裡沒有一個的 ΔAUC 區間離開 0 的正側（變差：%s），"
                  "所以在這個表示法下補上 g↔e′ 與螺旋傾向**沒有**讓尺變好。"
                  % ("、".join(worse) if worse else "無"))
    out["verdict"] = {
        "call": call, "reason": reason,
        "best_auc": {m: res[m]["auc"] for m in MODELS},
        "cannot_claim": [
            "不可以稱本步驟的分數為 bCIPA，也不可以說它預測 Tm。",
            "不可以把 AUC 當成 Kd 或 ΔG 的預測值 —— AUC 是「有無」的區辨力。",
            "不可以說任何設計「會摺疊」：本步驟只加了一個螺旋傾向項，那不是摺疊計算。",
            "不可以給出絕對二聚化自由能（理由見 Q3_absolute_free_energy）。",
            "不可以把本步驟的分數用在既有 17 條 90 殘基候選上 —— 它們是反平行的"
            "（步驟 316），而這類評分只對平行二聚體有效。",
            "不可以把 Pace & Scholtz 的尺當成對埋藏的核心殘基有效（見 hp_table.domain_mismatch）。",
            "不可以用本步驟復活任何既有候選的規格判定。",
            "不可以把 Q2 的「排序不變」讀成「4 個 Asn 沒問題」——"
            "那是目標函數看不到穩定度，不是穩定度沒問題。",
        ]}
    log("\n*** 判定：%s ***" % call)
    log(reason)
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
