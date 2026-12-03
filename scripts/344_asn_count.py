#!/usr/bin/env python
"""步驟 344：核心 Asn 的「個數」，在實測結合資料上帶不帶有耦合表之外的資訊。

規則來自 `results/344_PREREGISTRATION.md`（算任何數字之前提交，commit `489e75b`）。
真值與表示法與步驟 307／309／338／341／343 **完全相同**。**零 GPU。**

為什麼問這個
------------
D-030 的選項 B 執行完畢：找不到可用的公開實測穩定度資料集
（bCIPA 的 Jun–Fos 肽庫取不到機器可讀的表；Tsuboyama 2023 量的是單體結構域、
沒有七肽定框，拿它校準捲曲螺旋核心尺就是重犯步驟 343 的表示法錯配）。
穩定度那一側沒有實測真值，**但結合那一側有**。

一個規格事實決定了主要假說
--------------------------
a–a′ 耦合表只收 I／V／L／N／K，而它說（正值 = 去穩定）：
`N`–`N` **−0.5**（可接受）、`N`–`L` **+2.7**、`V`–`N` **+3.1**（重罰）。
**一個核心 Asn 要不要付代價，取決於對面是什麼** —— 而「個數」把那件事丟掉。
M0（Σ a–a′）已經逐位看到 a 層，**但看不到 d 層**（`score_pair` 只走 a 位）。
所以本步驟把核心 Asn 拆成 a 層與 d 層。

符號慣例（與步驟 341 相同，不是事後選的）
--------------------------------------
耦合能正值 = 去穩定，所以**愈低愈該結合**：AUC 一律餵負號（`auc(y, -score)`）。
計數同理：註冊寫明方向是「多 = 不結合」，所以主方向是 `auc(y, -count)`。
另一個方向是 `1 − AUC`，是恆等式不是選擇，兩個都報。

用法：env/protdes/bin/python -I scripts/344_asn_count.py
"""
# preflight-env: env/protdes
import argparse
import csv as _csv
import importlib.util as _u
import json
import os

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
GEOM = f"{RES}/342_cofold_geometry.json"

KNOWN_M0_AUC = 0.8074340527577938      # results/309_coupling_benchmark.json
KNOWN_TOL = 0.001                      # G1
MIN_PAIRS = 500                        # G3
MIN_PER_CLASS = 50                     # G3
MAX_COLLINEAR = 0.9                    # G4
BOOT = 10000
NFOLD = 10
SEED = 0
V7_FRACTION = 0.10
V7_KNOWN = KNOWN_M0_AUC - 0.50         # 0.3074


def _load(name, path):
    sp = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = name
    sp.loader.exec_module(m)
    return m


M309 = _load("_m309", f"{BASE}/scripts/309_coupling_benchmark.py")
M307 = M309._m307
M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")


def log(*a):
    print("[344]", *a, flush=True)


def counts(w, fr):
    """逐鏈：a 層／d 層／核心／非核心的 Asn 個數。"""
    a = list(M309.positions(w, fr, "a"))
    d = list(M309.positions(w, fr, "d"))
    core = set(a) | set(d)
    return {"a_asn": sum(1 for i in a if w[i] == "N"),
            "d_asn": sum(1 for i in d if w[i] == "N"),
            "nc_asn": sum(1 for i in range(len(w)) if i not in core and w[i] == "N"),
            "n_a": len(a), "n_d": len(d), "n_noncore": len(w) - len(core)}


def auc_both(y, v):
    """回傳 (主方向 AUC, 反方向 AUC)。主方向 = 愈低愈該結合。"""
    return float(M307.auc(y, -np.asarray(v, float))), float(M307.auc(y, np.asarray(v, float)))


def boot_delta(y, a, b, n=BOOT, seed=SEED):
    """成對自助：同一批重抽樣上算 AUC(a) − AUC(b)，回傳 (點估計, CI 下, CI 上, 有效次數)。"""
    y = np.asarray(y)
    a, b = np.asarray(a, float), np.asarray(b, float)
    point = M307.auc(y, a) - M307.auc(y, b)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) < 2:
            continue
        d = M307.auc(y[i], a[i]) - M307.auc(y[i], b[i])
        if np.isfinite(d):
            vals.append(d)
    return (float(point), float(np.percentile(vals, 2.5)),
            float(np.percentile(vals, 97.5)), len(vals))


def cv_scores(X, y, seed=SEED):
    """NFOLD 折分層交叉驗證的樣本外機率，加上整體擬合的標準化係數。"""
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler
    X, y = np.asarray(X, float), np.asarray(y)
    oof = np.zeros(len(y))
    for tr, te in StratifiedKFold(NFOLD, shuffle=True, random_state=seed).split(X, y):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(max_iter=2000).fit(sc.transform(X[tr]), y[tr])
        oof[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    sc = StandardScaler().fit(X)
    full = LogisticRegression(max_iter=2000).fit(sc.transform(X), y)
    return oof, [float(c) for c in full.coef_[0]], [float(np.std(c)) for c in sc.transform(X).T]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outstem", default=f"{RES}/344_asn_count")
    a_ = ap.parse_args()
    out = {"prereg": "results/344_PREREGISTRATION.md", "prereg_commit": "489e75b",
           "zero_gpu": True, "seeds": {"bootstrap": SEED, "cv": SEED},
           "sign_convention": "AUC 一律餵負號；主方向 = 愈低／愈少愈該結合",
           "coupling_table_facts": {"N-N": M309.ddg("N", "N"), "N-L": M309.ddg("N", "L"),
                                    "V-N": M309.ddg("V", "N"), "L-L": M309.ddg("L", "L"),
                                    "I-I": M309.ddg("I", "I"),
                                    "A-L": M309.ddg("A", "L"),
                                    "note": "正值 = 去穩定；表外殘基回 None 而被跳過"}}

    truth = M307.load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win, fr, drop = {}, {}, {}
    for g in names:
        w, why = M307.zipper_window(g)
        if w is None:
            drop[g] = why
            continue
        win[g] = w
        fr[g] = M309.best_frame(w)[0]
    per_chain = {g: counts(w, fr[g]) for g, w in win.items()}

    rows = []
    for r in truth:
        if r["p1"] not in win or r["p2"] not in win:
            continue
        c1, c2 = per_chain[r["p1"]], per_chain[r["p2"]]
        m0, k = M309.score_pair(win[r["p1"]], fr[r["p1"]],
                               win[r["p2"]], fr[r["p2"]], with_ge=False)
        rows.append({"p1": r["p1"], "p2": r["p2"], "kd": r["kd"],
                     "binder": int(r["kd"] < M307.KD_CUT), "m0": m0, "n_scorable_a": k,
                     "a_asn": c1["a_asn"] + c2["a_asn"],
                     "d_asn": c1["d_asn"] + c2["d_asn"],
                     "core_asn": c1["a_asn"] + c1["d_asn"] + c2["a_asn"] + c2["d_asn"],
                     "nc_asn": c1["nc_asn"] + c2["nc_asn"]})
    # 與步驟 309／341 **完全相同**的可計分篩選：`df[df.n_scorable_a > 0]`。
    # 漏掉這一條會讓 M0 的 AUC 變成 0.7958 而不是記錄裡的 0.8074 —— G1 抓到的就是這個。
    n_before = len(rows)
    rows = [r for r in rows if r["n_scorable_a"] > 0]
    y = np.array([r["binder"] for r in rows])
    m0 = np.array([r["m0"] for r in rows], float)
    core = np.array([r["core_asn"] for r in rows], float)
    nc = np.array([r["nc_asn"] for r in rows], float)
    a_l = np.array([r["a_asn"] for r in rows], float)
    d_l = np.array([r["d_asn"] for r in rows], float)

    # ---- G3 覆蓋度
    out["G3_coverage"] = {"n_pairs_truth": len(truth),
                          "n_pairs_with_windows": n_before, "n_scorable": len(rows),
                          "scorability_filter": "n_scorable_a > 0（與 309／341 相同）",
                          "n_binders": int(y.sum()), "n_nonbinders": int((1 - y).sum()),
                          "n_chains": len(win), "chains_dropped": len(drop),
                          "min_required_pairs": MIN_PAIRS, "min_per_class": MIN_PER_CLASS,
                          "pass": bool(len(rows) >= MIN_PAIRS and y.sum() >= MIN_PER_CLASS
                                       and (1 - y).sum() >= MIN_PER_CLASS)}

    # ---- G1 已知答案（管線一致性）
    m0_auc = float(M307.auc(y, -m0))
    out["G1_known_answer"] = {"m0_auc": m0_auc, "known": KNOWN_M0_AUC,
                              "abs_diff": abs(m0_auc - KNOWN_M0_AUC), "tol": KNOWN_TOL,
                              "source": "results/309_coupling_benchmark.json",
                              "pass": bool(abs(m0_auc - KNOWN_M0_AUC) <= KNOWN_TOL)}
    if not out["G1_known_answer"]["pass"]:
        out["verdict"] = "VOID_pipeline_does_not_reproduce_known_answer"
        json.dump(out, open(f"{a_.outstem}.json", "w", encoding="utf-8"),
                  indent=2, ensure_ascii=False, sort_keys=True)
        log("G1 不過：M0 的 AUC %.6f ≠ 已知 %.6f → 作廢" % (m0_auc, KNOWN_M0_AUC))
        return 2

    # ---- 單獨的 AUC（含形狀）
    singles = {}
    for nm, v in (("m0", m0), ("core_asn", core), ("nc_asn", nc),
                  ("a_asn", a_l), ("d_asn", d_l)):
        main_dir, rev = auc_both(y, v)
        lo, hi, nb = M307.auc_ci(y, -v, b=BOOT, seed=SEED)
        sh = M306.shape(sorted(v.tolist()))
        singles[nm] = {"auc_main_direction": main_dir, "auc_reversed": rev,
                       "ci95": [lo, hi], "boot_used": nb,
                       "values_range": [float(v.min()), float(v.max())],
                       "shape": {"verdict": sh["shape_verdict"],
                                 "sd": float(sh["sd"]), "max_gap": float(sh["max_gap"]),
                                 "main_sd": float(sh["main_sd"])}}
    out["single_feature_auc"] = singles

    # ---- G2 核心專一性（盲）
    pt, lo, hi, nb = boot_delta(y, -core, -nc)
    out["G2_core_specificity"] = {
        "delta_auc_core_minus_noncore": pt, "ci95": [lo, hi], "boot_used": nb,
        "rule": "CI 不含 0 且為正",
        "pass": bool(lo > 0.0),
        "consequence_if_fail": "結論必須改寫成「Asn 的位置不重要，只是 Asn 多寡」，不是作廢"}

    # ---- G4 共線性
    import scipy.stats as st
    rho = float(st.spearmanr(core, m0).statistic)
    out["G4_collinearity"] = {"spearman_core_asn_vs_m0": rho, "max_abs": MAX_COLLINEAR,
                              "pass": bool(abs(rho) < MAX_COLLINEAR)}

    gates = {"G1": out["G1_known_answer"]["pass"], "G3": out["G3_coverage"]["pass"],
             "G4": out["G4_collinearity"]["pass"]}
    if not all(gates.values()):
        out["gates"] = gates
        out["verdict"] = "VOID_" + "_".join(k for k, v in gates.items() if not v)
        json.dump(out, open(f"{a_.outstem}.json", "w", encoding="utf-8"),
                  indent=2, ensure_ascii=False, sort_keys=True)
        log("閘門不過：%s → 作廢" % out["verdict"])
        return 2

    # ---- 主要檢定：M0 之外的增量（NFOLD 折 CV ＋ 成對自助）
    base_oof, base_coef, base_sd = cv_scores(m0.reshape(-1, 1), y)
    inc = {}
    for nm, extra in (("core_asn", core), ("a_asn", a_l), ("d_asn", d_l), ("nc_asn", nc)):
        oof, coef, sds = cv_scores(np.column_stack([m0, extra]), y)
        pt, lo, hi, nb = boot_delta(y, oof, base_oof)
        inc[nm] = {"cv_auc_with": float(M307.auc(y, oof)),
                   "cv_auc_base": float(M307.auc(y, base_oof)),
                   "delta_auc": pt, "ci95": [lo, hi], "boot_used": nb,
                   "adds_information": bool(lo > 0.0),
                   "standardised_coef": {"m0": coef[0], nm: coef[1]},
                   "feature_sd_after_scaling": sds}
    out["increment_over_m0"] = inc
    out["V6_components"] = {
        "base_model_standardised_coef_m0": base_coef[0],
        "note": "兩個特徵都是位置層級的量（M0 是 a 位耦合能之和、Asn 是計數），"
                "不是 341 那種「視窗平均 vs 位置和」的量級錯配；係數與標準差都在上面"}

    # ---- 適用範圍（描述性，註冊已交代看過）
    geom = json.load(open(GEOM, encoding="utf-8"))
    des = {}
    for k, s in geom["binder_sequences"].items():
        f = M309.best_frame(s)[0]
        c = counts(s, f)
        des[k] = dict(c, frame=f, core_asn=c["a_asn"] + c["d_asn"],
                      a_layer="".join(s[i] for i in M309.positions(s, f, "a")),
                      d_layer="".join(s[i] for i in M309.positions(s, f, "d")))
    meas = sorted(v["a_asn"] + v["d_asn"] for v in per_chain.values())
    out["applicability_domain"] = {
        "measured_chain_core_asn_min": meas[0], "measured_chain_core_asn_max": meas[-1],
        "measured_chain_core_asn_counts": {str(k): meas.count(k) for k in sorted(set(meas))},
        "n_measured_chains": len(meas),
        "designs": des,
        "designs_outside_measured_range": sorted(
            k for k, v in des.items() if v["core_asn"] > meas[-1]),
        "descriptive_not_a_test": "註冊第「我已經看過哪些數字」節已交代"}

    # ---- V7 尺度
    core_excess = abs(singles["core_asn"]["auc_main_direction"] - 0.50)
    out["V7_scale"] = {"known_detectable_effect": V7_KNOWN,
                       "what_it_is": "M0 的 AUC 超出隨機的幅度（0.8074 − 0.50）",
                       "this_effect": core_excess,
                       "ratio": core_excess / V7_KNOWN,
                       "min_fraction": V7_FRACTION,
                       "magnitude_sufficient": bool(core_excess > V7_FRACTION * V7_KNOWN)}

    # ---- 預測
    out["predictions"] = {
        "P1": {"said": "核心 Asn 單獨的 AUC CI 下界 > 0.50、方向為「多 = 不結合」（非盲）",
               "observed_auc": singles["core_asn"]["auc_main_direction"],
               "ci95": singles["core_asn"]["ci95"],
               "correct": bool(singles["core_asn"]["ci95"][0] > 0.50)},
        "P2": {"said": "核心 Asn 在 M0 之外加不進資訊（ΔAUC 的 CI 含 0）",
               "observed_delta": inc["core_asn"]["delta_auc"],
               "ci95": inc["core_asn"]["ci95"],
               "correct": bool(not inc["core_asn"]["adds_information"])},
        "P3": {"said": "G2 過（核心的訊號強於非核心）",
               "observed_delta": out["G2_core_specificity"]["delta_auc_core_minus_noncore"],
               "correct": bool(out["G2_core_specificity"]["pass"])},
        "P4": {"said": "d 層的增量比 a 層大（a 層已被 M0 看到）",
               "observed": {"a_asn": inc["a_asn"]["delta_auc"],
                            "d_asn": inc["d_asn"]["delta_auc"]},
               "correct": bool(inc["d_asn"]["delta_auc"] > inc["a_asn"]["delta_auc"])}}

    out["gates"] = dict(gates, G2=out["G2_core_specificity"]["pass"])
    out["verdict"] = ("core_asn_adds_information" if inc["core_asn"]["adds_information"]
                      else "core_asn_adds_nothing_beyond_pairwise_coupling")

    with open(f"{a_.outstem}.csv", "w", encoding="utf-8", newline="") as fh:
        w = _csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    json.dump(out, open(f"{a_.outstem}.json", "w", encoding="utf-8"),
              indent=2, ensure_ascii=False, sort_keys=True)

    log("G1 管線一致：M0 AUC %.6f（已知 %.6f，差 %.2g）" % (m0_auc, KNOWN_M0_AUC,
                                                     abs(m0_auc - KNOWN_M0_AUC)))
    log("單獨 AUC：核心 Asn %.4f（CI %.4f–%.4f）｜非核心 %.4f｜a 層 %.4f｜d 層 %.4f"
        % (singles["core_asn"]["auc_main_direction"], *singles["core_asn"]["ci95"],
           singles["nc_asn"]["auc_main_direction"], singles["a_asn"]["auc_main_direction"],
           singles["d_asn"]["auc_main_direction"]))
    log("G2 核心專一性：ΔAUC %.4f（CI %.4f–%.4f）→ %s"
        % (out["G2_core_specificity"]["delta_auc_core_minus_noncore"],
           *out["G2_core_specificity"]["ci95"],
           "過" if out["G2_core_specificity"]["pass"] else "**不過**"))
    log("G4 共線性：Spearman(核心 Asn, M0) = %.4f" % rho)
    for nm in ("core_asn", "a_asn", "d_asn", "nc_asn"):
        v = inc[nm]
        log("  M0 ＋ %-8s CV AUC %.4f（基線 %.4f）ΔAUC %+.4f（CI %+.4f–%+.4f）→ %s"
            % (nm, v["cv_auc_with"], v["cv_auc_base"], v["delta_auc"], *v["ci95"],
               "有增量" if v["adds_information"] else "無增量"))
    log("適用範圍：實測 %d 條鏈的核心 Asn 最多 %d 個；設計 %s"
        % (len(meas), meas[-1],
           "、".join("%s %d" % (k, v["core_asn"]) for k, v in des.items())))
    if out["applicability_domain"]["designs_outside_measured_range"]:
        log("  **超出實測範圍的設計**：%s"
            % "、".join(out["applicability_domain"]["designs_outside_measured_range"]))
    log("預測：" + "｜".join("%s %s" % (k, "對" if v["correct"] else "錯")
                            for k, v in out["predictions"].items()))
    log("判定：%s" % out["verdict"])
    log("寫出 %s.json / .csv" % os.path.relpath(a_.outstem, BASE))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
