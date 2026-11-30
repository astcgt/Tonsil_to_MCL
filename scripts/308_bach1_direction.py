#!/usr/bin/env python
"""步驟 308：擋掉 MAFG 的**方向**對不對 —— BACH1 與 NRF2 推的是反方向嗎。

規則來自 `results/308_PREREGISTRATION.md`（跑之前提交，commit ea7cfa7）。
資料全部在本機（DepMap 24Q4），**零下載、零 GPU**。
欄位載入沿用 `scripts/237_paralog_buffering.py` 的做法（只讀需要的欄）。

**符號先定死**（註冊已寫）：DepMap 的 gene effect **負值 = 依賴**。
若 BACH1 主導的細胞株裡擋掉 MAFG 主要是解除抑制（無害），
則 `log2(BACH1/NFE2L2)` 越高 → MAFG 的 gene effect 越**不負** → **正相關**。

用法：env/protdes/bin/python -I scripts/308_bach1_direction.py
"""
# preflight-env: env/protdes
import argparse
import importlib.util as _u
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
DM = f"{BASE}/data/depmap"
EXPR = f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv"
EFF = f"{DM}/CRISPRGeneEffect.csv"
MIN_LINES = 500
N_NULL = 1000
NULL_SEED = 0
REF_237_R = 0.0776           # 步驟 237 在同一批資料上量到的已知可偵測效應
REF_237_TOL = 0.01

_sp = _u.spec_from_file_location("_m237", f"{BASE}/scripts/237_paralog_buffering.py")
_m237 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m237)
except SystemExit:
    pass


def log(*a):
    print("[308]", *a, flush=True)


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 10 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan"), 0
    return float(np.corrcoef(x, y)[0, 1]), int(len(x))


def shape_note(v):
    v = np.sort(np.asarray(v, float))
    sd = float(v.std(ddof=1))
    gap = float(np.max(np.diff(v))) if len(v) > 1 else float("nan")
    return {"sd": sd, "max_gap": gap,
            "suspected_multimodal": bool(np.isfinite(gap) and gap > sd)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outstem", default=f"{RES}/308_direction")
    a = ap.parse_args()
    out = {"prereg": "results/308_PREREGISTRATION.md",
           "data": "DepMap 24Q4（本機）", "zero_gpu": True,
           "sign_convention": ("gene effect 負值 = 依賴；"
                               "若 BACH1 主導使擋 MAFG 變無害 → 正相關")}

    def write(rc):
        json.dump(out, open(f"{a.outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    genes = ["BACH1", "NFE2L2", "MAFG", "MAFF", "MAFK"]
    X = _m237.load(EXPR, genes)
    E = _m237.load(EFF, ["MAFG"])
    log("表現量 %d 株 × %d 基因；MAFG gene effect %d 株"
        % (X.shape[0], X.shape[1], E.shape[0]))
    D = X.join(E["MAFG"].rename("eff_MAFG"), how="inner").dropna()
    out["C1_lines"] = {"n_lines": int(len(D)), "min_required": MIN_LINES,
                       "pass": bool(len(D) >= MIN_LINES)}
    log("C1 五個基因都有表現值且 MAFG 有 gene effect 的細胞株：%d（門檻 %d）→ %s"
        % (len(D), MIN_LINES, "過" if out["C1_lines"]["pass"] else "**不過**"))
    if not out["C1_lines"]["pass"]:
        out["verdict"] = {"call": "VOID_insufficient_lines"}
        return write(1)

    # --- C0 可重現性：重現步驟 237 的 MAFF+MAFK vs MAFG gene effect ---
    # **必須用 237 自己的統計量**：它用的是 Spearman（`scripts/237` 的 `rho()`），
    # 而且直接對 log1p 的 TPM 求和。第一版我用 Pearson，得 +0.1084 而非 +0.0776，
    # C0 正確地擋了下來 —— 守門抓到的是我的方法不一致，不是資料有問題。
    r237, _p237, n237 = _m237.rho(D["MAFF"] + D["MAFK"], D["eff_MAFG"])
    ok0 = bool(np.isfinite(r237) and abs(r237 - REF_237_R) < REF_237_TOL)
    out["C0_reproduce_237"] = {"r": r237, "reference": REF_237_R,
                               "tol": REF_237_TOL, "n": n237, "pass": ok0}
    log("C0 重現步驟 237：MAFF+MAFK vs MAFG gene effect r = %+.4f"
        "（步驟 237 是 %+.4f，容差 %.2f）→ %s"
        % (r237, REF_237_R, REF_237_TOL, "過" if ok0 else "**不過**"))
    if not ok0:
        out["verdict"] = {"call": "VOID_cannot_reproduce_237",
                          "reason": "資料讀法或欄位對位與步驟 237 不一致"}
        log("*** 判定：VOID_cannot_reproduce_237 ***")
        return write(1)

    # --- H1 主要假說 ---
    ratio = np.log2((np.expm1(D["BACH1"]) + 1e-3) / (np.expm1(D["NFE2L2"]) + 1e-3))
    r1, n1 = pearson(ratio, D["eff_MAFG"])
    rs1, ps1, ns1 = _m237.rho(pd.Series(ratio, index=D.index), D["eff_MAFG"])
    out["H1"] = {"r": r1, "n": n1,
                 "statistic": "Pearson(log2(BACH1/NFE2L2) TPM, MAFG gene effect)",
                 "note": "TPM 檔是 log1p，先還原再取比值（依預先註冊）",
                 "spearman_secondary": rs1, "spearman_p": ps1,
                 "spearman_note": "次要，僅為與步驟 237 的統計量可比"}
    log("\nH1 log2(BACH1/NFE2L2) vs MAFG gene effect：Pearson r = %+.4f（n=%d）；"
        "Spearman %+.4f（次要）" % (r1, n1, rs1))

    # --- C2 經驗虛無：1,000 組隨機基因對 ---
    hdr = pd.read_csv(EXPR, nrows=0)
    allg = [c for c in hdr.columns[1:]]
    rng = np.random.default_rng(NULL_SEED)
    pick = rng.choice(len(allg), min(2 * N_NULL, len(allg)), replace=False)
    cols = [allg[i] for i in pick]
    log("C2 讀 %d 個隨機基因的表現量（分塊）…" % len(cols))
    blocks = []
    for i in range(0, len(cols), 200):
        blocks.append(pd.read_csv(EXPR, usecols=[hdr.columns[0]] + cols[i:i + 200])
                      .set_index(hdr.columns[0]))
    R = pd.concat(blocks, axis=1)
    R = R.loc[R.index.intersection(D.index)]
    eff = D["eff_MAFG"].loc[R.index]
    null_r = []
    names = list(R.columns)
    for i in range(0, len(names) - 1, 2):
        x = np.expm1(R[names[i]].values) + 1e-3
        y = np.expm1(R[names[i + 1]].values) + 1e-3
        with np.errstate(divide="ignore", invalid="ignore"):
            rr, nn = pearson(np.log2(x / y), eff.values)
        if np.isfinite(rr):
            null_r.append(rr)
    null_r = np.array(null_r)
    pct = float((null_r < r1).mean()) if len(null_r) else float("nan")
    emp_p = float((np.abs(null_r) >= abs(r1)).mean()) if len(null_r) else float("nan")
    out["C2_empirical_null"] = {
        "n_null_pairs": int(len(null_r)), "seed": NULL_SEED,
        "null_median": float(np.median(null_r)) if len(null_r) else None,
        "null_p95": float(np.percentile(np.abs(null_r), 95)) if len(null_r) else None,
        "percentile_of_H1": pct, "empirical_p_two_sided": emp_p,
        "null_shape": shape_note(null_r) if len(null_r) > 2 else None}
    log("C2 經驗虛無 %d 組：中位 %+.4f、|r| 的 95 分位 %.4f；"
        "H1 的 r 落在第 %.1f 百分位，雙尾經驗 p = %.3f"
        % (len(null_r), np.median(null_r), np.percentile(np.abs(null_r), 95),
           100 * pct, emp_p))
    sh = out["C2_empirical_null"]["null_shape"]
    if sh and sh["suspected_multimodal"]:
        log("    **虛無分布疑似多峰**（最大間隔 %.4f > sd %.4f）—— 偏誤方向要寫明"
            % (sh["max_gap"], sh["sd"]))

    # --- 判定 ---
    pos = bool(np.isfinite(r1) and r1 > 0)
    sig = bool(np.isfinite(emp_p) and emp_p < 0.05)
    if pos and sig:
        out["verdict"] = {
            "call": "direction_risk_supported", "r": r1, "empirical_p": emp_p,
            "meaning": ("BACH1 主導的細胞株裡擋掉 MAFG 比較無害 —— "
                        "與「兩個夥伴推反方向」一致"),
            "caveat": "族群層級的弱代理，不能確定任一元件上的轉錄方向"}
        log("\n*** 判定：direction_risk_supported ***")
    elif pos:
        out["verdict"] = {
            "call": "direction_risk_not_detected_sign_consistent",
            "r": r1, "empirical_p": emp_p,
            "meaning": "方向一致但未達經驗顯著；**不得解讀為風險不存在**"}
        log("\n*** 判定：direction_risk_not_detected_sign_consistent ***")
    else:
        out["verdict"] = {
            "call": "direction_risk_not_detected",
            "r": r1, "empirical_p": emp_p,
            "meaning": ("DepMap 的族群層級代理看不到這個效應。"
                        "**這不排除方向性風險** —— 預先註冊已寫明本檢定太弱，"
                        "真正的答案需要雙重剔除或元件層級的報告子實驗")}
        log("\n*** 判定：direction_risk_not_detected ***")
        log("    依預先註冊：這**不排除**風險，只代表這個弱代理看不到。")
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
