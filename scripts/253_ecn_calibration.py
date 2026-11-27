#!/usr/bin/env python
"""步驟 253：把 ECN 從「看起來合理的指標」變成**校準過的預測器**。

步驟 247 只在一個點上校驗 ECN（本專案的被減數 ECN = 1.073，而實測
「合併 vs 只用最大捐贈者」的 ρ = 0.995–0.999）。一個點不足以當儀器。
本支用扁桃腺參考圖譜（46,216 顆細胞、**6 位捐贈者**，3,249–10,231 顆，相當均衡）
造出一整條捐贈者不均衡的梯度，看 ECN 能不能預測「結果被單一捐贈者決定的程度」。

設計（全部用本機資料，不碰腫瘤資料以免混入真實生物學）
--------------------------------------------------------
- 「病例」端固定：`csMBC` 狀態的細胞平均（不隨實驗改變）
- 「對照」端：從 `ncsMBC` 狀態的細胞中，按事先指定的捐贈者權重抽樣，造出合成比較組
- 對每個合成比較組算兩個結果：
      result_pooled  = case_mean − comparator_mean（用全部抽到的細胞）
      result_largest = case_mean − comparator_largest_donor_only_mean
- **基準真值** = Spearman ρ(result_pooled, result_largest)
  ρ → 1 代表「把次要捐贈者全部丟掉，結論不變」，也就是比較組實際上等於一個人。

這和步驟 223 量的是同一個量，所以兩者可以直接對照。

事先寫死的判準
--------------
C0 **實作自檢**：每個合成組的 ECN 必須落在 [1, 實際捐贈者數]。
V1 **單調性（主要）**：ECN 與 ρ 的 Spearman **< −0.8**
   （有效捐贈者越多 → 結果越不被單一捐贈者決定）。
V2 **校準點**：在 ECN ≈ 1.07（本專案的值）附近，ρ 必須 **≥ 0.99**
   —— 也就是這條曲線要能重現步驟 223 實測的 0.995–0.999。
V3 **對照端**：在最均衡的設定（6 位捐贈者等量，ECN = 6）ρ 必須**明顯較低**（< 0.95）。
   若連這裡 ρ 都接近 1，那表示這個量對捐贈者結構不敏感，V1 的單調性沒有意義。

事先預測（記入誠實清單）
- V1 會過。
- V2 會過。
- V3 我**不確定**：同一個狀態內部的捐贈者差異可能很小，使得即使均衡時 ρ 仍然很高。
  我給 **五成**。若 V3 不過，誠實的結論是「ECN 預測的是一個在這個資料裡變化不大的量」，
  那會削弱 ECN 的實用性，必須照實寫。

輸出 results/253_*
"""
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _compat  # noqa

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PROC = f"{BASE}/data/processed"
RES = f"{BASE}/results"
CASE_STATE = "csMBC"
COMP_STATE = "ncsMBC"
N_COMP = 819                 # 比照本專案被減數的細胞數
N_REP = 20                   # 每個權重設定重複抽樣次數
SEED = 0


def log(*a):
    print("[253]", *a, flush=True)


def ecn_of(counts):
    n = np.asarray(counts, dtype=float)
    p = n / n.sum()
    return float(1.0 / np.sum(p ** 2))


def weight_grid():
    """事先指定的捐贈者權重梯度，從極端不均衡到完全均衡。"""
    g = []
    for frac in (0.99, 0.965, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50):
        g.append(("2 位 %.0f/%.0f" % (frac * 100, (1 - frac) * 100), [frac, 1 - frac]))
    for k in (3, 4, 5, 6):
        g.append(("%d 位等量" % k, [1.0 / k] * k))
    g.append(("6 位 70/10/5/5/5/5", [0.70, 0.10, 0.05, 0.05, 0.05, 0.05]))
    g.append(("6 位 50/30/10/4/3/3", [0.50, 0.30, 0.10, 0.04, 0.03, 0.03]))
    return g


def main():
    ref = sc.read_h5ad(f"{PROC}/ref_normalB_multiome.h5ad")
    sc.pp.normalize_total(ref, target_sum=1e4)
    sc.pp.log1p(ref)
    hv = json.load(open(f"{RES}/15_matching_genes.json"))
    hv = [g for g in hv if g in set(ref.var_names)]
    ref = ref[:, hv]
    obs = ref.obs
    # 參考 h5ad 的 obs 沒有 `state` 欄（圖譜用 `annotation`），
    # 而步驟 120 的狀態標籤存在 120_ref_cells.csv.gz。從那裡對回來，
    # 確保和 120／130／233 用的是**同一套**狀態定義。
    lab = (pd.read_csv(f"{RES}/120_ref_cells.csv.gz")
             .set_index("cell")["state"].reindex(ref.obs_names))
    n_missing = int(lab.isna().sum())
    if n_missing:
        log("警告：%d 顆細胞對不到步驟 120 的狀態標籤，將排除" % n_missing)
    state = lab.fillna("__NA__").astype(str).to_numpy()
    donor = obs["donor_id"].astype(str).to_numpy()
    X = ref.X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    log("參考 %s｜對位基因 %d" % (X.shape, len(hv)))

    case_idx = np.where(state == CASE_STATE)[0]
    comp_pool = np.where(state == COMP_STATE)[0]
    case_mean = X[case_idx].mean(0)
    donors = sorted(set(donor[comp_pool]), key=lambda d: -(donor[comp_pool] == d).sum())
    avail = {d: np.where((state == COMP_STATE) & (donor == d))[0] for d in donors}
    log("病例端 %s：%d 顆｜對照池 %s：%d 顆、%d 位捐贈者"
        % (CASE_STATE, len(case_idx), COMP_STATE, len(comp_pool), len(donors)))
    log("  對照池每位捐贈者可用細胞：%s"
        % {d: len(v) for d, v in list(avail.items())})

    rng = np.random.default_rng(SEED)
    rows = []
    for lab, w in weight_grid():
        k = len(w)
        use = donors[:k]
        if len(use) < k:
            continue
        for rep in range(N_REP):
            picked, counts = [], []
            feasible = True
            for d, wi in zip(use, w):
                want = max(int(round(N_COMP * wi)), 1)
                pool = avail[d]
                if len(pool) < want:
                    feasible = False
                    break
                sel = rng.choice(pool, size=want, replace=False)
                picked.append(sel)
                counts.append(want)
            if not feasible:
                continue
            allsel = np.concatenate(picked)
            e = ecn_of(counts)
            pooled = case_mean - X[allsel].mean(0)
            largest = case_mean - X[picked[0]].mean(0)
            rho = spearmanr(pooled, largest).statistic
            rows.append({"setting": lab, "k_donors": k, "rep": rep,
                         "n_cells": int(len(allsel)), "ECN": e,
                         "max_donor_frac": float(max(counts) / sum(counts)),
                         "rho_pooled_vs_largest": float(rho)})
        if rows and rows[-1]["setting"] == lab:
            sub = [r for r in rows if r["setting"] == lab]
            log("  %-22s ECN %5.2f｜ρ(合併 vs 只用最大) = %.4f ± %.4f（n=%d）"
                % (lab, np.mean([r["ECN"] for r in sub]),
                   np.mean([r["rho_pooled_vs_largest"] for r in sub]),
                   np.std([r["rho_pooled_vs_largest"] for r in sub]), len(sub)))

    D = pd.DataFrame(rows)
    D.to_csv(f"{RES}/253_ecn_calibration.csv", index=False)
    out = {"case_state": CASE_STATE, "comparator_state": COMP_STATE,
           "n_comparator_cells": N_COMP, "n_reps": N_REP,
           "n_settings": int(D.setting.nunique()), "n_points": int(len(D))}

    # ------------------------------------------------------- C0 ---
    c0 = bool(((D.ECN >= 1 - 1e-9) & (D.ECN <= D.k_donors + 1e-9)).all())
    out["C0_bounds"] = {"pass": c0}
    log("\nC0 邊界（1 ≤ ECN ≤ k）→ %s" % ("過" if c0 else "不過"))
    if not c0:
        out["verdict"] = "VOID_implementation_error"
        json.dump(out, open(f"{RES}/253_ecn_calibration.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # ------------------------------------------------------- V1 ---
    rs = spearmanr(D.ECN, D.rho_pooled_vs_largest)
    v1 = bool(rs.statistic < -0.8)
    out["V1_monotonic"] = {"rule": "Spearman(ECN, ρ) < −0.8",
                           "spearman_r": float(rs.statistic),
                           "pvalue": float(rs.pvalue), "pass": v1}
    log("\nV1 單調性：Spearman(ECN, ρ) = **%+.4f**（p = %.3g）→ %s"
        % (rs.statistic, rs.pvalue, "過" if v1 else "不過"))

    # ------------------------------------------------------- V2 ---
    near = D[(D.ECN >= 1.03) & (D.ECN <= 1.12)]
    v2_rho = float(near.rho_pooled_vs_largest.mean()) if len(near) else float("nan")
    v2 = bool(len(near) > 0 and v2_rho >= 0.99)
    out["V2_calibration_point"] = {
        "rule": "ECN 1.03–1.12 區間的 ρ ≥ 0.99（重現步驟 223 的 0.995–0.999）",
        "n_points": int(len(near)), "mean_rho": v2_rho, "pass": v2}
    log("V2 校準點（ECN 1.03–1.12，n=%d）：ρ = **%.4f** → %s"
        % (len(near), v2_rho, "過" if v2 else "不過"))

    # ------------------------------------------------------- V3 ---
    bal = D[D.setting == "6 位等量"]
    v3_rho = float(bal.rho_pooled_vs_largest.mean()) if len(bal) else float("nan")
    v3 = bool(len(bal) > 0 and v3_rho < 0.95)
    out["V3_balanced_contrast"] = {
        "rule": "6 位等量（ECN = 6）的 ρ < 0.95",
        "n_points": int(len(bal)), "mean_rho": v3_rho, "pass": v3}
    log("V3 均衡端（6 位等量，ECN = 6）：ρ = **%.4f** → %s"
        % (v3_rho, "過" if v3 else "不過（事先註明只給五成）"))

    # 校準表：給別人讀 ECN 的對照
    tab = (D.groupby("setting")
             .agg(k=("k_donors", "first"), ECN=("ECN", "mean"),
                  rho=("rho_pooled_vs_largest", "mean"),
                  rho_sd=("rho_pooled_vs_largest", "std"))
             .sort_values("ECN").reset_index())
    out["calibration_table"] = tab.to_dict(orient="records")
    log("\n=== 校準表（ECN → 結果被單一捐贈者決定的程度）===")
    log("%-22s %5s %7s %9s" % ("設定", "k", "ECN", "ρ"))
    for _, r in tab.iterrows():
        log("%-22s %5d %7.2f %9.4f" % (r.setting, r.k, r.ECN, r.rho))

    out["verdict"] = {"V1": v1, "V2": v2, "V3": v3,
                      "call": ("calibrated_instrument" if (v1 and v2 and v3) else
                               "monotonic_but_insensitive" if (v1 and v2) else
                               "not_calibrated")}
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    if out["verdict"]["call"] == "monotonic_but_insensitive":
        log("    V1／V2 過但 V3 未過：ECN 預測的量在這個資料裡變化不大，")
        log("    所以 ECN 是**有方向性但靈敏度有限**的指標 —— 必須照實寫，不可當強預測器。")
    json.dump(out, open(f"{RES}/253_ecn_calibration.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/253_ecn_calibration.json、253_ecn_calibration.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
