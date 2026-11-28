#!/usr/bin/env python
"""步驟 272：`AIFM2` 冗餘缺口有沒有治療窗（v2 —— 修掉地板效應的陰性對照）。

規則來自 `results/272_PREREGISTRATION.md`（在跑之前提交，commit b171a73）。
步驟 270 的 G0 判否 2/4：`ALB`／`KRT5` 在非造血對照組裡也幾乎不表現，
是地板對地板的比較。本版改成事先寫死候選順序＋前置條件（對照組中位 ≥ 2.0）。
不讀這支的數字再改門檻。

三個可否證的條件：譜系真的缺（H1）、主要基因不是泛必需（G1）、正常組織保有（H4）。
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
DM = f"{BASE}/data/depmap"
RES = f"{BASE}/results"
GTEX = os.environ.get(
    "GTEX_GCT",
    "/var/tmp/normal_ref/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz")

BUF = "AIFM2"
TARGETS = ["GPX4", "SLC7A11"]
# G0 的對照由文獻外部固定：B 譜系必須更高 / 必須更低
# 事先寫死的候選**順序**，各取前兩個滿足前置條件者。
G0_UP_CAND = ["MS4A1", "CD19", "CD79A", "PAX5"]
G0_DOWN_CAND = ["EPCAM", "KRT18", "ANXA2", "S100A11", "CAV1"]
# 前置條件：陰性方向的對照在**非造血對照組**的中位表現量必須 ≥ 這個值，
# 否則是地板對地板的比較（步驟 270 的 ALB 0.189、KRT5 0.651 就是這樣掛掉的）。
# 這個條件只看對照組，與 AIFM2 的答案無關。
G0_DOWN_MIN_CTL = 2.0

B_DIS = ["Mature B-Cell Neoplasms", "B-Lymphoblastic Leukemia/Lymphoma",
         "Non-Hodgkin Lymphoma", "Hodgkin Lymphoma"]
T_DIS = ["Mature T and NK Neoplasms", "T-Lymphoblastic Leukemia/Lymphoma"]
HEME = ["Lymphoid", "Myeloid"]

N_NULL = 500
PAN_ESSENTIAL_FRAC = 0.20      # ≥20% 細胞株 gene effect > -0.5 才算非泛必需
PAN_ESSENTIAL_CUT = -0.5
H3_MIN_N = 60


def log(*a):
    print("[272]", *a, flush=True)


def colmap(hdr):
    m = {}
    for c in hdr.columns[1:]:
        m.setdefault(c.split(" (")[0], c)
    return m


def load_cols(fn, genes, cmap):
    use, seen = [], set()
    for g in genes:
        c = cmap.get(g)
        if c is not None and c not in seen:
            seen.add(c)
            use.append(c)
    if not use:
        return None
    k = pd.read_csv(fn, nrows=0).columns[0]
    D = pd.read_csv(fn, usecols=[k] + use).set_index(k)
    D.columns = [c.split(" (")[0] for c in D.columns]
    return D


def contrast(vals, grp_mask, ctl_mask, lower):
    """單側 Mann-Whitney + 中位差。lower=True 檢定 grp 比 ctl 低。"""
    a = vals[grp_mask].dropna().to_numpy()
    b = vals[ctl_mask].dropna().to_numpy()
    if len(a) < 10 or len(b) < 10:
        return None
    alt = "less" if lower else "greater"
    p = mannwhitneyu(a, b, alternative=alt).pvalue
    return dict(n_grp=int(len(a)), n_ctl=int(len(b)),
                median_grp=float(np.median(a)), median_ctl=float(np.median(b)),
                median_diff=float(np.median(a) - np.median(b)),
                mannwhitney_p=float(p))


def emp_p(obs_diff, null_frame, grp_mask, ctl_mask, lower):
    """基因層級經驗虛無：500 個隨機基因的同一統計量分布。"""
    stats = []
    for g in null_frame.columns:
        v = null_frame[g]
        a = v[grp_mask].dropna().to_numpy()
        b = v[ctl_mask].dropna().to_numpy()
        if len(a) < 10 or len(b) < 10:
            continue
        stats.append(np.median(a) - np.median(b))
    stats = np.asarray(stats)
    if len(stats) < 100:
        return None, 0
    hit = (stats <= obs_diff) if lower else (stats >= obs_diff)
    return float((hit.sum() + 1) / (len(stats) + 1)), int(len(stats))


def main():
    rng = np.random.default_rng(0)
    M = pd.read_csv(f"{DM}/Model.csv", low_memory=False)
    M = M[M.OncotreePrimaryDisease != "Non-Cancerous"]
    M = M.set_index("ModelID")

    hx = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                     nrows=0)
    he = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0)
    cx, ce = colmap(hx), colmap(he)

    fixed_x = [BUF] + G0_UP_CAND + G0_DOWN_CAND
    pool_x = sorted(set(cx) - set(fixed_x))
    null_x = list(rng.choice(pool_x, size=N_NULL, replace=False))
    X = load_cols(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                  fixed_x + null_x, cx)
    pool_e = sorted(set(ce) - set(TARGETS))
    null_e = list(rng.choice(pool_e, size=N_NULL, replace=False))
    E = load_cols(f"{DM}/CRISPRGeneEffect.csv", TARGETS + null_e, ce)
    log("表現量 %d 株 × %d 基因｜gene effect %d 株 × %d 基因"
        % (X.shape[0], X.shape[1], E.shape[0], E.shape[1]))

    def masks(frame):
        dis = M.reindex(frame.index).OncotreePrimaryDisease
        lin = M.reindex(frame.index).OncotreeLineage
        return (dis.isin(B_DIS).to_numpy(), dis.isin(T_DIS).to_numpy(),
                (~lin.isin(HEME) & lin.notna()).to_numpy())

    bX, tX, cX = masks(X)
    bE, tE, cE = masks(E)
    log("表現量：B %d、T %d、非造血對照 %d" % (bX.sum(), tX.sum(), cX.sum()))
    log("gene effect：B %d、T %d、非造血對照 %d" % (bE.sum(), tE.sum(), cE.sum()))

    out = {"prereg": "results/272_PREREGISTRATION.md",
           "n_null_genes": N_NULL,
           "groups": {"B_expr": int(bX.sum()), "T_expr": int(tX.sum()),
                      "ctl_expr": int(cX.sum()), "B_eff": int(bE.sum()),
                      "T_eff": int(tE.sum()), "ctl_eff": int(cE.sum())}}
    NX = X[null_x]
    rows = []

    # ---------------- G0 檢定有效性 ----------------
    log("\n=== G0 檢定有效性（四個外部固定的譜系標記，候選順序事先寫死）===")
    # 先依前置條件選出陰性方向的兩個對照 —— 只看對照組的表現量
    ups, downs = [], []
    for g in G0_UP_CAND:
        if len(ups) >= 2:
            break
        if g in X.columns:
            ups.append(g)
    for g in G0_DOWN_CAND:
        if len(downs) >= 2:
            break
        if g not in X.columns:
            log("  前置條件：%-8s 不在資料裡 → 跳過" % g)
            continue
        m = float(np.nanmedian(X[g][cX]))
        if m >= G0_DOWN_MIN_CTL:
            log("  前置條件：%-8s 對照組中位 %.3f ≥ %.1f → 採用"
                % (g, m, G0_DOWN_MIN_CTL))
            downs.append(g)
        else:
            log("  前置條件：%-8s 對照組中位 %.3f < %.1f → 排除（地板效應）"
                % (g, m, G0_DOWN_MIN_CTL))
    out["G0_selected"] = {"up": ups, "down": downs,
                          "down_min_ctl_median": G0_DOWN_MIN_CTL}
    if len(downs) < 2 or len(ups) < 2:
        out["verdict"] = {"call": "VOID_no_valid_negative_control",
                          "note": "事先寫死的候選清單裡找不到兩個滿足前置條件的陰性對照；"
                                  "依預先註冊不放寬前置條件"}
        json.dump(out, open(f"{RES}/272_window.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_no_valid_negative_control ***")
        return 0
    g0 = []
    for g, lower in [(x, False) for x in ups] + [(x, True) for x in downs]:
        if g not in X.columns:
            g0.append(dict(gene=g, usable=False, passes=False))
            log("  %-6s 不在資料裡 → 不可用" % g)
            continue
        r = contrast(X[g], bX, cX, lower)
        p, n = emp_p(r["median_diff"], NX, bX, cX, lower)
        r.update(gene=g, expect="B_lower" if lower else "B_higher",
                 empirical_p=p, null_n=n, usable=True,
                 passes=bool(p is not None and p < 0.01))
        g0.append(r)
        log("  %-6s 期望 B %-8s 中位差 %+7.3f 經驗 p=%.4f → %s"
            % (g, "更低" if lower else "更高", r["median_diff"], p,
               "過" if r["passes"] else "否"))
    n_pass = sum(1 for r in g0 if r.get("passes"))
    out["G0"] = {"markers": g0, "n_passing": n_pass, "pass": n_pass == 4}
    log("  → G0 %d/4 %s" % (n_pass, "過" if n_pass == 4 else "**否**"))
    if n_pass != 4:
        out["verdict"] = {"call": "VOID_controls_failed",
                          "note": "譜系對比在這個資料上不可解讀，依預先註冊不報任何發現"}
        json.dump(out, open(f"{RES}/272_window.json", "w"),
                  indent=1, ensure_ascii=False)
        log("\n*** 判定：VOID_controls_failed ***")
        return 0

    # ---------------- G1 窗的必要條件 ----------------
    log("\n=== G1 主要基因不得是泛必需（≥20%% 細胞株 gene effect > -0.5）===")
    g1 = {}
    for t in TARGETS:
        if t not in E.columns:
            g1[t] = dict(usable=False, passes=False)
            continue
        v = E[t].dropna()
        frac = float((v > PAN_ESSENTIAL_CUT).mean())
        g1[t] = dict(usable=True, n_lines=int(len(v)),
                     frac_non_dependent=frac, median_effect=float(v.median()),
                     passes=bool(frac >= PAN_ESSENTIAL_FRAC))
        log("  %-8s 中位 gene effect %+6.3f｜非依賴株比例 %.1f%% → %s"
            % (t, v.median(), frac * 100, "過" if g1[t]["passes"] else "否（泛必需）"))
    out["G1"] = g1
    alive = [t for t in TARGETS if g1.get(t, {}).get("passes")]
    log("  → 保有窗的主要基因：%s" % (alive or "無"))

    # ---------------- H1 譜系缺口 ----------------
    log("\n=== H1 `%s` 的譜系缺口 ===" % BUF)
    h1 = {}
    for nm, mk in [("B", bX), ("T", tX)]:
        r = contrast(X[BUF], mk, cX, lower=True)
        p, n = emp_p(r["median_diff"], NX, mk, cX, lower=True)
        r.update(empirical_p=p, null_n=n, passes=bool(p is not None and p < 0.05))
        h1[nm] = r
        log("  %s 譜系 vs 非造血：中位 %.3f vs %.3f（差 %+.3f）"
            "｜MW p=%.3g｜經驗 p=%.4f → %s"
            % (nm, r["median_grp"], r["median_ctl"], r["median_diff"],
               r["mannwhitney_p"], p, "過" if r["passes"] else "否"))
        rows.append(dict(test="H1_" + nm, gene=BUF, **{k: r[k] for k in
                    ("n_grp", "n_ctl", "median_diff", "mannwhitney_p",
                     "empirical_p")}))
    out["H1"] = h1
    if h1["B"]["passes"] and h1["T"]["passes"]:
        out["H1_scope"] = "lymphoid_wide_not_B_specific"
    elif h1["B"]["passes"]:
        out["H1_scope"] = "B_specific"
    else:
        out["H1_scope"] = "no_lineage_gap"
    log("  → 缺口範圍：%s" % out["H1_scope"])

    # ---------------- H2 依賴性預測 ----------------
    log("\n=== H2 B 譜系是否更依賴（只對過 G1 的主要基因）===")
    NE = E[null_e]
    h2 = {}
    for t in alive:
        r = contrast(E[t], bE, cE, lower=True)
        p, n = emp_p(r["median_diff"], NE, bE, cE, lower=True)
        r.update(empirical_p=p, null_n=n, passes=bool(p is not None and p < 0.05))
        h2[t] = r
        log("  %-8s B 中位 %+.3f vs 對照 %+.3f（差 %+.3f）｜經驗 p=%.4f → %s"
            % (t, r["median_grp"], r["median_ctl"], r["median_diff"], p,
               "過" if r["passes"] else "否"))
        rows.append(dict(test="H2", gene=t, **{k: r[k] for k in
                    ("n_grp", "n_ctl", "median_diff", "mannwhitney_p",
                     "empirical_p")}))
    out["H2"] = h2

    # ---------------- H3 譜系內劑量反應 ----------------
    log("\n=== H3 B 譜系內：`%s` 表現量 vs gene effect（預測負相關）===" % BUF)
    h3 = {}
    bx_ids = set(X.index[bX])
    for t in TARGETS:
        if t not in E.columns:
            continue
        ids = sorted(bx_ids & set(E.index[bE]))
        d = pd.DataFrame({"buf": X.loc[ids, BUF], "eff": E.loc[ids, t]}).dropna()
        if len(d) < H3_MIN_N:
            h3[t] = dict(n=int(len(d)), underpowered=True)
            log("  %-8s n=%d < %d → 檢定力不足，不報" % (t, len(d), H3_MIN_N))
            continue
        r, p = spearmanr(d.buf, d.eff)
        h3[t] = dict(n=int(len(d)), spearman_r=float(r), p=float(p),
                     underpowered=False,
                     direction_as_predicted=bool(r < 0))
        log("  %-8s n=%d Spearman r=%+.3f p=%.3g → 方向%s"
            % (t, len(d), r, p, "符合預測（負）" if r < 0 else "**與預測相反**"))
        rows.append(dict(test="H3", gene=t, n_grp=len(d), n_ctl=0,
                         median_diff=float(r), mannwhitney_p=float(p),
                         empirical_p=None))
    out["H3"] = h3

    # ---------------- H4 正常組織窗 ----------------
    log("\n=== H4 GTEx 正常組織 ===")
    G = pd.read_csv(GTEX, sep="\t", skiprows=2).set_index("Description")
    tis = [c for c in G.columns if c != "Name"
           and c not in ("Cells_Cultured_fibroblasts",
                         "Cells_EBV-transformed_lymphocytes")]
    Gm = G.loc[:, tis]
    v = Gm.loc[BUF]
    v = v if v.ndim == 1 else v.iloc[0]
    pct = np.array([(Gm[t].values < v[t]).mean() * 100 for t in tis])
    lo = int(np.argmin(pct))
    amin = v.idxmin()
    out["H4"] = {"n_tissues": len(tis),
                 "pct_min": float(pct.min()), "pct_median": float(np.median(pct)),
                 "tissue_at_pct_min": tis[lo],
                 "tpm_min": float(v.min()), "tpm_max": float(v.max()),
                 "tpm_median": float(v.median()),
                 "tissue_at_tpm_min": str(amin),
                 "pass_percentile": bool(pct.min() >= 60)}
    log("  %d 個組織｜組織內百分位 中位 %.1f、最低 %.1f（%s）"
        % (len(tis), np.median(pct), pct.min(), tis[lo]))
    log("  絕對 TPM 中位 %.2f、範圍 %.2f(%s)–%.2f"
        % (v.median(), v.min(), amin, v.max()))
    log("  ⚠ 不利證據：最低絕對量出現在 %s（%.2f TPM），"
        "若正常造血系本來就缺，則造血系不受保護" % (amin, v.min()))

    # ---------------- 判定 ----------------
    pd.DataFrame(rows).to_csv(f"{RES}/272_window.csv", index=False)
    gap = out["H1_scope"] != "no_lineage_gap"
    h2ok = any(r.get("passes") for r in h2.values())
    if not alive:
        call = "no_window_targets_pan_essential"
    elif not gap:
        call = "no_lineage_gap"
    elif h2ok:
        call = "window_supported"
    else:
        call = "gap_and_target_ok_but_no_lineage_level_dependency"
    out["verdict"] = {"call": call, "targets_with_window": alive,
                      "lineage_gap": out["H1_scope"],
                      "H2_any_passing": bool(h2ok)}
    json.dump(out, open(f"{RES}/272_window.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % call)
    log("→ results/272_window.json、272_window.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
