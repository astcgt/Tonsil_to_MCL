#!/usr/bin/env python
"""步驟 271：豐度傾斜會不會改寫標記基因清單。

規則來自 `results/271_PREREGISTRATION.md`（在跑之前提交，commit e0329a6）。
零新運算 —— 只用步驟 248 已產出的逐基因表。
"""
import json
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
TOPN = 200
N_BINS = 50
RIBO_PREFIX = ("RPL", "RPS", "MRPL", "MRPS", "EEF", "EIF")
POSCTL = "CCND1"          # 外部固定：t(11;14) 是 MCL 的定義性事件
H1_MIN_EXPLAINED = 0.50
H2_MAX_JACCARD = 0.33
G0_MIN_RIBO_RATIO = 2.0


def log(*a):
    print("[271]", *a, flush=True)


def is_ribo(g):
    return str(g).upper().startswith(RIBO_PREFIX)


def correct(D, col):
    """傾斜校正：50 個等頻豐度分箱的 delta 中位數 → log10 豐度上線性內插 → 取殘差。"""
    x = np.log10(D["abundance"].to_numpy() + 1e-9)
    y = D[col].to_numpy()
    q = np.quantile(x, np.linspace(0, 1, N_BINS + 1))
    q[0] -= 1e-9
    b = np.clip(np.digitize(x, q[1:-1]), 0, N_BINS - 1)
    cx, cy, sd = [], [], np.zeros(N_BINS)
    for k in range(N_BINS):
        m = b == k
        if m.sum() < 5:
            continue
        cx.append(float(np.median(x[m])))
        cy.append(float(np.median(y[m])))
    fit = np.interp(x, cx, cy)
    resid = y - fit
    for k in range(N_BINS):
        m = b == k
        sd[k] = float(np.std(resid[m])) if m.sum() >= 5 else np.nan
    return resid, fit, sd[b]


def run(D, col, tag):
    resid, fit, rsd = correct(D, col)
    T = D.assign(fit=fit, resid=resid, resid_sd=rsd)
    raw = T.nlargest(TOPN, col)
    cor = T.nlargest(TOPN, "resid")
    explained = float((raw.resid.abs() < raw.resid_sd).mean())
    inter = len(set(raw.gene) & set(cor.gene))
    jac = inter / (2 * TOPN - inter)
    r_raw = float(raw.gene.map(is_ribo).mean())
    r_cor = float(cor.gene.map(is_ribo).mean())
    log("  %-10s 前%d名中「被傾斜解釋掉」%.1f%%｜Jaccard %.3f（交集 %d）"
        "｜核糖體 %.1f%% → %.1f%%"
        % (tag, TOPN, explained * 100, jac, inter, r_raw * 100, r_cor * 100))
    return dict(frac_explained_by_tilt=explained, jaccard=jac,
                n_intersect=int(inter), ribo_frac_raw=r_raw,
                ribo_frac_corrected=r_cor,
                top_raw=raw.gene.tolist(), top_corrected=cor.gene.tolist(),
                posctl_in_raw=bool(POSCTL in set(raw.gene)),
                posctl_in_corrected=bool(POSCTL in set(cor.gene))), T


def main():
    D = pd.read_csv(f"{RES}/248_gene_delta_vs_abundance.csv.gz")
    log("逐基因表：%d 個基因｜欄 %s" % (len(D), list(D.columns)))
    out = {"prereg": "results/271_PREREGISTRATION.md", "n_genes": int(len(D)),
           "top_n": TOPN, "n_bins": N_BINS, "set": "declare_own_19_samples"}

    log("\n=== 真實對比（惡性 vs 非惡性）===")
    real, T = run(D, "delta_real", "delta_real")
    log("=== 虛無守門（同一群惡性細胞隨機半切）===")
    null, _ = run(D, "delta_null", "delta_null")
    out["real"] = {k: v for k, v in real.items() if not k.startswith("top_")}
    out["null"] = {k: v for k, v in null.items() if not k.startswith("top_")}

    # ---- G0 虛無守門 ----
    rr, rn = real["ribo_frac_raw"], null["ribo_frac_raw"]
    ratio = (rr / rn) if rn > 0 else float("inf")
    g0 = bool(ratio >= G0_MIN_RIBO_RATIO)
    out["G0_null_gate"] = {"ribo_frac_real": rr, "ribo_frac_null": rn,
                           "ratio": ratio if np.isfinite(ratio) else None,
                           "rule": "真實/虛無的核糖體比例 ≥ %.1f" % G0_MIN_RIBO_RATIO,
                           "pass": g0}
    log("\nG0 核糖體比例 真實 %.1f%% vs 虛無 %.1f%%（比值 %s）→ %s"
        % (rr * 100, rn * 100, ("%.1f" % ratio) if np.isfinite(ratio) else "∞",
           "過" if g0 else "**否**"))
    if not g0:
        out["verdict"] = {"call": "VOID_statistic_creates_list"}
        json.dump(out, open(f"{RES}/271_marker_lists.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_statistic_creates_list ***")
        return 0

    # ---- G1 校正不得毀掉真訊號 ----
    g1 = bool(real["posctl_in_raw"] and real["posctl_in_corrected"])
    rank_raw = int((T.delta_real > T.loc[T.gene == POSCTL, "delta_real"].iloc[0]).sum()) + 1
    rank_cor = int((T.resid > T.loc[T.gene == POSCTL, "resid"].iloc[0]).sum()) + 1
    out["G1_positive_control"] = {"gene": POSCTL, "in_raw_top": real["posctl_in_raw"],
                                  "in_corrected_top": real["posctl_in_corrected"],
                                  "rank_raw": rank_raw, "rank_corrected": rank_cor,
                                  "pass": g1}
    log("G1 陽性對照 `%s`：校正前排名 %d、校正後排名 %d → %s"
        % (POSCTL, rank_raw, rank_cor, "過" if g1 else "**否（校正過度）**"))
    if not g1:
        out["verdict"] = {"call": "VOID_correction_destroys_signal"}
        json.dump(out, open(f"{RES}/271_marker_lists.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_correction_destroys_signal ***")
        return 0

    # ---- H1 / H2 / H3 ----
    h1 = bool(real["frac_explained_by_tilt"] >= H1_MIN_EXPLAINED)
    h2 = bool(real["jaccard"] < H2_MAX_JACCARD)
    out["H1_list_composition"] = {"frac_explained": real["frac_explained_by_tilt"],
                                  "rule": "≥ %.2f" % H1_MIN_EXPLAINED, "confirmed": h1}
    out["H2_list_identity"] = {"jaccard": real["jaccard"],
                               "rule": "< %.2f" % H2_MAX_JACCARD, "confirmed": h2}
    out["H3_list_character"] = {"ribo_frac_raw": real["ribo_frac_raw"],
                                "ribo_frac_corrected": real["ribo_frac_corrected"]}
    log("\nH1 清單組成：%.1f%% 被傾斜解釋掉（門檻 ≥50%%）→ %s"
        % (real["frac_explained_by_tilt"] * 100, "過" if h1 else "否"))
    log("H2 清單身分：Jaccard %.3f（門檻 < 0.33）→ %s" % (real["jaccard"],
                                                        "過" if h2 else "否"))
    log("H3 清單性格：核糖體／轉譯基因 %.1f%% → %.1f%%"
        % (real["ribo_frac_raw"] * 100, real["ribo_frac_corrected"] * 100))

    rows = []
    for nm, lst in [("raw", real["top_raw"]), ("corrected", real["top_corrected"])]:
        for i, g in enumerate(lst):
            rows.append(dict(list=nm, rank=i + 1, gene=g, ribosomal=is_ribo(g)))
    pd.DataFrame(rows).to_csv(f"{RES}/271_marker_lists.csv", index=False)

    call = ("tilt_rewrites_marker_lists" if (h1 and h2)
            else "partial" if (h1 or h2) else "tilt_does_not_rewrite_lists")
    out["verdict"] = {"call": call, "H1": h1, "H2": h2,
                      "scope": "declare set only —— 普遍性需在步驟 256 的 20 個保留集另行註冊後重跑"}
    json.dump(out, open(f"{RES}/271_marker_lists.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % call)
    log("→ results/271_marker_lists.json、271_marker_lists.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
