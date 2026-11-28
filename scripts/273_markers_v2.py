#!/usr/bin/env python
"""步驟 273：標記清單校正 v2 —— 用該豐度層內的標準化殘差。

規則來自 `results/273_PREREGISTRATION.md`（在跑之前提交，commit 016c633）。
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
TOPN, N_BINS = 200, 50
RIBO_PREFIX = ("RPL", "RPS", "MRPL", "MRPS", "EEF", "EIF")
POSCTL = "CCND1"
G0_MIN_R = 0.5
G1_MAX_RIBO = 0.05
H2_MAX_JACCARD = 0.33


def log(*a):
    print("[273]", *a, flush=True)


def is_ribo(g):
    return str(g).upper().startswith(RIBO_PREFIX)


def bins_and_resid(D, col):
    x = np.log10(D["abundance"].to_numpy() + 1e-9)
    y = D[col].to_numpy()
    q = np.quantile(x, np.linspace(0, 1, N_BINS + 1))
    q[0] -= 1e-9
    b = np.clip(np.digitize(x, q[1:-1]), 0, N_BINS - 1)
    cx, cy = [], []
    for k in range(N_BINS):
        m = b == k
        if m.sum() >= 5:
            cx.append(float(np.median(x[m])))
            cy.append(float(np.median(y[m])))
    resid = y - np.interp(x, cx, cy)
    sd = np.full(N_BINS, np.nan)
    for k in range(N_BINS):
        m = b == k
        if m.sum() >= 5:
            sd[k] = float(np.std(resid[m]))
    return b, resid, sd


def lists(D, col):
    b, resid, sd = bins_and_resid(D, col)
    per = sd[b]
    z = np.where(np.isfinite(per) & (per > 0), resid / per, np.nan)
    T = D.assign(bin=b, resid=resid, bin_sd=per, zresid=z)
    raw = T.nlargest(TOPN, col)
    zc = T.dropna(subset=["zresid"]).nlargest(TOPN, "zresid")
    inter = len(set(raw.gene) & set(zc.gene))
    return T, sd, raw, zc, dict(
        jaccard=inter / (2 * TOPN - inter), n_intersect=int(inter),
        ribo_frac_raw=float(raw.gene.map(is_ribo).mean()),
        ribo_frac_z=float(zc.gene.map(is_ribo).mean()))


def main():
    D = pd.read_csv(f"{RES}/248_gene_delta_vs_abundance.csv.gz")
    out = {"prereg": "results/273_PREREGISTRATION.md", "n_genes": int(len(D)),
           "top_n": TOPN, "n_bins": N_BINS, "set": "declare_own_19_samples"}
    T, sd, raw, zc, m = lists(D, "delta_real")
    _, sdn, rawn, zcn, mn = lists(D, "delta_null")

    # ---- G0 診斷前提：殘差標準差隨豐度增大 ----
    ok = np.isfinite(sd)
    r, p = spearmanr(np.where(ok)[0], sd[ok])
    out["G0_diagnosis"] = {"spearman_bin_vs_resid_sd": float(r), "p": float(p),
                           "n_bins_usable": int(ok.sum()),
                           "sd_first_bin": float(sd[ok][0]),
                           "sd_last_bin": float(sd[ok][-1]),
                           "rule": "Spearman > %.1f" % G0_MIN_R,
                           "pass": bool(r > G0_MIN_R)}
    log("G0 診斷前提：箱序號 vs 殘差標準差 Spearman = %+.3f（p=%.3g）｜"
        "最低箱 sd=%.5f、最高箱 sd=%.5f → %s"
        % (r, p, sd[ok][0], sd[ok][-1], "過" if r > G0_MIN_R else "**否**"))
    if not (r > G0_MIN_R):
        out["verdict"] = {"call": "VOID_diagnosis_wrong"}
        json.dump(out, open(f"{RES}/273_markers_v2.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_diagnosis_wrong ***")
        return 0

    # ---- G1 虛無守門 ----
    g1 = bool(mn["ribo_frac_z"] < G1_MAX_RIBO)
    out["G1_null_gate"] = {"ribo_frac_z_null": mn["ribo_frac_z"],
                           "jaccard_null": mn["jaccard"],
                           "rule": "< %.2f" % G1_MAX_RIBO, "pass": g1}
    log("G1 虛無守門：虛無的 z 校正清單核糖體比例 %.1f%%（門檻 <5%%）→ %s"
        % (mn["ribo_frac_z"] * 100, "過" if g1 else "**否**"))

    # ---- G2 陽性對照 ----
    g2 = bool(POSCTL in set(zc.gene))
    rk = int((T.zresid > T.loc[T.gene == POSCTL, "zresid"].iloc[0]).sum()) + 1
    out["G2_positive_control"] = {"gene": POSCTL, "rank_z": rk, "pass": g2}
    log("G2 陽性對照 `%s`：z 校正後排名 %d → %s" % (POSCTL, rk, "過" if g2 else "**否**"))
    if not (g1 and g2):
        out["verdict"] = {"call": "VOID_controls_failed"}
        json.dump(out, open(f"{RES}/273_markers_v2.json", "w"), indent=1,
                  ensure_ascii=False)
        log("\n*** 判定：VOID_controls_failed ***")
        return 0

    h2 = bool(m["jaccard"] < H2_MAX_JACCARD)
    out["H2_list_identity"] = {"jaccard": m["jaccard"],
                               "n_intersect": m["n_intersect"],
                               "jaccard_raw_resid_271": 0.444,
                               "rule": "< %.2f" % H2_MAX_JACCARD, "confirmed": h2}
    out["H3_list_character"] = {"ribo_frac_raw": m["ribo_frac_raw"],
                                "ribo_frac_z": m["ribo_frac_z"],
                                "ribo_frac_raw_resid_271": 0.235}
    log("\nH2′ 清單身分：Jaccard %.3f（271 的原始殘差版是 0.444，門檻 <0.33）→ %s"
        % (m["jaccard"], "過" if h2 else "否"))
    log("H3′ 清單性格：核糖體 %.1f%% → **%.1f%%**（271 的原始殘差版只降到 23.5%%）"
        % (m["ribo_frac_raw"] * 100, m["ribo_frac_z"] * 100))
    log("   z 校正後前 20 名：%s" % ", ".join(zc.gene.head(20).tolist()))

    rows = []
    for nm, L in [("raw", raw), ("z_corrected", zc)]:
        for i, g in enumerate(L.gene.tolist()):
            rows.append(dict(list=nm, rank=i + 1, gene=g, ribosomal=is_ribo(g)))
    pd.DataFrame(rows).to_csv(f"{RES}/273_markers_v2.csv", index=False)
    out["verdict"] = {"call": "z_correction_rewrites_list" if h2 else "partial",
                      "H2": h2,
                      "scope": "declare set only"}
    json.dump(out, open(f"{RES}/273_markers_v2.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
