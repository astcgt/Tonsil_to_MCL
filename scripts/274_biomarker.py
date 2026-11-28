#!/usr/bin/env python
"""步驟 274：`AIFM2` 是不是 `GPX4` 依賴性的生物標記 —— 在保留集上檢定。

規則來自 `results/274_PREREGISTRATION.md`（在跑之前提交，commit 016c633）。
方向事先寫對：**正相關**（`AIFM2` 低 → gene effect 更負 → 更依賴）。
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
DM = f"{BASE}/data/depmap"
RES = f"{BASE}/results"
BUF, DEP = "AIFM2", "GPX4"
N_NULL, N_BOOT = 500, 1000
G0_MIN_IQR = 0.20
G1_TOP_FRAC = 0.05
B_DIS = ["Mature B-Cell Neoplasms", "B-Lymphoblastic Leukemia/Lymphoma",
         "Non-Hodgkin Lymphoma", "Hodgkin Lymphoma"]
T_DIS = ["Mature T and NK Neoplasms", "T-Lymphoblastic Leukemia/Lymphoma"]


def log(*a):
    print("[274]", *a, flush=True)


def colmap(hdr):
    m = {}
    for c in hdr.columns[1:]:
        m.setdefault(c.split(" (")[0], c)
    return m


def load_cols(fn, genes, cmap):
    use, seen = [], set()
    for g in genes:
        c = cmap.get(g)
        if c and c not in seen:
            seen.add(c)
            use.append(c)
    k = pd.read_csv(fn, nrows=0).columns[0]
    D = pd.read_csv(fn, usecols=[k] + use).set_index(k)
    D.columns = [c.split(" (")[0] for c in D.columns]
    return D


def boot_ci(x, y, rng):
    n, rs = len(x), []
    for _ in range(N_BOOT):
        i = rng.integers(0, n, n)
        if len(np.unique(y[i])) < 3:
            continue
        rs.append(spearmanr(x[i], y[i]).statistic)
    rs = np.asarray([v for v in rs if np.isfinite(v)])
    if len(rs) < 100:
        return None, None
    return float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))


def main():
    rng = np.random.default_rng(0)
    M = pd.read_csv(f"{DM}/Model.csv", low_memory=False)
    M = M[M.OncotreePrimaryDisease != "Non-Cancerous"].set_index("ModelID")
    hx = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0)
    he = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0)
    cx, ce = colmap(hx), colmap(he)
    pool = sorted(set(cx) - {BUF})
    nullg = list(rng.choice(pool, size=N_NULL, replace=False))
    X = load_cols(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                  [BUF] + nullg, cx)
    E = load_cols(f"{DM}/CRISPRGeneEffect.csv", [DEP], ce)
    ids = sorted(set(X.index) & set(E.index))
    X, E = X.loc[ids], E.loc[ids]
    dis = M.reindex(ids).OncotreePrimaryDisease
    lin = M.reindex(ids).OncotreeLineage
    sets = {
        "declare_B": dis.isin(B_DIS).to_numpy(),
        "heldout_A_nonheme": (~lin.isin(["Lymphoid", "Myeloid"]) & lin.notna()).to_numpy(),
        "heldout_B_heme_nonB": ((lin == "Myeloid")
                                | dis.isin(T_DIS)).to_numpy(),
    }
    log("共同細胞株 %d｜宣告集 B %d｜保留集 A 非造血 %d｜保留集 B 造血非 B %d"
        % (len(ids), *[int(v.sum()) for v in sets.values()]))

    out = {"prereg": "results/274_PREREGISTRATION.md", "buffer": BUF,
           "dependency": DEP, "n_null_genes": N_NULL,
           "direction": "positive Spearman = AIFM2 低則 GPX4 依賴性強",
           "sets": {}}
    rows = []
    for nm, mk in sets.items():
        d = pd.DataFrame({"buf": X.loc[mk, BUF], "eff": E.loc[mk, DEP]}).dropna()
        rec = {"n": int(len(d))}
        if len(d) < 30:
            rec.update(underpowered=True, reason="n < 30")
            out["sets"][nm] = rec
            log("\n=== %s：n=%d < 30 → 檢定力不足" % (nm, len(d)))
            continue
        iqr = float(d.eff.quantile(0.75) - d.eff.quantile(0.25))
        rec["gpx4_effect_iqr"] = iqr
        rec["G0_pass"] = bool(iqr >= G0_MIN_IQR)
        r, p2 = spearmanr(d.buf, d.eff)
        p1 = p2 / 2 if r > 0 else 1 - p2 / 2          # 單側（正向）
        lo, hi = boot_ci(d.buf.to_numpy(), d.eff.to_numpy(), rng)
        rec.update(spearman_r=float(r), p_one_sided=float(p1),
                   ci95=[lo, hi], positive_and_sig=bool(r > 0 and p1 < 0.05))
        log("\n=== %s（n=%d）===" % (nm, len(d)))
        log("  G0 `%s` gene effect IQR = %.3f（門檻 ≥%.2f）→ %s"
            % (DEP, iqr, G0_MIN_IQR, "過" if rec["G0_pass"] else "**否，檢定力不足**"))
        log("  Spearman r = %+.3f｜單側 p = %.4g｜95%% CI [%s, %s]"
            % (r, p1, "%.3f" % lo if lo is not None else "NA",
               "%.3f" % hi if hi is not None else "NA"))
        # ---- G1 基因層級虛無 ----
        stats = []
        for g in nullg:
            v = pd.DataFrame({"a": X.loc[mk, g], "e": E.loc[mk, DEP]}).dropna()
            if len(v) < 30 or v.a.nunique() < 5:
                continue
            s = spearmanr(v.a, v.e).statistic
            if np.isfinite(s):
                stats.append(s)
        stats = np.asarray(stats)
        if len(stats) >= 100:
            pctl = float((stats < r).mean() * 100)
            rec.update(null_n=int(len(stats)), percentile_among_random=pctl,
                       G1_pass=bool(pctl >= 100 * (1 - G1_TOP_FRAC)))
            log("  G1 基因層級虛無：%d 個隨機基因中 `%s` 落在第 %.1f 百分位"
                "（需 ≥ %.0f）→ %s"
                % (len(stats), BUF, pctl, 100 * (1 - G1_TOP_FRAC),
                   "過" if rec["G1_pass"] else "**否，不比隨機基因特別**"))
        else:
            rec.update(null_n=int(len(stats)), G1_pass=None)
            log("  G1 虛無樣本不足（%d）→ 無法判" % len(stats))
        out["sets"][nm] = rec
        rows.append(dict(set=nm, n=rec["n"], r=rec.get("spearman_r"),
                         p_one_sided=rec.get("p_one_sided"),
                         percentile_among_random=rec.get("percentile_among_random"),
                         G0=rec.get("G0_pass"), G1=rec.get("G1_pass")))

    A = out["sets"].get("heldout_A_nonheme", {})
    h1 = bool(A.get("G0_pass") and A.get("G1_pass") and A.get("positive_and_sig"))
    B = out["sets"].get("heldout_B_heme_nonB", {})
    h2 = bool(B.get("G0_pass") and B.get("G1_pass") and B.get("positive_and_sig"))
    if A.get("G1_pass") is False:
        call = "correlation_exists_but_not_specific"
    elif h1 and h2:
        call = "biomarker_replicates_both_heldout"
    elif h1:
        call = "biomarker_replicates_heldout_A"
    else:
        call = "no_replication_on_heldout"
    out["verdict"] = {"call": call, "H1_heldout_A": h1, "H2_heldout_B": h2}
    pd.DataFrame(rows).to_csv(f"{RES}/274_biomarker.csv", index=False)
    json.dump(out, open(f"{RES}/274_biomarker.json", "w"), indent=1,
              ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % call)
    log("→ results/274_biomarker.json、274_biomarker.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
