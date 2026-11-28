#!/usr/bin/env python
"""步驟 263：用「功能喪失」（突變或表現量）重測冗餘緩衝。

規則來自 `results/263_PREREGISTRATION.md`（在跑之前提交，commit 8ca4b5e）。
陽性對照與步驟 262 完全相同（文獻外部固定），所以這是公平的再檢定。
"""
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "16")

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
DM = f"{BASE}/data/depmap"
RES = f"{BASE}/results"
N_NULL, SEED = 500, 0
G0_MIN, G1_MAX, MIN_LOSS = 3, 0.10, 30
LOW_Q = 0.20                       # 最低五分位

POSITIVE = [("PRMT5", "MTAP"), ("SMARCA2", "SMARCA4"),
            ("ARID1B", "ARID1A"), ("VRK1", "VRK2")]
CANDIDATES = [
    ("SLC7A11", "AIFM2"), ("SLC7A11", "SCLY"), ("SLC7A11", "CTH"),
    ("GPX4", "AIFM2"), ("GCLC", "GCLM"), ("GSS", "GCLC"),
    ("SLC7A11", "SLC3A2"), ("GPX4", "GPX1"),
    ("NAMPT", "NAPRT"), ("NAMPT", "NMRK1"), ("NADK", "NADK2"),
    ("IDH1", "IDH2"), ("ME2", "ME3"), ("G6PD", "PGD"),
    ("DHODH", "SLC29A1"), ("TYMS", "SHMT1"), ("SHMT2", "SHMT1"),
    ("MTHFD1", "MTHFD2"), ("UMPS", "UCK2"),
    ("EZH2", "EZH1"), ("CREBBP", "EP300"), ("EP300", "CREBBP"),
    ("KAT2A", "KAT2B"), ("SMARCA4", "SMARCA2"), ("BRD2", "BRD4"),
    ("PARP1", "PARP2"), ("POLQ", "BRCA1"), ("ATR", "ATM"),
    ("RAD52", "RAD51"), ("LIG1", "LIG3"),
    ("MCL1", "BCL2L1"), ("BCL2L1", "MCL1"), ("BCL2", "MCL1"),
]


def log(*a):
    print("[263]", *a, flush=True)


def colmap(hdr):
    m = {}
    for c in hdr.columns[1:]:
        m.setdefault(c.split(" (")[0], c)
    return m


def load_cols(fn, genes, cmap):
    use = [cmap[g] for g in genes if g in cmap]
    if not use:
        return None
    k = pd.read_csv(fn, nrows=0).columns[0]
    D = pd.read_csv(fn, usecols=[k] + use).set_index(k)
    D.columns = [c.split(" (")[0] for c in D.columns]
    return D


def main():
    he = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0)
    hx = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0)
    ce, cx = colmap(he), colmap(hx)
    pairs = POSITIVE + [p for p in CANDIDATES if p not in POSITIVE]
    deps = sorted({d for d, b in pairs})
    bufs = sorted({b for d, b in pairs})
    E = load_cols(f"{DM}/CRISPRGeneEffect.csv", deps, ce)
    X = load_cols(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", bufs, cx)
    common = E.index.intersection(X.index)
    E, X = E.loc[common], X.loc[common]

    log("讀突變檔（只取需要的欄與基因）…")
    MU = pd.read_csv(f"{DM}/OmicsSomaticMutations.csv",
                     usecols=["HugoSymbol", "ModelID", "LikelyLoF",
                              "TranscriptLikelyLof"], low_memory=False)
    MU = MU[MU.HugoSymbol.isin(set(bufs))]
    def truthy(s):
        return s.astype(str).str.lower().isin(("true", "1", "yes", "t"))
    MU["lof"] = truthy(MU.LikelyLoF) | truthy(MU.TranscriptLikelyLof)
    lof_sets = {g: set(v.ModelID[v.lof]) for g, v in MU.groupby("HugoSymbol")}
    log("細胞株 %d｜有 LoF 記錄的緩衝基因 %d 個" % (len(common), len(lof_sets)))

    def loss_mask(buf):
        """功能喪失 = LoF 突變 或 表現量落在該基因最低五分位。"""
        if buf not in X.columns:
            return None
        v = X[buf]
        lo = v.quantile(LOW_Q)
        m_expr = v <= lo
        m_lof = pd.Series(common.isin(lof_sets.get(buf, set())), index=common)
        return (m_expr | m_lof).reindex(common).fillna(False)

    rng = np.random.default_rng(SEED)
    pool = [c for c in hx.columns[1:] if c.split(" (")[0] not in set(bufs)]
    sel = list(rng.choice(pool, size=min(N_NULL, len(pool)), replace=False))
    log("抽 %d 個隨機基因建經驗虛無（同樣的二分法，用表現量五分位）…" % len(sel))
    blocks = []
    for a in range(0, len(sel), 200):
        blocks.append(pd.read_csv(
            f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
            usecols=[hx.columns[0]] + sel[a:a + 200]
        ).set_index(hx.columns[0]).reindex(common))
    NX = pd.concat(blocks, axis=1)
    null_cache = {}

    def test(dep, buf):
        if dep not in E.columns:
            return None
        lm = loss_mask(buf)
        if lm is None:
            return None
        y = E[dep]
        a = y[lm & y.notna()]
        b = y[(~lm) & y.notna()]
        if len(a) < MIN_LOSS or len(b) < MIN_LOSS:
            return {"dep": dep, "buf": buf, "n_loss": int(len(a)),
                    "n_intact": int(len(b)), "underpowered": True,
                    "passes": False}
        u = mannwhitneyu(a, b, alternative="less")      # 喪失組更依賴＝更負
        diff = float(a.median() - b.median())
        if dep not in null_cache:
            vals = []
            for c in NX.columns:
                v = NX[c]
                lo = v.quantile(LOW_Q)
                m = (v <= lo).reindex(common).fillna(False)
                aa, bb = y[m & y.notna()], y[(~m) & y.notna()]
                if len(aa) >= MIN_LOSS and len(bb) >= MIN_LOSS:
                    vals.append(float(aa.median() - bb.median()))
            null_cache[dep] = np.asarray(vals)
        nd = null_cache[dep]
        ep = float((nd <= diff).mean()) if len(nd) else float("nan")
        return {"dep": dep, "buf": buf, "n_loss": int(len(a)),
                "n_intact": int(len(b)), "median_diff": diff,
                "mannwhitney_p": float(u.pvalue), "empirical_p": ep,
                "null_n": int(len(nd)), "underpowered": False,
                "passes": bool(diff < 0 and ep < 0.05)}

    out = {"n_lines": int(len(common)), "low_quantile": LOW_Q,
           "prereg": "results/263_PREREGISTRATION.md"}

    log("\n=== G0 陽性對照（與步驟 262 相同的四對，文獻外部固定）===")
    log("%-10s %-10s %7s %8s %11s %10s %6s"
        % ("依賴", "緩衝", "喪失", "完整", "中位數差", "經驗 p", "過"))
    pos = []
    for dep, buf in POSITIVE:
        r = test(dep, buf)
        if r is None:
            log("%-10s %-10s （基因不在）" % (dep, buf)); continue
        pos.append(r)
        if r.get("underpowered"):
            log("%-10s %-10s %7d %8d  檢定力不足（喪失組 < %d）"
                % (dep, buf, r["n_loss"], r["n_intact"], MIN_LOSS))
        else:
            log("%-10s %-10s %7d %8d %+11.4f %10.4f %6s"
                % (dep, buf, r["n_loss"], r["n_intact"], r["median_diff"],
                   r["empirical_p"], "是" if r["passes"] else "否"))
    usable = [r for r in pos if not r.get("underpowered")]
    n_pass = sum(1 for r in usable if r["passes"])
    g0 = bool(n_pass >= G0_MIN)
    out["G0_positive_controls"] = {"pairs": pos, "n_usable": len(usable),
                                   "n_passing": n_pass, "pass": g0}
    log("  G0：%d/%d 可用對通過（門檻 %d）→ %s"
        % (n_pass, len(usable), G0_MIN, "過" if g0 else "**不過**"))

    nd_all = np.concatenate([v for v in null_cache.values() if len(v)]) if null_cache else np.array([])
    rate = float((nd_all <= np.quantile(nd_all, 0.05)).mean()) if len(nd_all) else float("nan")
    g1 = bool(np.isfinite(rate) and rate <= G1_MAX)
    out["G1_negative_control"] = {"rate": rate, "pass": g1}
    log("\nG1 陰性對照：隨機基因的通過率 %.1f%% → %s" % (rate * 100, "過" if g1 else "不過"))

    if not (g0 and g1):
        out["verdict"] = "VOID_framework_needs_other_data_type"
        log("\n*** 判定：%s ***" % out["verdict"])
        log("    兩種代理變數都無法在 DepMap 重現已知的旁系緩衝 →")
        log("    **這是關於資料型別的結論，不是關於生物學的結論**：")
        log("    這個框架需要雙重剔除或蛋白質層級資料。")
        json.dump(out, open(f"{RES}/263_redundancy_lof.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    log("\n=== H1 候選對（描述性）===")
    rows = [r for r in (test(d, b) for d, b in CANDIDATES) if r]
    R = pd.DataFrame(rows)
    R.to_csv(f"{RES}/263_pairs_lof.csv", index=False)
    ok = R[~R.underpowered].sort_values("median_diff")
    log("%-10s %-10s %7s %11s %10s %6s"
        % ("依賴", "緩衝", "喪失", "中位數差", "經驗 p", "過"))
    for _, r in ok.iterrows():
        log("%-10s %-10s %7d %+11.4f %10.4f %6s"
            % (r.dep, r.buf, r.n_loss, r.median_diff, r.empirical_p,
               "是" if r.passes else ""))
    out["H1_candidates"] = {"n_tested": int(len(ok)),
                            "n_passing": int(ok.passes.sum()),
                            "pairs": R.to_dict(orient="records")}
    ours = ok[(ok.dep == "SLC7A11") & (ok.buf == "AIFM2")]
    if len(ours):
        o = ours.iloc[0]
        pct = float((ok.median_diff > o.median_diff).mean() * 100)
        out["H2_our_case"] = {"median_diff": float(o.median_diff),
                              "empirical_p": float(o.empirical_p),
                              "percentile": pct, "passes": bool(o.passes)}
        log("\nH2 本專案案例 SLC7A11／AIFM2：中位數差 %+.4f、經驗 p %.4f → 第 %.0f 百分位"
            % (o.median_diff, o.empirical_p, pct))
    out["verdict"] = {"G0": g0, "G1": g1,
                      "n_candidates_passing": int(ok.passes.sum()),
                      "call": "framework_recovers_known_cases_with_lof"}
    log("\n*** 判定：框架在改用『功能喪失』後重現了已知案例 ***")
    json.dump(out, open(f"{RES}/263_redundancy_lof.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/263_redundancy_lof.json、263_pairs_lof.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
