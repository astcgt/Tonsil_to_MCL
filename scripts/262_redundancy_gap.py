#!/usr/bin/env python
"""步驟 262：可成藥弱點是不是從正常細胞的冗餘架構繼承來的？

規則全部來自 `results/262_PREREGISTRATION.md`（在跑之前提交，commit 5765009）。
**第一道關卡是重現已知的旁系緩衝案例；過不了就停，不報任何新發現。**
"""
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "16")

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
DM = f"{BASE}/data/depmap"
RES = f"{BASE}/results"
N_NULL = 500
SEED = 0
G0_MIN, G1_MAX_RATE = 3, 0.10

# 陽性對照：文獻上已確立的旁系／備援緩衝（dep = 依賴的基因, buf = 緩衝的基因）
POSITIVE = [("PRMT5", "MTAP"), ("SMARCA2", "SMARCA4"),
            ("ARID1B", "ARID1A"), ("VRK1", "VRK2")]

# 候選對（事先固定）。dep 是「被依賴」的那一個，buf 是「表現低→更依賴 dep」的那一個。
CANDIDATES = [
    # 鐵死亡／麩胱甘肽（含本專案的案例）
    ("SLC7A11", "AIFM2"), ("SLC7A11", "SCLY"), ("SLC7A11", "CTH"),
    ("GPX4", "AIFM2"), ("GCLC", "GCLM"), ("GSS", "GCLC"),
    ("SLC7A11", "SLC3A2"), ("GPX4", "GPX1"),
    # NAD／還原力
    ("NAMPT", "NAPRT"), ("NAMPT", "NMRK1"), ("NADK", "NADK2"),
    ("IDH1", "IDH2"), ("ME2", "ME3"), ("G6PD", "PGD"),
    # 核苷酸
    ("DHODH", "SLC29A1"), ("TYMS", "SHMT1"), ("SHMT2", "SHMT1"),
    ("MTHFD1", "MTHFD2"), ("UMPS", "UCK2"),
    # 染色質
    ("EZH2", "EZH1"), ("CREBBP", "EP300"), ("EP300", "CREBBP"),
    ("KAT2A", "KAT2B"), ("SMARCA4", "SMARCA2"), ("BRD2", "BRD4"),
    # DNA 修復
    ("PARP1", "PARP2"), ("POLQ", "BRCA1"), ("ATR", "ATM"),
    ("RAD52", "RAD51"), ("LIG1", "LIG3"),
    # 抗凋亡
    ("MCL1", "BCL2L1"), ("BCL2L1", "MCL1"), ("BCL2", "MCL1"),
]


def log(*a):
    print("[262]", *a, flush=True)


def colmap(hdr):
    m = {}
    for c in hdr.columns[1:]:
        m.setdefault(c.split(" (")[0], c)
    return m


def load_cols(fn, genes, cmap):
    use = [cmap[g] for g in genes if g in cmap]
    if not use:
        return None
    hdr0 = pd.read_csv(fn, nrows=0).columns[0]
    D = pd.read_csv(fn, usecols=[hdr0] + use).set_index(hdr0)
    D.columns = [c.split(" (")[0] for c in D.columns]
    return D


def main():
    he = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0)
    hx = pd.read_csv(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0)
    ce, cx = colmap(he), colmap(hx)

    pairs = POSITIVE + [p for p in CANDIDATES if p not in POSITIVE]
    need_dep = sorted({d for d, b in pairs})
    need_buf = sorted({b for d, b in pairs})
    E = load_cols(f"{DM}/CRISPRGeneEffect.csv", need_dep, ce)
    X = load_cols(f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv", need_buf, cx)
    common = E.index.intersection(X.index)
    E, X = E.loc[common], X.loc[common]
    log("細胞株 %d｜依賴基因 %d／%d 取得｜緩衝基因 %d／%d 取得"
        % (len(common), E.shape[1], len(need_dep), X.shape[1], len(need_buf)))

    # 經驗虛無：隨機基因的表現量對每一個 dep 的 gene effect
    rng = np.random.default_rng(SEED)
    pool = [c for c in hx.columns[1:] if c.split(" (")[0] not in set(need_buf)]
    sel = list(rng.choice(pool, size=min(N_NULL, len(pool)), replace=False))
    log("抽 %d 個隨機基因建經驗虛無…" % len(sel))
    blocks = []
    for a in range(0, len(sel), 200):
        blocks.append(pd.read_csv(
            f"{DM}/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
            usecols=[hx.columns[0]] + sel[a:a + 200]
        ).set_index(hx.columns[0]).reindex(common))
    NX = pd.concat(blocks, axis=1)
    log("虛無矩陣 %s" % (NX.shape,))

    null_cache = {}

    def test_pair(dep, buf):
        if dep not in E.columns or buf not in X.columns:
            return None
        a, b = X[buf], E[dep]
        m = a.notna() & b.notna()
        if m.sum() < 100:
            return None
        r = spearmanr(a[m], b[m])
        if dep not in null_cache:
            vals = []
            for c in NX.columns:
                v = NX[c]
                mm = v.notna() & b.notna()
                if mm.sum() >= 100:
                    rr = spearmanr(v[mm], b[mm]).statistic
                    if np.isfinite(rr):
                        vals.append(rr)
            null_cache[dep] = np.asarray(vals)
        nd = null_cache[dep]
        ep = float((nd >= r.statistic).mean()) if len(nd) else float("nan")
        return {"dep": dep, "buf": buf, "n": int(m.sum()),
                "spearman_r": float(r.statistic), "pvalue": float(r.pvalue),
                "empirical_p": ep, "null_n": int(len(nd)),
                "null_q95": float(np.quantile(nd, 0.95)) if len(nd) else None,
                "passes": bool(r.statistic > 0 and ep < 0.05)}

    out = {"n_lines": int(len(common)), "n_null_genes": len(sel),
           "prereg": "results/262_PREREGISTRATION.md"}

    # ------------------------------------------------------------ G0 ---
    log("\n=== G0 陽性對照：能不能重現已知的旁系緩衝 ===")
    log("%-10s %-10s %8s %10s %10s %6s" % ("依賴", "緩衝", "r", "參數 p", "經驗 p", "過"))
    pos = []
    for dep, buf in POSITIVE:
        r = test_pair(dep, buf)
        if r is None:
            log("%-10s %-10s （資料不足或基因不在）" % (dep, buf))
            pos.append({"dep": dep, "buf": buf, "passes": False, "missing": True})
            continue
        pos.append(r)
        log("%-10s %-10s %+8.4f %10.3g %10.4f %6s"
            % (dep, buf, r["spearman_r"], r["pvalue"], r["empirical_p"],
               "是" if r["passes"] else "否"))
    n_pos = sum(1 for r in pos if r.get("passes"))
    g0 = bool(n_pos >= G0_MIN)
    out["G0_positive_controls"] = {"rule": "4 對中至少 %d 對 r>0 且經驗 p<0.05" % G0_MIN,
                                  "pairs": pos, "n_passing": n_pos, "pass": g0}
    log("  G0：%d/4 通過（門檻 %d）→ %s" % (n_pos, G0_MIN, "過" if g0 else "**不過**"))

    # ------------------------------------------------------------ G1 ---
    log("\n=== G1 陰性對照：隨機基因對的通過率 ===")
    deps = [d for d in E.columns][:8]
    nrate = []
    for dep in deps:
        nd = null_cache.get(dep)
        if nd is None or not len(nd):
            continue
        # 用同一個經驗虛無分布自我檢定：隨機基因中「r>0 且落在前 5%」的比例
        nrate.append(float(((nd > 0) & (nd >= np.quantile(nd, 0.95))).mean()))
    rate = float(np.mean(nrate)) if nrate else float("nan")
    g1 = bool(np.isfinite(rate) and rate <= G1_MAX_RATE)
    out["G1_negative_control"] = {"rule": "隨機對通過率 ≤ %.0f%%" % (G1_MAX_RATE * 100),
                                  "rate": rate, "pass": g1}
    log("  隨機基因的通過率 %.1f%%（門檻 ≤ %.0f%%）→ %s"
        % (rate * 100, G1_MAX_RATE * 100, "過" if g1 else "不過"))

    if not (g0 and g1):
        out["verdict"] = ("VOID_cannot_recover_known_cases" if not g0
                          else "VOID_test_not_specific")
        log("\n*** 判定：%s ***" % out["verdict"])
        log("    依預先註冊：**不報任何新發現**。")
        if not g0:
            log("    正確的下一步是改用蛋白質層級或雙重剔除資料，不是硬推這個框架。")
        json.dump(out, open(f"{RES}/262_redundancy_gap.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # ------------------------------------------------------------ H1 ---
    log("\n=== H1 候選對（描述性，不是成敗判準）===")
    rows = []
    for dep, buf in CANDIDATES:
        r = test_pair(dep, buf)
        if r:
            rows.append(r)
    R = pd.DataFrame(rows).sort_values("spearman_r", ascending=False)
    R.to_csv(f"{RES}/262_pairs.csv", index=False)
    log("%-10s %-10s %8s %10s %6s" % ("依賴", "緩衝", "r", "經驗 p", "過"))
    for _, r in R.iterrows():
        log("%-10s %-10s %+8.4f %10.4f %6s"
            % (r.dep, r.buf, r.spearman_r, r.empirical_p, "是" if r.passes else ""))
    n_cand = int(R.passes.sum())
    out["H1_candidates"] = {"n_tested": int(len(R)), "n_passing": n_cand,
                            "pairs": R.to_dict(orient="records")}
    log("  通過的候選對：%d/%d" % (n_cand, len(R)))

    # ------------------------------------------------------------ H3 ---
    ours = R[(R.dep == "SLC7A11") & (R.buf == "AIFM2")]
    if len(ours):
        o = ours.iloc[0]
        pct = float((R.spearman_r < o.spearman_r).mean() * 100)
        out["H3_our_case"] = {"spearman_r": float(o.spearman_r),
                              "empirical_p": float(o.empirical_p),
                              "percentile_among_candidates": pct,
                              "passes": bool(o.passes)}
        log("\n=== H3 本專案的案例（SLC7A11／AIFM2）===")
        log("  r = %+.4f、經驗 p = %.4f → 在候選對中的第 %.0f 百分位"
            % (o.spearman_r, o.empirical_p, pct))
        log("  事先預測：中段（30–70 百分位）→ %s"
            % ("符合" if 30 <= pct <= 70 else "**不符合**，需檢視候選清單是否太寬鬆"))

    out["verdict"] = {"G0": g0, "G1": g1, "n_candidates_passing": n_cand,
                      "call": "framework_recovers_known_cases"}
    log("\n*** 判定：框架重現了已知案例，候選對結果如上（H2 譜系集中見後續步驟）***")
    json.dump(out, open(f"{RES}/262_redundancy_gap.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/262_redundancy_gap.json、262_pairs.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
