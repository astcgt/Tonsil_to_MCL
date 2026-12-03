#!/usr/bin/env python
"""步驟 347：腫瘤多開的 AP-1／MARE 位點，是不是正常 B 細胞一活化就會開的那些？

預先註冊：results/347_PREREGISTRATION.md（commit 2e7f2d6）。
外部對照：Calderon et al. 2019 Nat Genet（PMC6858557），週邊血 B 細胞，
anti-IgG/IgM F(ab')2 ＋ IL-4 刺激 24 小時；GEO GSE118189（ATAC）、GSE118165（RNA）。

用法：env/tonsilmcl/bin/python -I scripts/347_activation_control.py
輸出：results/347_activation_control.json
"""
import gzip
import importlib.util
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import binom, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.dirname(HERE)
EXT = f"{B}/data/external/calderon2019"
PROC = f"{B}/data/processed"
RES = f"{B}/results"
OUT = f"{RES}/347_activation_control.json"

NAIVE_DONORS = ("1001", "1002", "1003")
WIN = 250            # 轉換後中點 ±250 bp
SHIFT = 50_000       # L1 的平移對照
UP_LFC, DOWN_LFC = 1.0, -1.0
N_SCORE = 1000
N_NULL = 500
ALPHA = 0.05 / 4     # 四層 Bonferroni
BINS = [-np.inf, -1, 0, 1, 2, np.inf]
BIN_NAMES = ["<=-1", "(-1,0]", "(0,1)", "[1,2)", ">=2"]


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ 純函數（gatetest 會呼叫）
def parse_chain(path):
    """回傳 list of (score, tName, tStart, tEnd, qName, qStrand, qSize, blocks[t0, t1, q0])。"""
    chains, cur, blocks, t, q = [], None, [], 0, 0
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                if cur is not None:
                    chains.append(cur + (np.array(blocks, dtype=np.int64).reshape(-1, 3),))
                score, tName, tSize, tStr, tStart, tEnd, qName, qSize, qStr, qStart, qEnd = \
                    float(p[1]), p[2], int(p[3]), p[4], int(p[5]), int(p[6]), p[7], int(p[8]), p[9], int(p[10]), int(p[11])
                cur, blocks, t, q = (score, tName, tStart, tEnd, qName, qStr, qSize), [], tStart, qStart
            else:
                size = int(p[0])
                blocks.append((t, t + size, q))
                if len(p) == 3:
                    t += size + int(p[1])
                    q += size + int(p[2])
    if cur is not None:
        chains.append(cur + (np.array(blocks, dtype=np.int64).reshape(-1, 3),))
    chains.sort(key=lambda c: -c[0])
    return chains


def lift_points(chains, chrom, pos):
    """把 hg19 的點（0 起算）轉到 hg38；高分 chain 優先。轉不過 → (None, -1)。"""
    chrom = np.asarray(chrom)
    pos = np.asarray(pos, dtype=np.int64)
    out_c = np.array([None] * len(pos), dtype=object)
    out_p = np.full(len(pos), -1, dtype=np.int64)
    done = np.zeros(len(pos), bool)
    by_chr = {c: np.flatnonzero(chrom == c) for c in np.unique(chrom)}
    for score, tName, tStart, tEnd, qName, qStr, qSize, bl in chains:
        idx = by_chr.get(tName)
        if idx is None or len(bl) == 0:
            continue
        sel = idx[(~done[idx]) & (pos[idx] >= tStart) & (pos[idx] < tEnd)]
        if len(sel) == 0:
            continue
        k = np.searchsorted(bl[:, 0], pos[sel], side="right") - 1
        ok = (k >= 0) & (pos[sel] < bl[np.maximum(k, 0), 1])
        s, k = sel[ok], k[ok]
        qp = bl[k, 2] + (pos[s] - bl[k, 0])
        if qStr == "-":
            qp = qSize - 1 - qp
        out_c[s] = qName
        out_p[s] = qp
        done[s] = True
    return out_c, out_p


def overlap_map(atlas, chrom, mid, win=WIN):
    """每個 Calderon 點（已轉 hg38）→ 與它 ±win 重疊的圖譜 peak 列號清單。回傳 (cal_idx, atlas_row) 兩欄陣列。"""
    pairs_c, pairs_a = [], []
    for c, g in atlas.groupby("chrom", sort=False):
        g = g.sort_values("start")   # 圖譜 peak 在同一染色體內互不重疊，排序後 end 也單調
        rows = g.index.values
        st, en = g.start.values, g.end.values
        sel = np.flatnonzero(chrom == c)
        if len(sel) == 0:
            continue
        lo = np.searchsorted(en, mid[sel] - win, side="right")   # 第一個 end > mid-win
        hi = np.searchsorted(st, mid[sel] + win, side="left")    # 第一個 start >= mid+win
        for i, a, b in zip(sel, lo, hi):
            for r in range(a, b):
                pairs_c.append(i)
                pairs_a.append(rows[r])
    return np.array(pairs_c, dtype=np.int64), np.array(pairs_a, dtype=np.int64)


def dose_bin(v):
    """≤−1、(−1, 0]、(0, 1)、[1, 2)、≥2 → 0..4（預先註冊的箱界）。"""
    v = np.asarray(v, float)
    b = np.full(len(v), 2)
    b[v <= -1] = 0
    b[(v > -1) & (v <= 0)] = 1
    b[(v >= 1) & (v < 2)] = 3
    b[v >= 2] = 4
    return b


def stratum(mean_lfc, all_pos, covered):
    """UP／NOTUP／AMBIG／NOCOV（預先註冊的定義）。"""
    s = np.full(len(mean_lfc), "AMBIG", dtype=object)
    s[(mean_lfc >= UP_LFC) & all_pos] = "UP"
    s[mean_lfc <= 0] = "NOTUP"
    s[~covered] = "NOCOV"
    return s


def family_enr(y, gc, ap1):
    """與 345 的 enrich()+family_pooled() 同一個量：子集內重算 GC 十分位，AP-1 條目的 新生比例 ÷ 期望。"""
    y = np.asarray(y, float)
    gc = np.asarray(gc, float)
    ap1 = np.asarray(ap1, bool)
    b = pd.qcut(pd.Series(gc), 10, labels=False, duplicates="drop").values
    p = pd.Series(y).groupby(b).transform("mean").values
    n = int(ap1.sum())
    if n == 0:
        return {"n": 0, "gained": 0, "obs": np.nan, "exp": np.nan, "enr": np.nan, "excess": np.nan, "p_up": 1.0}
    g = int(y[ap1].sum())
    e = float(p[ap1].mean())
    return {"n": n, "gained": g, "obs": g / n, "exp": e, "enr": (g / n) / e, "excess": (g / n) / e - 1,
            "p_up": float(binom.sf(g - 1, n, e))}


def null_rk(y, g, ap1, mask, ex_all, rng, n_rep):
    """隨機分層虛無：在 GC 十分位內抽與 mask 同組成的條目，回傳 Rk 的分布。"""
    gbin = pd.qcut(pd.Series(g), 10, labels=False, duplicates="drop").values
    need = pd.Series(gbin[mask]).value_counts()
    rks = []
    for _ in range(n_rep):
        idx = np.concatenate([rng.choice(np.flatnonzero(gbin == b), c, replace=False) for b, c in need.items()])
        rks.append(family_enr(y[idx], g[idx], ap1[idx])["excess"] / ex_all)
    return np.array(rks)


def verdict(ex_all, notup, up, null_p025, n_min=300):
    """預先註冊的 R1 判定。notup／up 是 family_enr 的輸出。"""
    if notup["n"] < n_min:
        return "無檢定力"
    rk = notup["excess"] / ex_all if ex_all > 0 else np.nan
    sig = notup["p_up"] < ALPHA
    if rk >= 0.5 and sig and rk > null_p025:
        return "超出活化"
    if (rk <= 0.2 or not sig) and up["excess"] > ex_all:
        return "活化可解釋"
    return "部分"


def l1(frac_real, frac_shift):
    return {"frac_overlap": frac_real, "frac_overlap_shift50kb": frac_shift,
            "pass": bool(frac_real >= 0.5 and frac_real >= 5 * max(frac_shift, 1e-9))}


def l3(ratio, irf4_lfc):
    return {"ap1_ratio_UP_vs_NOTUP_gcmatched": ratio, "IRF4_rna_lfc": irf4_lfc,
            "pass": bool(ratio >= 1.3 and irf4_lfc >= 2)}


def gc_matched_ratio(gc, ap1, is_a, is_b):
    """A 組帶 AP-1 的比例 ÷（以 B 組在同 GC 十分位的比例算出的期望）。"""
    gc = np.asarray(gc, float)
    edges = np.unique(np.quantile(gc[is_a | is_b], np.linspace(0, 1, 11)))
    bins = np.clip(np.searchsorted(edges, gc, side="right") - 1, 0, len(edges) - 2)
    rate_b = pd.Series(ap1[is_b]).groupby(bins[is_b]).mean()
    exp = rate_b.reindex(bins[is_a]).values
    ok = ~np.isnan(exp)
    return float(ap1[is_a][ok].mean() / exp[ok].mean())


# ------------------------------------------------------------------ 主流程
def main():
    M345 = _load("m345", "345_rewiring_arms.py")
    S306 = _load("s306", "306_gate_validator.py")
    out = {"step": 347, "prereg": "results/347_PREREGISTRATION.md", "prereg_commit": "2e7f2d6"}

    # --- Calderon ATAC
    log("讀 Calderon ATAC")
    C = pd.read_csv(f"{EXT}/GSE118189_ATAC_counts.txt.gz", sep="\t", index_col=0)
    cpm = C / C.sum(0) * 1e6
    lfc = np.stack([np.log2(cpm[f"{d}-Naive_B-S"].values + 1) - np.log2(cpm[f"{d}-Naive_B-U"].values + 1)
                    for d in NAIVE_DONORS], 1)
    mean_lfc = lfc.mean(1)
    co = C.index.str.extract(r"^(chr[^_]+)_(\d+)_(\d+)$")
    c19 = co[0].values
    mid19 = ((co[1].astype(np.int64) + co[2].astype(np.int64)) // 2).values
    chains = parse_chain(f"{EXT}/hg19ToHg38.over.chain.gz")
    c38, p38 = lift_points(chains, c19, mid19)
    lifted = p38 >= 0
    out["n_calderon_peaks"] = int(len(C))
    out["n_lifted"] = int(lifted.sum())
    log(f"  轉換：{lifted.sum()}/{len(C)}")

    atlas = pd.read_csv(f"{PROC}/atlas_peaks_sorted.csv")
    # pid ＝ 圖譜 ATAC 矩陣的欄號（csv 的列只是照字典序排）；所有 peak 層級的陣列都以 pid 為索引
    assert atlas.pid.is_unique and atlas.pid.min() == 0 and atlas.pid.max() == len(atlas) - 1
    li = np.flatnonzero(lifted)
    cc, aa = overlap_map(atlas, c38[li].astype(str), p38[li])
    frac = len(np.unique(cc)) / len(li)
    cs, _ = overlap_map(atlas, c38[li].astype(str), p38[li] + SHIFT)
    frac_s = len(np.unique(cs)) / len(li)
    out["L1"] = l1(float(frac), float(frac_s))
    log("L1", out["L1"])
    if not out["L1"]["pass"]:
        out["verdict"] = "VOID_liftover"
        json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        return

    # 每個圖譜 peak：重疊者中最大的平均 lfc，及該 peak 的三位捐贈者是否都 > 0
    cal = li[cc]
    pid = atlas.pid.values[aa]
    df = pd.DataFrame({"pid": pid, "m": mean_lfc[cal], "allpos": (lfc[cal] > 0).all(1), "allneg": (lfc[cal] < 0).all(1)})
    df = df.sort_values("m", ascending=False).drop_duplicates("pid").set_index("pid")
    na = len(atlas)
    pk_m = np.full(na, np.nan)
    pk_pos = np.zeros(na, bool)
    pk_neg = np.zeros(na, bool)
    pk_m[df.index.values] = df.m.values
    pk_pos[df.index.values] = df.allpos.values
    pk_neg[df.index.values] = df.allneg.values
    cov = ~np.isnan(pk_m)
    strat = stratum(np.nan_to_num(pk_m, nan=0.0), pk_pos, cov)
    out["atlas_peaks_by_stratum"] = pd.Series(strat).value_counts().to_dict()

    # --- 步驟 52 原表的條目
    motifs = M345.universe()
    R52 = pd.read_csv(f"{RES}/52_rewiring.csv.gz")
    gp = set(R52.peak_id[R52.gained].astype(int))
    lp = set(R52.peak_id[R52.lost].astype(int))
    H = M345.ensure_hits(gp | lp, atlas, motifs)
    gc = M345.ensure_gc(gp | lp, atlas)
    T, ent, Hm = M345.enrich(gp, lp, H, gc, motifs)
    fam_ref = M345.family_pooled(ent, Hm, motifs, M345.FAMILY["AP1_MARE"])
    cols = [j for j, m in enumerate(motifs) if re.match(M345.FAMILY["AP1_MARE"], m)]
    ap1 = Hm[:, cols].any(1)
    y = ent.y.values
    g = ent.gc.values
    st_e = strat[ent.pid.values.astype(int)]
    R0 = family_enr(y, g, ap1)
    assert abs(R0["enr"] - fam_ref["enr"]) < 1e-9, (R0, fam_ref)
    out["R0_all"] = R0
    out["L2"] = {"frac_entries_covered": float((st_e != "NOCOV").mean()),
                 "pass": bool((st_e != "NOCOV").mean() >= 0.6)}
    log("R0", R0, "L2", out["L2"])

    strata = {s: family_enr(y[st_e == s], g[st_e == s], ap1[st_e == s]) for s in ("UP", "NOTUP", "AMBIG", "NOCOV")}
    for s in strata:
        strata[s]["n_entries"] = int((st_e == s).sum())
    out["R2_strata"] = strata

    # L3：UP 與 NOTUP 的 peak（有 motif 表者）帶 AP-1 的比例，GC 配對
    Hall = pd.read_csv(f"{RES}/79_peak_motif_hits.csv.gz", index_col=0)[motifs]
    Hall.index = Hall.index.astype(int)
    hp = Hall.index.values
    ap1_pk = Hall.iloc[:, cols].any(axis=1).values
    gc_pk = M345.ensure_gc(set(hp), atlas).reindex(hp).values
    ratio = gc_matched_ratio(gc_pk, ap1_pk, strat[hp] == "UP", strat[hp] == "NOTUP")
    Rn = pd.read_csv(f"{EXT}/GSE118165_RNA_gene_abundance.txt.gz", sep="\t", index_col=0)
    Rc = Rn / Rn.sum(0) * 1e6
    gid = {"IRF4": "ENSG00000137265", "SLC7A11": "ENSG00000151012", "SLC3A2": "ENSG00000168003"}
    row = {k: [i for i in Rc.index if i.split(".")[0] == v][0] for k, v in gid.items()}

    def grp(ct, gene):
        U = [c for c in Rc.columns if c.endswith(f"-{ct}-U")]
        S = [c for c in Rc.columns if c.endswith(f"-{ct}-S")]
        u = float(np.log2(Rc.loc[row[gene], U] + 1).mean())
        s = float(np.log2(Rc.loc[row[gene], S] + 1).mean())
        return {"n_U": len(U), "n_S": len(S), "cpm_U": 2 ** u - 1, "cpm_S": 2 ** s - 1, "lfc": s - u}

    irf4 = grp("Naive_B", "IRF4")["lfc"]
    out["L3"] = l3(ratio, irf4)
    log("L3", out["L3"])
    if not out["L3"]["pass"]:
        out["verdict"] = "VOID_activation_axis_misses_AP1"

    # V3：隨機分層虛無（GC 十分位內抽與 NOTUP 同數目的條目）
    rng = np.random.default_rng(0)
    ex_all = R0["excess"]
    rks = null_rk(y, g, ap1, st_e == "NOTUP", ex_all, rng, N_NULL)
    sh = S306.shape(list(rks))
    out["V3_null_Rk"] = {"p2.5": float(np.percentile(rks, 2.5)), "median": float(np.median(rks)),
                         "p97.5": float(np.percentile(rks, 97.5)), "shape": sh if isinstance(sh, dict) else str(sh)}
    rk = strata["NOTUP"]["excess"] / ex_all
    out["R1"] = {"Rk": rk, "NOTUP": strata["NOTUP"], "L4_pass": bool(strata["NOTUP"]["n"] >= 300)}
    if "verdict" not in out:
        out["verdict"] = verdict(ex_all, strata["NOTUP"], strata["UP"], out["V3_null_Rk"]["p2.5"])
    log("R1", out["R1"], "判定", out["verdict"])

    # R3：劑量反應
    cov_e = st_e != "NOCOV"
    vb = dose_bin(np.nan_to_num(pk_m[ent.pid.values.astype(int)], nan=0.0))
    r3 = {}
    for k, nm in enumerate(BIN_NAMES):
        m = cov_e & (vb == k)
        r3[nm] = family_enr(y[m], g[m], ap1[m]) if m.sum() >= 50 else {"n": int(ap1[m].sum()), "excess": None}
    ex = [r3[nm]["excess"] for nm in BIN_NAMES]
    okb = [i for i, e in enumerate(ex) if e is not None and not np.isnan(e)]
    out["R3_dose"] = {"bins": r3, "spearman_bin_vs_excess":
                      float(spearmanr(okb, [ex[i] for i in okb]).correlation) if len(okb) >= 3 else None}
    log("R3", out["R3_dose"]["spearman_bin_vs_excess"])

    # R4：同平台的活化分數
    up_ids = np.flatnonzero((strat == "UP"))
    up_ids = up_ids[np.argsort(-pk_m[up_ids])][:N_SCORE]
    dn_ids = np.flatnonzero(cov & (pk_m <= DOWN_LFC) & pk_neg)
    dn_ids = dn_ids[np.argsort(pk_m[dn_ids])][:N_SCORE]
    out["R4_n_up"], out["R4_n_down"] = int(len(up_ids)), int(len(dn_ids))

    def score(pb):
        c = pb / max(pb.sum(), 1) * 1e6
        u = float(np.log2(c[up_ids] + 1).mean())
        d = float(np.log2(c[dn_ids] + 1).mean())
        return {"A": u - d, "up": u, "down": d}

    import anndata as ad
    Aa = ad.read_h5ad(f"{PROC}/tonsil_multiome_atac_B.h5ad")
    v = Aa.var.reset_index(drop=True)
    assert (v.start.values[atlas.pid.values] == atlas.start.values).all()
    assert (v.chrom.astype(str).values[atlas.pid.values] == atlas.chrom.values).all()
    R = ad.read_h5ad(f"{PROC}/ref_normalB_multiome.h5ad", backed="r")
    st = R.obs.annotation.astype(str).values
    Xa = Aa.X.tocsr()
    ref = {}
    for s in sorted(set(st)):
        m = st == s
        if m.sum() >= 50:
            ref[s] = score(np.asarray(Xa[np.flatnonzero(m)].sum(0)).ravel())
    o = pd.read_csv(f"{RES}/15_mcl_obs.csv", index_col=0)
    mats, cells = [], []
    for d in ("M102", "M413"):
        mats.append(sp.load_npz(f"{PROC}/mcl_atac_atlaspeaks_{d}.npz"))
        cells += pd.read_csv(f"{PROC}/mcl_atac_atlaspeaks_{d}_cells.csv", header=None)[0].tolist()
    Ma = sp.vstack(mats).tocsr()
    ci = pd.Index(cells)
    oc = o.reindex(ci)
    oc["is_tumor"] = oc.is_tumor.astype(object).fillna(False).astype(bool)
    tum = {}
    for d in ("M102", "M413"):
        m = ((oc.donor_id == d) & oc.is_tumor.astype(bool)).values
        tum[d] = score(np.asarray(Ma[np.flatnonzero(m)].sum(0)).ravel())
        tum[d]["n"] = int(m.sum())
    mn = ((oc.donor_id == "M413") & (~oc.is_tumor.astype(bool))).values
    nontum = score(np.asarray(Ma[np.flatnonzero(mn)].sum(0)).ravel())
    nontum["n"] = int(mn.sum())
    # V5：從 M413 腫瘤抽與非腫瘤同數目的細胞，看淺樣本的分數分布
    t413 = np.flatnonzero(((oc.donor_id == "M413") & oc.is_tumor.astype(bool)).values)
    sub = [score(np.asarray(Ma[rng.choice(t413, nontum["n"], replace=False)].sum(0)).ravel())["A"] for _ in range(200)]
    allA = np.array([v["A"] for v in ref.values()])
    out["R4"] = {"ref_states": ref, "tumour": tum, "M413_nontumour_B": nontum,
                 "V5_M413_tumour_subsampled_to_nontumour_n": {"p2.5": float(np.percentile(sub, 2.5)),
                                                             "median": float(np.median(sub)),
                                                             "p97.5": float(np.percentile(sub, 97.5))},
                 "tumour_minus_nontumour_M413": {d: tum[d]["A"] - nontum["A"] for d in tum},
                 "tumour_minus_ncsMBC": {d: tum[d]["A"] - ref["ncsMBC"]["A"] for d in tum},
                 "tumour_percentile_among_ref_states": {d: float((allA < tum[d]["A"]).mean()) for d in tum},
                 "NBC_early_activation_minus_NBC": ref["NBC early activation"]["A"] - ref["NBC"]["A"]}
    log("R4", {k: out["R4"][k] for k in ("tumour_minus_nontumour_M413", "tumour_minus_ncsMBC",
                                       "NBC_early_activation_minus_NBC")})

    # R5：描述性、非盲
    out["R5_rna_descriptive_not_blind"] = {ct: {gn: grp(ct, gn) for gn in ("SLC7A11", "SLC3A2", "IRF4")}
                                           for ct in ("Naive_B", "Mem_B", "Bulk_B", "Effector_CD4pos_T")}

    # 事先預測
    out["predictions"] = {
        "P1_L3_pass": bool(out["L3"]["pass"]),
        "P2_verdict_partial": out["verdict"] == "部分",
        "P3_dose_positive": bool((out["R3_dose"]["spearman_bin_vs_excess"] or 0) > 0),
        "P4_both_tumours_above_nontumour": bool(all(v > 0 for v in out["R4"]["tumour_minus_nontumour_M413"].values())),
    }
    json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    log("寫出", OUT)
    log(json.dumps({k: out[k] for k in ("verdict", "predictions")}, ensure_ascii=False))


if __name__ == "__main__":
    main()
