#!/usr/bin/env python
"""步驟 345（二）：換正常對照重做步驟 52 的重接線與 motif 富集，看 AP-1／MARE 與干擾素兩群動不動。

預先註冊：results/345_PREREGISTRATION.md（commit 1e39b15，先於任何運算）。

只改一件事：正常端的狀態組成。腫瘤端連結只算一次；正常端每臂固定抽 N 顆細胞。
閘門：G1（步驟 52 重現）→ 不過就提前結束；G2（富集定義重現步驟 81）；G6（D 臂檢定力）；V7（抽樣雜訊）。

用法
----
  env/tonsilmcl/bin/python -I scripts/345_rewiring_arms.py --stage gate   # G2 ＋ A_full（G1）＋ 腫瘤連結
  env/tonsilmcl/bin/python -I scripts/345_rewiring_arms.py --stage arms   # 需要 345_paper_method.py 先寫出 B_states.json
輸出 results/345_rewiring_arms.json；中間檔 results/345_work/
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "24"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import _compat  # noqa
import argparse
import importlib.util
import json
import re
from multiprocessing import Pool

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import binom, spearmanr
from sklearn.neighbors import NearestNeighbors


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m          # 讓 fork 出來的 worker 能以名稱找到 _work
    spec.loader.exec_module(m)
    return m


M52 = _load("m52", "52_peak_gene_links.py")
M79 = _load("m79", "79_eregulon.py")
G = _load("g345", "345_gates.py")
sc.settings.n_jobs = 24

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PROC = f"{BASE}/data/processed"
RES = f"{BASE}/results"
WORK = f"{RES}/345_work"
os.makedirs(WORK, exist_ok=True)
N_FIXED = 5000
N_TESTS_FAMILY = 14

A9 = ["ncsMBC", "GC-commited NBC", "Early GC-commited NBC", "Reactivated proliferative MBCs", "csMBC",
      "csMBC FCRL4/5+", "DZ non proliferative", "Precursor MBCs", "DZ_LZ transition"]
A4 = A9[:4]
INTERVAL = ["NBC early activation", "NBC IFN-activated", "NBC CD229+", "Proliferative NBC",
            "Early GC-commited NBC", "GC-commited NBC", "preGC"]
FAMILY = {
    "IFN": r"^(STAT1::STAT2|STAT\d|IRF\d)$",
    "AP1_MARE": (r"^(FOS|FOSB|FOSL1|FOSL2|JUN|JUNB|JUND|BATF|BATF3|ATF3|BACH1|BACH2|BNC2)$"
                 r"|^(FOS|FOSB|FOSL1|FOSL2|BATF)::(JUN|JUNB|JUND)$"),
}


def log(*a):
    print("[345r]", *a, flush=True)


def metacells(X_rna, X_atac, emb, k=M52.MC_K, seed=0):
    """與步驟 52 的 metacells 逐行相同，只把 n_jobs 從 -1 改成 24（帳號 32 核上限）。"""
    n = emb.shape[0]
    rng = np.random.default_rng(seed)
    nn = NearestNeighbors(n_neighbors=k, n_jobs=24).fit(emb)
    seeds = rng.choice(n, size=max(50, n // (k // 2)), replace=False)
    _, idx = nn.kneighbors(emb[seeds])
    R = np.vstack([np.asarray(X_rna[i].mean(axis=0)).ravel() for i in idx])
    A = np.vstack([np.asarray(X_atac[i].mean(axis=0)).ravel() for i in idx])
    return R, A


def load_normal():
    Rn = sc.read_h5ad(f"{PROC}/ref_normalB_multiome.h5ad")
    An = sc.read_h5ad(f"{PROC}/tonsil_multiome_atac_B.h5ad")
    # 與步驟 52 相同：以 isin 過濾，保留參考檔原本的細胞順序（metacell 的種子抽樣依賴順序）
    Rn = Rn[Rn.obs_names.isin(An.obs_names)]
    return Rn, An


def normal_links(Rn_all, An_all, states, genes, peaks, tss, n_sub=None, seed=0, return_genes=False):
    sel = Rn_all.obs.annotation.isin(states).values
    idx = np.flatnonzero(sel)
    if n_sub is not None:
        idx = np.sort(np.random.default_rng(seed).choice(idx, size=n_sub, replace=False))
    Rn = Rn_all[idx].copy()
    An = An_all[Rn.obs_names].copy()
    sc.pp.normalize_total(Rn, target_sum=1e4)
    sc.pp.log1p(Rn)
    Anx = An.X.tocsr()
    Anx = Anx.multiply(1e4 / (Anx.sum(1) + 1)).tocsr()
    Anx.data = np.log1p(Anx.data)
    emb = Rn.obsm["X_harmony_rna"][:, :30] if "X_harmony_rna" in Rn.obsm else Rn.obsm["X_pca"][:, :30]
    if genes is None:   # 只有 A_full 走這裡：與步驟 52 相同的基因集定義
        import decoupler as dc
        net = dc.op.collectri(organism="human")
        TFs = sorted(set(net["source"]) & set(Rn.var_names))
        sc.pp.highly_variable_genes(Rn, n_top_genes=4000, flavor="seurat")
        genes = sorted(set(Rn.var_names[Rn.var.highly_variable]) | set(TFs))
    gi = Rn.var_names.get_indexer(genes)
    R_mc, A_mc = metacells(Rn.X.tocsr()[:, gi], Anx, emb)
    rng = np.random.default_rng(0)
    L = M52.build("normal", R_mc, A_mc, genes, peaks, tss, rng)
    info = {"n_cells": int(Rn.n_obs), "n_metacells": int(R_mc.shape[0]),
            "state_counts": Rn.obs.annotation.astype(str).value_counts().to_dict()}
    return (L, info, genes) if return_genes else (L, info)


def tumour_links(genes, peaks, tss, rng):
    Rt = sc.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad")
    Rt = Rt[Rt.obs.is_tumor.astype(str) == "True"].copy()
    mats, cells = [], []
    for d in ["M102", "M413"]:
        mats.append(sp.load_npz(f"{PROC}/mcl_atac_atlaspeaks_{d}.npz"))
        cells += pd.read_csv(f"{PROC}/mcl_atac_atlaspeaks_{d}_cells.csv", header=None)[0].tolist()
    At = sp.vstack(mats).tocsr()
    ci = pd.Index(cells)
    keep = ci.isin(Rt.obs_names)
    At = At[np.flatnonzero(keep)]
    ci = ci[keep]
    Rt = Rt[ci].copy()
    At = At.multiply(1e4 / (At.sum(1) + 1)).tocsr()
    At.data = np.log1p(At.data)
    emb = np.asarray(Rt.obsm["X_harmony"])[:, :30]
    gi2 = Rt.var_names.get_indexer(genes)
    ok = gi2 >= 0
    genes_t = [g for g, o in zip(genes, ok) if o]
    R_mc, A_mc = metacells(Rt.X.tocsr()[:, gi2[ok]], At, emb)
    return M52.build("tumor", R_mc, A_mc, genes_t, peaks, tss, rng)


def rewire(Ln, Lt):
    k = ["gene", "peak_id"]
    M = Ln[k + ["r", "emp_p", "dist"]].merge(Lt[k + ["r", "emp_p"]], on=k, suffixes=("_n", "_t"))
    M["gained"] = (M.emp_p_t < 0.01) & (M.emp_p_n > 0.2)
    M["lost"] = (M.emp_p_n < 0.01) & (M.emp_p_t > 0.2)
    return M


# ------------------------------------------------------------------ motif 與富集
def universe():
    return pd.read_csv(f"{RES}/81_eregulon_gc_adjusted.csv").tf.tolist()


def peak_sets(M):
    return set(M.peak_id[M.gained].astype(int)), set(M.peak_id[M.lost].astype(int))


def ensure_hits(pids, peaks_df, motifs):
    """回傳 peak × motif 布林表。已在 79 的表或本步驟快取裡的沿用，其餘現掃。"""
    cache = f"{WORK}/motif_hits.pkl"
    H79 = pd.read_csv(f"{RES}/79_peak_motif_hits.csv.gz", index_col=0)[motifs]
    H79.index = H79.index.astype(int)
    H = pd.read_pickle(cache) if os.path.exists(cache) else H79.iloc[:0]
    have = set(H79.index) | set(H.index)
    new = sorted(set(pids) - have)
    if new:
        import pyfaidx
        fa = pyfaidx.Fasta(M79.FASTA, as_raw=True, sequence_always_upper=True)
        pk = peaks_df.set_index("pid").loc[new]
        seqs, keep = [], []
        for pid, r in pk.iterrows():
            s = str(fa[r.chrom][int(r.start):int(r.end)])
            if len(s) >= 60:
                seqs.append(M79.enc(s))
                keep.append(pid)
        allm = {k: M79.pwm(v) for k, v in M79.read_jaspar(M79.PFM).items()}
        mos = {k: allm[k] for k in motifs}
        log(f"  掃描新 peak {len(keep)} 個 × {len(mos)} motif")
        with Pool(24, initializer=M79._init, initargs=(seqs, mos, 0.85)) as p:
            res = dict(p.map(M79._work, list(mos.keys()), chunksize=4))
        Hn = pd.DataFrame(res, index=keep)[motifs]
        H = pd.concat([H, Hn])
        H.to_pickle(cache)
    out = pd.concat([H79, H[~H.index.isin(H79.index)]])
    return out.loc[out.index.intersection(list(pids))]


def ensure_gc(pids, peaks_df):
    cache = f"{WORK}/peak_gc.pkl"
    gc = pd.read_pickle(cache) if os.path.exists(cache) else pd.Series(dtype=float)
    need = sorted(set(pids) - set(gc.index))
    if need:
        import pyfaidx
        fa = pyfaidx.Fasta(M79.FASTA, as_raw=True, sequence_always_upper=True)
        pk = peaks_df.set_index("pid").loc[need]
        vals = {}
        for pid, r in pk.iterrows():
            s = str(fa[r.chrom][int(r.start):int(r.end)])
            acgt = sum(s.count(c) for c in "ACGT")
            vals[pid] = (s.count("G") + s.count("C")) / acgt if acgt else np.nan
        gc = pd.concat([gc, pd.Series(vals)])
        gc.to_pickle(cache)
    return gc


def enrich(gp, lp, H, gc, motifs):
    """GC 十分位配對的 新生／(新生+斷裂) 富集。條目 = (peak, 類別)。"""
    ent = pd.DataFrame({"pid": list(gp) + list(lp), "y": [1] * len(gp) + [0] * len(lp)})
    ent = ent[ent.pid.isin(H.index)].copy()
    ent["gc"] = gc.reindex(ent.pid).values
    ent = ent.dropna(subset=["gc"])
    ent["bin"] = pd.qcut(ent.gc, 10, labels=False, duplicates="drop")
    ent["p"] = ent.groupby("bin").y.transform("mean")
    Hm = H.loc[ent.pid.values, motifs].values
    rows = []
    for j, m in enumerate(motifs):
        sel = Hm[:, j]
        n = int(sel.sum())
        if n == 0:
            rows.append(dict(tf=m, gained=0, lost=0, n=0, obs=np.nan, exp=np.nan, enr=np.nan,
                             p_up=1.0, p_dn=1.0))
            continue
        g = int(ent.y.values[sel].sum())
        e = float(ent.p.values[sel].mean())
        rows.append(dict(tf=m, gained=g, lost=n - g, n=n, obs=g / n, exp=e, enr=(g / n) / e,
                         p_up=float(binom.sf(g - 1, n, e)), p_dn=float(binom.cdf(g, n, e))))
    T = pd.DataFrame(rows)
    T["padj_up"] = np.minimum(1, T.p_up * len(motifs))
    T["padj_dn"] = np.minimum(1, T.p_dn * len(motifs))
    return T, ent, Hm


def family_pooled(ent, Hm, motifs, pattern):
    cols = [j for j, m in enumerate(motifs) if re.match(pattern, m)]
    sel = Hm[:, cols].any(1)
    n, g = int(sel.sum()), int(ent.y.values[sel].sum())
    e = float(ent.p.values[sel].mean())
    contrib = sorted(((motifs[j], int(Hm[:, j].sum())) for j in cols), key=lambda x: -x[1])[:5]
    top = contrib[0][0]
    rest = [j for j in cols if motifs[j] != top]
    sel2 = Hm[:, rest].any(1) & ~Hm[:, motifs.index(top)]
    n2, g2 = int(sel2.sum()), int(ent.y.values[sel2].sum())
    e2 = float(ent.p.values[sel2].mean()) if n2 else np.nan
    p = float(binom.sf(g - 1, n, e))
    return {"n_entries": n, "gained": g, "obs": g / n, "exp": e, "enr": (g / n) / e,
            "excess": (g / n) / e - 1, "p_up": p, "p_bonf14": min(1.0, p * N_TESTS_FAMILY),
            "n_motifs": len(cols), "top5_contrib": contrib,
            "enr_without_top_contributor": (g2 / n2) / e2 if n2 else None,
            "n_entries_without_top": n2}


def S_vs(Tx, Tref, min_n=20):
    m = Tx.set_index("tf").join(Tref.set_index("tf"), lsuffix="_x", rsuffix="_r")
    m = m[(m.n_x >= min_n) & (m.n_r >= min_n) & (m.enr_x > 0) & (m.enr_r > 0)]
    return float(spearmanr(np.log(m.enr_x), np.log(m.enr_r)).correlation), int(len(m))


# ------------------------------------------------------------------ 主流程
def stage_gate(out):
    motifs = universe()
    peaks = pd.read_csv(f"{PROC}/atlas_peaks_sorted.csv")
    # ---- G2：自寫的富集定義用在既有輸入上，對 81 的 enr
    M0 = pd.read_csv(f"{RES}/52_rewiring_annotated.csv.gz")
    gp, lp = peak_sets(M0)
    H = ensure_hits(gp | lp, peaks, motifs)
    gc = ensure_gc(gp | lp, peaks)
    T0, _, _ = enrich(gp, lp, H, gc, motifs)
    t81 = pd.read_csv(f"{RES}/81_eregulon_gc_adjusted.csv").set_index("tf")
    j = T0.set_index("tf").join(t81[["enr"]], rsuffix="_81").dropna()
    rho2 = spearmanr(j.enr, j.enr_81).correlation
    out["G2"] = G.g2(rho2)
    out["G2"]["median_abs_diff"] = float((j.enr - j.enr_81).abs().median())
    out["G2"]["n_tf"] = int(len(j))
    log("G2:", out["G2"])
    T0.to_csv(f"{WORK}/enrich_original_inputs.csv", index=False)
    # ---- A_full（G1）
    tss = M52.tss_table()
    Rn_all, An_all = load_normal()
    Ln, info, genes = normal_links(Rn_all, An_all, A9, None, peaks, tss, return_genes=True)
    json.dump(genes, open(f"{WORK}/genes.json", "w", encoding="utf-8"))
    rng = np.random.default_rng(0)
    # 步驟 52 的 rng 先給正常端 build 用、再給腫瘤端；normal_links 用的是新的 default_rng(0)，
    # 所以這裡要先空跑一次同樣的抽取，讓腫瘤端拿到與步驟 52 相同的亂數狀態。
    _burn_like_52(rng, Ln, peaks, genes, tss)
    Lt = tumour_links(genes, peaks, tss, rng)
    Lt.to_pickle(f"{WORK}/tumour_links.pkl")
    M = rewire(Ln, Lt)
    out["A_full"] = {"normal": info, "n_pairs": int(len(M)), "gained": int(M.gained.sum()),
                     "lost": int(M.lost.sum())}
    out["G1"] = G.g1(int(M.gained.sum()), int(M.lost.sum()))
    log("G1:", out["G1"])
    M.to_pickle(f"{WORK}/rewire_A_full.pkl")


def _burn_like_52(rng, Ln, peaks, genes, tss):
    """重放步驟 52 正常端 build() 對 rng 的消耗（背景抽樣兩次 choice）。"""
    use_genes = [g for g in genes if g in tss.index]
    nbg = min(400_000, len(Ln))
    rng.choice(peaks.pid.values, nbg)
    gidx = {g: i for i, g in enumerate(genes)}
    rng.choice([gidx[g] for g in use_genes], nbg)


def stage_arms(out):
    motifs = universe()
    peaks = pd.read_csv(f"{PROC}/atlas_peaks_sorted.csv")
    tss = M52.tss_table()
    genes = json.load(open(f"{WORK}/genes.json", encoding="utf-8"))
    Lt = pd.read_pickle(f"{WORK}/tumour_links.pkl")
    B_states = json.load(open(f"{WORK}/B_states.json", encoding="utf-8"))
    Rn_all, An_all = load_normal()
    gcmask = Rn_all.obs.annotation.astype(str).str.match(r"^(DZ|LZ)")
    D = sorted(Rn_all.obs.annotation[gcmask].astype(str).unique())
    arms = {"A9": (A9, 0), "A9s1": (A9, 1), "A4": (A4, 0), "B": (B_states, 0), "C": (INTERVAL, 0), "D": (D, 0)}
    avail = {k: int(Rn_all.obs.annotation.isin(v[0]).sum()) for k, v in arms.items()}
    n_sub = min([N_FIXED] + list(avail.values()))
    out["arm_states"] = {k: v[0] for k, v in arms.items()}
    out["arm_available_cells"] = avail
    out["n_fixed"] = n_sub
    log("各臂可用細胞:", avail, "→ 每臂抽", n_sub)
    tabs, ents = {}, {}
    out["arms"] = {}
    for name, (states, seed) in arms.items():
        log(f"臂 {name}：{states}")
        Ln, info = normal_links(Rn_all, An_all, states, genes, peaks, tss, n_sub=n_sub, seed=seed)
        M = rewire(Ln, Lt)
        M.to_pickle(f"{WORK}/rewire_{name}.pkl")
        gp, lp = peak_sets(M)
        H = ensure_hits(gp | lp, peaks, motifs)
        gc = ensure_gc(gp | lp, peaks)
        T, ent, Hm = enrich(gp, lp, H, gc, motifs)
        T.to_csv(f"{WORK}/enrich_{name}.csv", index=False)
        tabs[name] = T
        fam = {f: family_pooled(ent, Hm, motifs, pat) for f, pat in FAMILY.items()}
        out["arms"][name] = {"normal": info, "R5_gained": int(M.gained.sum()), "R5_lost": int(M.lost.sum()),
                             "n_gained_peaks": len(gp), "n_lost_peaks": len(lp),
                             "R9_n_tf_padj_up": int((T.padj_up < 0.05).sum()),
                             "R9_n_tf_padj_dn": int((T.padj_dn < 0.05).sum()),
                             "R6_AP1_MARE": fam["AP1_MARE"], "R7_IFN": fam["IFN"],
                             "top10_enriched": T[T.padj_up < 0.05].sort_values("enr", ascending=False)
                             .head(10)[["tf", "enr", "padj_up", "n"]].round(4).to_dict(orient="records")}
        log(f"  {name}: 新生 {int(M.gained.sum())} 斷裂 {int(M.lost.sum())}；"
            f"AP1 enr {fam['AP1_MARE']['enr']:.3f}；IFN enr {fam['IFN']['enr']:.3f}")
        json.dump(out, open(f"{RES}/345_rewiring_arms.json", "w", encoding="utf-8"), ensure_ascii=False,
                  indent=1, default=str)
    for name in arms:
        out["arms"][name]["R8_S_vs_A9"], out["arms"][name]["R8_n_motifs"] = S_vs(tabs[name], tabs["A9"])
    a = out["arms"]
    exA = a["A9"]["R6_AP1_MARE"]["excess"]
    out["G6"] = G.g6(a["D"]["R8_S_vs_A9"], a["A9s1"]["R8_S_vs_A9"], a["D"]["R6_AP1_MARE"]["excess"], exA)
    out["V7_AP1"] = G.v7(a["A9s1"]["R6_AP1_MARE"]["excess"], exA)
    out["V7_IFN"] = G.v7(a["A9s1"]["R7_IFN"]["excess"], a["A9"]["R7_IFN"]["excess"])
    out["verdicts"] = {}
    for name in ("A4", "B", "C"):
        out["verdicts"][name] = {
            "AP1_MARE": G.family_verdict(a[name]["R6_AP1_MARE"]["excess"], a[name]["R6_AP1_MARE"]["p_bonf14"],
                                         exA, out["G6"]["pass"] and out["V7_AP1"]["pass"]),
            "IFN": G.family_verdict(a[name]["R7_IFN"]["excess"], a[name]["R7_IFN"]["p_bonf14"],
                                    a["A9"]["R7_IFN"]["excess"], out["G6"]["pass"] and out["V7_IFN"]["pass"]),
        }
    out["P4_C_AP1_maintained"] = out["verdicts"]["C"]["AP1_MARE"] == "維持"
    out["P5_C_IFN_excess_smaller"] = bool(a["C"]["R7_IFN"]["excess"] < a["A9"]["R7_IFN"]["excess"])
    out["P7_G6_pass"] = bool(out["G6"]["pass"])
    log("G6:", out["G6"], "V7:", out["V7_AP1"], out["V7_IFN"])
    log("判定:", out["verdicts"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["gate", "arms"], required=True)
    args = ap.parse_args()
    path = f"{RES}/345_rewiring_arms.json"
    out = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else {
        "step": 345, "prereg": "results/345_PREREGISTRATION.md"}
    if args.stage == "gate":
        stage_gate(out)
        json.dump(out, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=str)
        if not out["G1"]["pass"]:
            out["verdict"] = "VOID_rewiring_does_not_reproduce"
            json.dump(out, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=str)
            log("G1 不過 → 重接線部分作廢，提前結束")
            return
    else:
        if not out.get("G1", {}).get("pass"):
            log("G1 沒有過（或還沒跑 gate），不跑各臂")
            return
        stage_arms(out)
        json.dump(out, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=str)
    log("DONE", args.stage)


if __name__ == "__main__":
    main()
