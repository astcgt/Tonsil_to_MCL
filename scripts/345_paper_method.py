#!/usr/bin/env python
"""步驟 345（一）：用原文（Massoni-Badosa 2024）的方式把腫瘤對到正常狀態，再重做相減。

預先註冊：results/345_PREREGISTRATION.md（commit 1e39b15，先於任何運算）。

做四件事
--------
1. 原文方法的操作化：每位病人 chrY → C1／C2 → leiden 次分群 → 以圖譜標記算模組分數 → 群層級指派。
2. G4：同一套方法（與步驟 15 的相關法並列）在 6 位正常捐贈者上做保留驗證。
3. G5：原文 Fig 7H 的粗分組標記在 M102 上是否給出原文的讀法。
4. 相減三臂（A 原法重算、B 原文方法、C 強制原文區間），G3 先過才比較。

輸出
----
results/345_paper_method.json、results/345_cluster_annotation.csv、results/345_residual_compare.json、
results/345_work/（中間檔）
用法：env/tonsilmcl/bin/python -I scripts/345_paper_method.py
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "24"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import _compat  # noqa
import importlib.util
import json

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.mixture import GaussianMixture


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


M15 = _load("m15", "15_residual_core.py")
G = _load("g345", "345_gates.py")
sc.settings.n_jobs = 24
sc.settings.verbosity = 1

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PROC = f"{BASE}/data/processed"
RES = f"{BASE}/results"
WORK = f"{RES}/345_work"
os.makedirs(WORK, exist_ok=True)

INTERVAL = ["NBC early activation", "NBC IFN-activated", "NBC CD229+", "Proliferative NBC",
            "Early GC-commited NBC", "GC-commited NBC", "preGC"]
NAIVE_SIDE = ["NBC"] + INTERVAL
MEMORY = ["ncsMBC", "csMBC", "ncsMBC FCRL4/5+", "csMBC FCRL4/5+", "MBC FCRL5+", "Early MBC",
          "Precursor MBCs", "Reactivated proliferative MBCs"]
# 原文 Fig 7H（與 scripts/110_revisit_fig7.py 的 MARKERS 相同，去掉 MCL 那一組）
COARSE = {
    "Naive": ["TCL1A", "IGHD", "FCER2", "SELL"],
    "NBC activation": ["CD69", "EGR2", "EGR3", "MYC", "CCL3", "CCL4"],
    "GC-committed": ["MEF2B", "RGS13", "CCND2", "MIR155HG", "TRAF1", "BCL6"],
    "GC": ["AICDA", "CXCR4", "CD83", "MKI67"],
    "Memory": ["CD27", "TNFRSF13B", "AIM2"],
    "Plasma cell": ["PRDM1", "XBP1"],
}
AXIS = ["SLC7A11", "SLC3A2", "GCLM", "GCLC", "AIFM2", "GPX4", "MAFG", "MAFF", "MAFK",
        "BACH1", "BACH2", "NFE2L2", "NFE2L1", "KEAP1", "CUL3", "RBX1", "TXNRD1", "GSR", "OXR1",
        "FTH1", "SLC40A1"]
RES_PRIMARY, RES_SENS = 0.5, 1.0
N_MARKERS = 50


def log(*a):
    print("[345]", *a, flush=True)


def coarse_of(s):
    if s in NAIVE_SIDE:
        return "naive_side"
    if s in MEMORY:
        return "memory"
    if s is None or s == "unassigned":
        return "unassigned"
    return "other"


def excluded_gene(g):
    gu = g.upper()
    return gu.startswith(M15.IG_PREFIX) or gu.startswith("MT-") or gu.startswith("RPL") or gu.startswith("RPS")


def derive_markers(ref_ln, states):
    """ref_ln：已 log1p 的參考（只含 states 中的細胞）。回傳 {state: [≤50 genes]}。"""
    A = ref_ln[ref_ln.obs.annotation.isin(states)].copy()
    keep = np.asarray((A.X > 0).sum(0)).ravel() >= max(10, int(0.005 * A.n_obs))
    keep &= ~np.array([excluded_gene(g) for g in A.var_names])
    A = A[:, keep].copy()
    A.obs["annotation"] = A.obs.annotation.astype(str).astype("category")
    sc.tl.rank_genes_groups(A, "annotation", method="wilcoxon", pts=True, use_raw=False,
                            tie_correct=False)
    out = {}
    for s in A.obs.annotation.cat.categories:
        df = sc.get.rank_genes_groups_df(A, group=s)
        pts = A.uns["rank_genes_groups"]["pts"][s]
        df["pct"] = df.names.map(pts)
        df = df[(df.logfoldchanges > 0.75) & (df.pvals_adj < 0.05) & (df.pct >= 0.1)]
        out[s] = df.sort_values("scores", ascending=False).names.head(N_MARKERS).tolist()
    return out


def score_sets(A, sets, prefix):
    cols = {}
    for i, (name, genes) in enumerate(sets.items()):
        g = [x for x in genes if x in A.var_names]
        col = f"{prefix}{i}"
        if len(g) == 0:
            A.obs[col] = np.nan
        else:
            sc.tl.score_genes(A, g, ctrl_size=50, n_bins=25, random_state=0, use_raw=False,
                              score_name=col)
        cols[name] = col
    return cols


def assign_clusters(A, cluster_key, cols, mask=None):
    """群平均分數 → 最高者；最高 ≤ 0 判 unassigned。回傳 DataFrame（每群一列）。"""
    obs = A.obs if mask is None else A.obs[mask]
    S = obs.groupby(cluster_key, observed=True)[list(cols.values())].mean()
    S.columns = list(cols.keys())
    rows = []
    for cl, r in S.iterrows():
        rr = r.dropna().sort_values(ascending=False)
        best, b = rr.index[0], float(rr.iloc[0])
        second, s2 = (rr.index[1], float(rr.iloc[1])) if len(rr) > 1 else (None, np.nan)
        rows.append(dict(cluster=str(cl), n_cells=int((obs[cluster_key] == cl).sum()),
                         state=best if b > 0 else "unassigned", best_state=best, best_score=b,
                         second_state=second, second_score=s2, margin=b - s2))
    return pd.DataFrame(rows), S


def embed(A, seed=0):
    sc.pp.highly_variable_genes(A, n_top_genes=2000, flavor="seurat")
    B = A[:, A.var.highly_variable].copy()
    sc.pp.scale(B, max_value=10)
    sc.tl.pca(B, n_comps=30, random_state=seed)
    A.obsm["X_pca"] = B.obsm["X_pca"]
    sc.pp.neighbors(A, n_neighbors=20, n_pcs=30, random_state=seed)


def leiden(A, res, key, restrict_to=None):
    kw = dict(resolution=res, key_added=key, random_state=0, flavor="igraph", n_iterations=2,
              directed=False)
    if restrict_to is not None:
        kw["restrict_to"] = restrict_to
    sc.tl.leiden(A, **kw)


# ======================================================================= 參考
def load_ref():
    ref = sc.read_h5ad(f"{PROC}/ref_normalB_multiome.h5ad")
    sc.pp.normalize_total(ref, target_sum=1e4)
    sc.pp.log1p(ref)
    return ref


def heldout_validation(ref, states, out):
    """G4：6 折保留捐贈者。原文方法（群層級標記）與步驟 15 相關法並列。"""
    donors = sorted(ref.obs.donor_id.unique())
    rows = []
    for d in donors:
        log(f"  [G4] 保留捐贈者 {d}")
        tr = ref[(ref.obs.donor_id != d).values]
        te = ref[(ref.obs.donor_id == d).values & ref.obs.annotation.isin(states).values].copy()
        mk = derive_markers(tr, states)
        # --- 原文方法：保留者自己分群、群層級指派
        embed(te)
        leiden(te, RES_PRIMARY, "cl")
        cols = score_sets(te, mk, "m")
        tab, _ = assign_clusters(te, "cl", cols)
        lab = te.obs.cl.astype(str).map(dict(zip(tab.cluster, tab.state)))
        # --- 相關法（步驟 15）：pseudobulk 與對位基因都只用另外 5 位
        trc = tr[tr.obs.annotation.isin(states).values].copy()
        hv = M15.build_matching_genes(trc, n_hvg=2000)
        P = M15.pseudobulk(trc, "annotation", "donor_id", min_cells=10)
        hv = [g for g in hv if g in P.columns]
        Q = M15.dense(te[:, hv].X).astype(np.float32)
        C, _W = M15.soft_match(Q, P[hv].values.astype(np.float32), topk=5)
        corr_lab = pd.Series(np.array(P.index)[C.argmax(1)], index=te.obs_names)
        truth = te.obs.annotation.astype(str)
        for meth, pred in (("paper_marker", lab), ("corr_step15", corr_lab)):
            tc, pc = truth.map(coarse_of), pred.map(coarse_of)
            rows.append(dict(donor=d, method=meth, n=int(len(truth)),
                             n_naive_side=int((tc == "naive_side").sum()),
                             n_memory=int((tc == "memory").sum()),
                             naive_to_memory=float(((tc == "naive_side") & (pc == "memory")).sum()
                                                   / max(1, (tc == "naive_side").sum())),
                             memory_to_naive=float(((tc == "memory") & (pc == "naive_side")).sum()
                                                   / max(1, (tc == "memory").sum())),
                             unassigned=float((pc == "unassigned").mean()),
                             exact_state_acc=float((truth == pred).mean()),
                             coarse_acc=float((tc == pc).mean())))
        log("    ", rows[-2]["method"], round(rows[-2]["naive_to_memory"], 3), round(rows[-2]["memory_to_naive"], 3),
            "|", rows[-1]["method"], round(rows[-1]["naive_to_memory"], 3), round(rows[-1]["memory_to_naive"], 3))
    R = pd.DataFrame(rows)
    R.to_csv(f"{WORK}/G4_heldout.csv", index=False)
    summ = {}
    for meth, g in R.groupby("method"):
        w1, w2 = g.n_naive_side, g.n_memory
        summ[meth] = {
            "naive_to_memory": float((g.naive_to_memory * w1).sum() / w1.sum()),
            "memory_to_naive": float((g.memory_to_naive * w2).sum() / w2.sum()),
            "exact_state_acc": float((g.exact_state_acc * g.n).sum() / g.n.sum()),
            "coarse_acc": float((g.coarse_acc * g.n).sum() / g.n.sum()),
            "unassigned": float((g.unassigned * g.n).sum() / g.n.sum()),
            "per_donor": g.drop(columns="method").to_dict(orient="records"),
        }
    out["G4"] = G.g4(summ["paper_marker"]["naive_to_memory"], summ["paper_marker"]["memory_to_naive"])
    out["G4_corr_step15_same_test"] = {k: v for k, v in summ["corr_step15"].items()}
    out["G4_paper_marker_detail"] = {k: v for k, v in summ["paper_marker"].items()}
    out["P6_corr_naive_to_memory_le_025"] = bool(summ["corr_step15"]["naive_to_memory"] <= 0.25)


# ======================================================================= 腫瘤
def tumour_annotation(markers, out):
    T = sc.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad")
    T.obs["is_tumor"] = T.obs.is_tumor.astype(str) == "True"
    ann_rows, cell_state, sens_state = [], {}, {}
    out["per_donor"] = {}
    for d in sorted(T.obs.donor_id.unique()):
        A = T[(T.obs.donor_id == d).values].copy()
        # C1／C2：chrY 二成分（同步驟 110）
        tm = A.obs.is_tumor.values
        x = A.obs.loc[tm, "chrY_score"].to_numpy().reshape(-1, 1)
        g2 = GaussianMixture(2, random_state=0).fit(x)
        lo = int(np.argmin(g2.means_.ravel()))
        lab = g2.predict(x)
        major = np.array(["N"] * A.n_obs, dtype=object)
        major[np.flatnonzero(tm)] = np.where(lab == lo, "C2_chrYloss", "C1_chrYkept")
        A.obs["major"] = pd.Categorical(major)
        embed(A)
        for res, key in ((RES_PRIMARY, "sub"), (RES_SENS, "subS")):
            leiden(A, res, key + "_1", restrict_to=("major", ["C1_chrYkept"]))
            leiden(A, res, key, restrict_to=(key + "_1", ["C2_chrYloss"]))
        cols = score_sets(A, markers, "m")
        ccols = score_sets(A, COARSE, "c")
        tmask = A.obs.is_tumor.values
        tab, S = assign_clusters(A, "sub", cols, mask=tmask)
        tabS, _ = assign_clusters(A, "subS", cols, mask=tmask)
        CS = A.obs[tmask].groupby("sub", observed=True)[list(ccols.values())].mean()
        CS.columns = list(ccols.keys())
        tab["coarse_top"] = tab.cluster.map(CS.idxmax(axis=1).astype(str).to_dict())
        for k in COARSE:
            tab["coarse_" + k] = tab.cluster.map(CS[k].to_dict())
        tab.insert(0, "donor", d)
        tab["state_coarse"] = tab.state.map(coarse_of)
        ann_rows.append(tab)
        m1 = dict(zip(tab.cluster, tab.state))
        m2 = dict(zip(tabS.cluster, tabS.state))
        st = A.obs.loc[tmask, "sub"].astype(str).map(m1)
        stS = A.obs.loc[tmask, "subS"].astype(str).map(m2)
        cell_state.update(st.to_dict())
        sens_state.update(stS.to_dict())
        n = len(st)
        frac = st.value_counts(normalize=True)
        nside = float(st.map(coarse_of).eq("naive_side").mean())
        mem = float(st.map(coarse_of).eq("memory").mean())
        out["per_donor"][d] = {
            "n_tumour": int(n), "n_clusters": int(len(tab)),
            "frac_chrY_loss": float((A.obs.major == "C2_chrYloss").sum() / n),
            "state_fractions": {k: round(float(v), 4) for k, v in frac.items()},
            "frac_naive_side": nside, "frac_memory": mem,
            "frac_unassigned": float(st.eq("unassigned").mean()),
            "frac_cells_naive_side_coarse_top": float(
                (A.obs.loc[tmask, "sub"].astype(str).map(dict(zip(tab.cluster, tab.coarse_top)))
                 .isin(G.NAIVE_SIDE_COARSE)).mean()),
            "sensitivity_res1_frac_cells_state_changed": float((st != stS).mean()),
            "sensitivity_res1_frac_naive_side": float(stS.map(coarse_of).eq("naive_side").mean()),
        }
        log(f"  {d}: 次群 {len(tab)}；naive 側 {nside:.3f}、記憶 {mem:.3f}；",
            frac.head(4).round(3).to_dict())
    ann = pd.concat(ann_rows, ignore_index=True)
    ann.to_csv(f"{RES}/345_cluster_annotation.csv", index=False)
    cs = pd.Series(cell_state)
    allfrac = cs.value_counts(normalize=True)
    out["R10_overall"] = {
        "state_fractions": {k: round(float(v), 4) for k, v in allfrac.items()},
        "frac_naive_side": float(cs.map(coarse_of).eq("naive_side").mean()),
        "frac_memory": float(cs.map(coarse_of).eq("memory").mean()),
        "frac_unassigned": float(cs.eq("unassigned").mean()),
    }
    out["R10_verdict"] = G.placement_verdict(out["R10_overall"]["frac_naive_side"],
                                             out["R10_overall"]["frac_memory"])
    out["G5"] = G.g5(out["per_donor"]["M102"]["frac_cells_naive_side_coarse_top"])
    b_counts = cs[cs != "unassigned"].value_counts()
    out["B_arm_states_ge50"] = b_counts[b_counts >= 50].index.tolist()
    cs.to_csv(f"{WORK}/B_cell_state.csv", header=["state"])
    json.dump(out["B_arm_states_ge50"], open(f"{WORK}/B_states.json", "w", encoding="utf-8"), ensure_ascii=False)
    return cs


# ======================================================================= 相減
def residual_arms(ref, cell_state, res_out):
    mcl = sc.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad")
    common = ref.var_names.intersection(mcl.var_names)
    r = ref[:, common].copy()
    mcl = mcl[:, common].copy()
    hv = M15.build_matching_genes(r, n_hvg=2000)
    P_all = M15.pseudobulk(r, "annotation", "donor_id", min_cells=10)
    del r
    hv_use = [g for g in hv if g in P_all.columns]
    Pfull = P_all[common].values.astype(np.float32)
    X = mcl.X.tocsr() if sp.issparse(mcl.X) else sp.csr_matrix(mcl.X)
    tum = (mcl.obs.is_tumor.astype(str) == "True").values
    non = ~tum
    Q = M15.dense(mcl[:, hv_use].X).astype(np.float32)
    C, W = M15.soft_match(Q, P_all[hv_use].values.astype(np.float32), topk=5)

    def colmean(mask):
        return np.asarray(X[np.flatnonzero(mask)].mean(0)).ravel()

    obs_t, obs_n = colmean(tum), colmean(non)
    exp_A_t = W[tum].mean(0) @ Pfull
    exp_A_n = W[non].mean(0) @ Pfull
    resid_non = obs_n - exp_A_n

    # B：群層級硬指派（unassigned 不進）
    cs = cell_state.reindex(mcl.obs_names)
    bmask = tum & cs.notna().values & (cs != "unassigned").values
    states = list(P_all.index)
    cnt = cs[bmask].value_counts()
    wB = np.zeros(len(states), np.float64)
    for s, c in cnt.items():
        wB[states.index(s)] = c
    exp_B_t = (wB / wB.sum()) @ Pfull
    obs_B_t = colmean(bmask)

    # C：只限原文區間
    iv = [s for s in INTERVAL if s in states]
    ii = [states.index(s) for s in iv]
    CC, WC = M15.soft_match(Q, P_all.iloc[ii][hv_use].values.astype(np.float32), topk=5)
    exp_C_t = WC[tum].mean(0) @ Pfull[ii]
    C_argmax = pd.Series(np.array(iv)[CC[tum].argmax(1)]).value_counts(normalize=True)

    genes = np.array(common)
    tabs = {}
    for arm, o_t, e_t in (("A", obs_t, exp_A_t), ("B", obs_B_t, exp_B_t), ("C", obs_t, exp_C_t)):
        df = pd.DataFrame({"gene": genes, "mean_observed": o_t, "mean_expected": e_t,
                           "mean_residual_tum": o_t - e_t, "mean_residual_non": resid_non})
        df["resid_tumor_specific"] = df.mean_residual_tum - df.mean_residual_non
        df.to_csv(f"{WORK}/resid_{arm}.csv.gz", index=False, compression="gzip")
        tabs[arm] = df.set_index("gene")

    # ---------------- G3（先過才比較）
    ref15 = pd.read_csv(f"{RES}/15_gene_residual_tumor_specific.csv").set_index("gene")
    cg = ref15.index.intersection(tabs["A"].index)
    rho3 = spearmanr(ref15.loc[cg, "resid_tumor_specific"], tabs["A"].loc[cg, "resid_tumor_specific"]).correlation
    slc_d = float(tabs["A"].loc["SLC7A11", "mean_expected"] - ref15.loc["SLC7A11", "mean_expected"])
    res_out["G3"] = G.g3(rho3, slc_d)
    log("G3:", res_out["G3"])
    if not res_out["G3"]["pass"]:
        res_out["verdict"] = "VOID_residual_does_not_reproduce"
        return
    expressed = tabs["A"].index[tabs["A"].mean_observed > 0.05]
    top_A = set(tabs["A"].loc[expressed].resid_tumor_specific.sort_values(ascending=False).index[:100])
    for arm in ("B", "C"):
        t = tabs[arm]
        rho = spearmanr(tabs["A"].loc[expressed, "resid_tumor_specific"],
                        t.loc[expressed, "resid_tumor_specific"]).correlation
        top = set(t.loc[expressed].resid_tumor_specific.sort_values(ascending=False).index[:100])
        e, o = float(t.loc["SLC7A11", "mean_expected"]), float(t.loc["SLC7A11", "mean_observed"])
        ax = [g for g in AXIS if g in t.index]
        same = int(sum(np.sign(t.loc[g, "resid_tumor_specific"]) == np.sign(tabs["A"].loc[g, "resid_tumor_specific"])
                       for g in ax))
        res_out[arm] = {
            "R1_spearman_vs_A": float(rho), "R1_verdict": G.resid_verdict(rho),
            "R2_top100_overlap_with_A": len(top & top_A),
            "R3_SLC7A11": {"expected": e, "observed": o, "ratio": o / max(e, 1e-9),
                           "verdict": G.window_verdict(e, o / max(e, 1e-9))},
            "R4_axis_sign_agree": f"{same}/{len(ax)}",
            "axis_resid": {g: round(float(t.loc[g, "resid_tumor_specific"]), 4) for g in ax},
            "top_gained_genes_not_in_A_top100": sorted(top - top_A)[:40],
        }
        log(f"{arm}: R1 {rho:.3f}；top100 交集 {len(top & top_A)}；SLC7A11 期望 {e:.4f} 觀測 {o:.4f}")
    res_out["A"] = {"R3_SLC7A11": {"expected": float(tabs["A"].loc["SLC7A11", "mean_expected"]),
                                   "observed": float(tabs["A"].loc["SLC7A11", "mean_observed"])},
                    "axis_resid": {g: round(float(tabs["A"].loc[g, "resid_tumor_specific"]), 4)
                                   for g in AXIS if g in tabs["A"].index}}
    res_out["n_expressed_genes"] = int(len(expressed))
    res_out["B_n_tumour_cells_used"] = int(bmask.sum())
    res_out["C_argmax_fractions_tumour"] = {k: round(float(v), 4) for k, v in C_argmax.items()}
    res_out["P2_slc7a11_window_both"] = bool(res_out["B"]["R3_SLC7A11"]["verdict"] == "維持"
                                             and res_out["C"]["R3_SLC7A11"]["verdict"] == "維持")
    res_out["P3_C_resid_stable"] = bool(res_out["C"]["R1_spearman_vs_A"] >= 0.8)


def main():
    out = {"step": 345, "prereg": "results/345_PREREGISTRATION.md"}
    ref = load_ref()
    states = list(pd.read_csv(f"{RES}/15_normal_state_pseudobulk.csv", index_col=0, usecols=[0]).index)
    log("參考", ref.shape, "狀態", len(states))
    log("建立全體標記（6 位捐贈者）")
    markers = derive_markers(ref, states)
    json.dump(markers, open(f"{WORK}/markers_all_donors.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    out["n_markers_per_state"] = {k: len(v) for k, v in markers.items()}
    log("腫瘤：原文方法的群層級註釋")
    cs = tumour_annotation(markers, out)
    log("R10:", out["R10_overall"], out["R10_verdict"], "G5:", out["G5"])
    json.dump(out, open(f"{RES}/345_paper_method.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    log("G4：保留捐贈者驗證")
    heldout_validation(ref, states, out)
    log("G4:", out["G4"], "相關法:", {k: out["G4_corr_step15_same_test"][k]
                                    for k in ("naive_to_memory", "memory_to_naive")})
    out["B_arm_valid"] = bool(out["G4"]["pass"])
    out["B_arm_label"] = "重現原文方法" if out["G5"]["pass"] else "本專案的操作化（G5 未過，不得稱為重現原文）"
    out["P1_naive_side_majority"] = bool(out["R10_overall"]["frac_naive_side"] > 0.5)
    json.dump(out, open(f"{RES}/345_paper_method.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    log("相減三臂")
    res_out = {"step": 345, "prereg": "results/345_PREREGISTRATION.md"}
    residual_arms(ref, cs, res_out)
    json.dump(res_out, open(f"{RES}/345_residual_compare.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    log("DONE")


if __name__ == "__main__":
    main()
