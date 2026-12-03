#!/usr/bin/env python
"""步驟 347b：同 347，但圖譜 peak 與 Calderon peak 以「互相重疊 ≥ 50%」對應，L1 改問 B 細胞會開的 peak，並加 L1b 標籤精確度。

預先註冊：results/347b_PREREGISTRATION.md（commit 1c41335）；其餘定義照 results/347_PREREGISTRATION.md（commit 2e7f2d6）。
用法：env/tonsilmcl/bin/python -I scripts/347b_activation_control.py
輸出：results/347b_activation_control.json
"""
import importlib.util
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.dirname(HERE)


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


M = _load("m347", "347_activation_control.py")
EXT, PROC, RES = M.EXT, M.PROC, M.RES
OUT = f"{RES}/347b_activation_control.json"
TOP_B = 50_000
L1_RATIO = 3.0
L1B_MIN = 0.7
log = M.log


# ------------------------------------------------------------------ 純函數（gatetest 會呼叫）
def recip_pairs(atlas, chrom, s38, e38, min_frac=0.5, shift=0, cand_win=1500):
    """Calderon peak [s38, e38)（已轉 hg38）與圖譜 peak 互相重疊 ≥ min_frac 的配對 → (cal_idx, atlas_row)。"""
    mid = (s38 + e38) // 2 + shift
    cc, aa = M.overlap_map(atlas, chrom, mid, win=cand_win)
    a_s, a_e = atlas.start.values[aa], atlas.end.values[aa]
    b_s, b_e = s38[cc] + shift, e38[cc] + shift
    ov = np.minimum(a_e, b_e) - np.maximum(a_s, b_s)
    good = (ov >= min_frac * (a_e - a_s)) & (ov >= min_frac * (b_e - b_s)) & (ov > 0)
    return cc[good], aa[good]


def precision(c, s):
    """覆蓋率 c、平移對照 s → 估計的標籤精確度（真對應佔覆蓋的比例）。"""
    return (c - s * (1 - c)) / c if c > 0 else float("nan")


def l1(frac, frac_shift):
    return {"frac_overlap_topB": frac, "frac_overlap_topB_shift50kb": frac_shift,
            "pass": bool(frac >= 0.5 and frac >= L1_RATIO * max(frac_shift, 1e-9))}


def l1b(c, s):
    p = precision(c, s)
    return {"coverage_link_peaks": c, "coverage_shift50kb": s, "precision": p, "pass": bool(p >= L1B_MIN)}


# ------------------------------------------------------------------ 主流程
def peak_activation(cal_idx, atlas_rows, atlas, lfc):
    """每個圖譜 pid：對應者中平均 lfc 最大者的值、三位是否都 > 0、是否都 < 0。"""
    m = lfc.mean(1)
    df = pd.DataFrame({"pid": atlas.pid.values[atlas_rows], "m": m[cal_idx],
                       "allpos": (lfc[cal_idx] > 0).all(1), "allneg": (lfc[cal_idx] < 0).all(1)})
    df = df.sort_values("m", ascending=False).drop_duplicates("pid").set_index("pid")
    na = len(atlas)
    pk_m = np.full(na, np.nan)
    pk_pos = np.zeros(na, bool)
    pk_neg = np.zeros(na, bool)
    pk_m[df.index.values] = df.m.values
    pk_pos[df.index.values] = df.allpos.values
    pk_neg[df.index.values] = df.allneg.values
    cov = ~np.isnan(pk_m)
    return pk_m, pk_pos, pk_neg, cov, M.stratum(np.nan_to_num(pk_m, nan=0.0), pk_pos, cov)


def r1_block(strat, ent_pid, y, g, ap1, ex_all, rng, n_null):
    st_e = strat[ent_pid]
    strata = {s: M.family_enr(y[st_e == s], g[st_e == s], ap1[st_e == s]) for s in ("UP", "NOTUP", "AMBIG", "NOCOV")}
    for s in strata:
        strata[s]["n_entries"] = int((st_e == s).sum())
    rks = M.null_rk(y, g, ap1, st_e == "NOTUP", ex_all, rng, n_null) if (st_e == "NOTUP").sum() else np.array([np.nan])
    null = {"p2.5": float(np.nanpercentile(rks, 2.5)), "median": float(np.nanmedian(rks)),
            "p97.5": float(np.nanpercentile(rks, 97.5))}
    v = M.verdict(ex_all, strata["NOTUP"], strata["UP"], null["p2.5"])
    return {"strata": strata, "Rk": strata["NOTUP"]["excess"] / ex_all, "null_Rk": null, "verdict": v,
            "L2_frac_entries_covered": float((st_e != "NOCOV").mean())}, rks


def main():
    M345 = _load("m345", "345_rewiring_arms.py")
    S306 = _load("s306", "306_gate_validator.py")
    out = {"step": "347b", "prereg": "results/347b_PREREGISTRATION.md", "prereg_commit": "1c41335",
           "base_prereg": "results/347_PREREGISTRATION.md"}
    rng = np.random.default_rng(0)

    log("讀 Calderon ATAC")
    C = pd.read_csv(f"{EXT}/GSE118189_ATAC_counts.txt.gz", sep="\t", index_col=0)
    cpm = C / C.sum(0) * 1e6

    def lfc_of(ct):
        return np.stack([np.log2(cpm[f"{d}-{ct}-S"].values + 1) - np.log2(cpm[f"{d}-{ct}-U"].values + 1)
                         for d in M.NAIVE_DONORS], 1)

    lfc = lfc_of("Naive_B")
    bacc = cpm[[c for c in C.columns if "-Naive_B-" in c]].mean(1).values
    co = C.index.str.extract(r"^(chr[^_]+)_(\d+)_(\d+)$")
    c19 = co[0].values
    s19, e19 = co[1].astype(np.int64).values, co[2].astype(np.int64).values
    chains = M.parse_chain(f"{EXT}/hg19ToHg38.over.chain.gz")
    cm, pm = M.lift_points(chains, c19, (s19 + e19) // 2)
    cs, ps = M.lift_points(chains, c19, s19)
    ce, pe = M.lift_points(chains, c19, e19 - 1)
    ok_mid = pm >= 0
    ok_both = (ps >= 0) & (pe >= 0) & (cs == ce) & (pe > ps) & ((pe - ps) < 2 * (e19 - s19))
    out["n_calderon_peaks"], out["n_lifted_mid"], out["n_lifted_both_ends"] = int(len(C)), int(ok_mid.sum()), int(ok_both.sum())

    atlas = pd.read_csv(f"{PROC}/atlas_peaks_sorted.csv")
    assert atlas.pid.is_unique and atlas.pid.min() == 0 and atlas.pid.max() == len(atlas) - 1

    # L1：B 細胞會開的前 5 萬
    top = np.zeros(len(C), bool)
    top[np.argsort(-bacc)[:TOP_B]] = True
    li = np.flatnonzero(ok_mid & top)
    cc, _ = M.overlap_map(atlas, cm[li].astype(str), pm[li])
    cc_s, _ = M.overlap_map(atlas, cm[li].astype(str), pm[li] + M.SHIFT)
    out["L1"] = l1(len(np.unique(cc)) / len(li), len(np.unique(cc_s)) / len(li))
    log("L1", out["L1"])
    if not out["L1"]["pass"]:
        out["verdict"] = "VOID_liftover"
        json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        return

    # 互相重疊的對應
    lb = np.flatnonzero(ok_both)
    s38, e38 = ps[lb], pe[lb] + 1
    ch38 = cs[lb].astype(str)
    rc, ra = recip_pairs(atlas, ch38, s38, e38)
    _, ra_s = recip_pairs(atlas, ch38, s38, e38, shift=M.SHIFT)
    R52 = pd.read_csv(f"{RES}/52_rewiring.csv.gz")
    gp = set(R52.peak_id[R52.gained].astype(int))
    lp = set(R52.peak_id[R52.lost].astype(int))
    lk = gp | lp
    cov_pid = set(atlas.pid.values[np.unique(ra)])
    cov_pid_s = set(atlas.pid.values[np.unique(ra_s)])
    out["L1b"] = l1b(len(lk & cov_pid) / len(lk), len(lk & cov_pid_s) / len(lk))
    log("L1b", out["L1b"])
    if not out["L1b"]["pass"]:
        out["verdict"] = "VOID_labels_mostly_chance"
        json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        return

    pk_m, pk_pos, pk_neg, cov, strat = peak_activation(rc, ra, atlas, lfc[lb])
    out["atlas_peaks_by_stratum"] = pd.Series(strat).value_counts().to_dict()

    motifs = M345.universe()
    H = M345.ensure_hits(lk, atlas, motifs)
    gc = M345.ensure_gc(lk, atlas)
    T, ent, Hm = M345.enrich(gp, lp, H, gc, motifs)
    fam_ref = M345.family_pooled(ent, Hm, motifs, M345.FAMILY["AP1_MARE"])
    cols = [j for j, m in enumerate(motifs) if re.match(M345.FAMILY["AP1_MARE"], m)]
    ap1 = Hm[:, cols].any(1)
    y, g = ent.y.values, ent.gc.values
    ent_pid = ent.pid.values.astype(int)
    R0 = M.family_enr(y, g, ap1)
    assert abs(R0["enr"] - fam_ref["enr"]) < 1e-9
    out["R0_all"] = R0
    ex_all = R0["excess"]

    # L3
    Hall = pd.read_csv(f"{RES}/79_peak_motif_hits.csv.gz", index_col=0)[motifs]
    Hall.index = Hall.index.astype(int)
    hp = Hall.index.values
    ap1_pk = Hall.iloc[:, cols].any(axis=1).values
    gc_pk = M345.ensure_gc(set(hp), atlas).reindex(hp).values
    ratio = M.gc_matched_ratio(gc_pk, ap1_pk, strat[hp] == "UP", strat[hp] == "NOTUP")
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

    out["L3"] = M.l3(ratio, grp("Naive_B", "IRF4")["lfc"])
    log("L3", out["L3"])
    if not out["L3"]["pass"]:
        out["verdict"] = "VOID_activation_axis_misses_AP1"
        json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
        return

    # R1／R2（主）
    r1, rks = r1_block(strat, ent_pid, y, g, ap1, ex_all, rng, M.N_NULL)
    sh = S306.shape(list(rks))
    r1["null_Rk"]["shape"] = sh if isinstance(sh, dict) else str(sh)
    r1["L4_pass"] = bool(r1["strata"]["NOTUP"]["n"] >= 300)
    r1["L2_pass"] = bool(r1["L2_frac_entries_covered"] >= 0.6)
    out["R1"] = r1
    out["verdict"] = r1["verdict"]
    log("R1", {k: r1[k] for k in ("Rk", "verdict", "L2_frac_entries_covered")}, r1["strata"]["NOTUP"])

    # R3 劑量反應（只用有對應的條目）
    vb = M.dose_bin(np.nan_to_num(pk_m[ent_pid], nan=0.0))
    cov_e = cov[ent_pid]
    r3 = {}
    for k, nm in enumerate(M.BIN_NAMES):
        msk = cov_e & (vb == k)
        r3[nm] = M.family_enr(y[msk], g[msk], ap1[msk]) if msk.sum() >= 50 else {"n": int(ap1[msk].sum()), "excess": None}
    ex = [r3[nm]["excess"] for nm in M.BIN_NAMES]
    okb = [i for i, e in enumerate(ex) if e is not None and not np.isnan(e)]
    out["R3_dose"] = {"bins": r3, "spearman_bin_vs_excess":
                      float(spearmanr(okb, [ex[i] for i in okb]).correlation) if len(okb) >= 3 else None}
    log("R3", out["R3_dose"]["spearman_bin_vs_excess"])

    # S1：347 原本的中點 ±250 規則；S2：bulk B 定義活化
    lm = np.flatnonzero(ok_mid)
    mc, ma = M.overlap_map(atlas, cm[lm].astype(str), pm[lm])
    *_, strat_s1 = peak_activation(mc, ma, atlas, lfc[lm])
    s1, _ = r1_block(strat_s1, ent_pid, y, g, ap1, ex_all, rng, 200)
    *_, strat_s2 = peak_activation(rc, ra, atlas, lfc_of("Bulk_B")[lb])
    s2, _ = r1_block(strat_s2, ent_pid, y, g, ap1, ex_all, rng, 200)
    out["S1_midpoint_250"] = s1
    out["S2_bulkB"] = s2
    log("S1", s1["Rk"], s1["verdict"], "S2", s2["Rk"], s2["verdict"])

    # R4 同平台活化分數
    up_ids = np.flatnonzero(strat == "UP")
    up_ids = up_ids[np.argsort(-pk_m[up_ids])][:M.N_SCORE]
    dn_ids = np.flatnonzero(cov & (pk_m <= M.DOWN_LFC) & pk_neg)
    dn_ids = dn_ids[np.argsort(pk_m[dn_ids])][:M.N_SCORE]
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
    R = ad.read_h5ad(f"{PROC}/ref_normalB_multiome.h5ad", backed="r")
    assert (R.obs_names == Aa.obs_names).all()
    st = R.obs.annotation.astype(str).values
    Xa = Aa.X.tocsr()
    ref = {s: score(np.asarray(Xa[np.flatnonzero(st == s)].sum(0)).ravel()) for s in sorted(set(st)) if (st == s).sum() >= 50}
    o = pd.read_csv(f"{RES}/15_mcl_obs.csv", index_col=0)
    mats, cells = [], []
    for d in ("M102", "M413"):
        mats.append(sp.load_npz(f"{PROC}/mcl_atac_atlaspeaks_{d}.npz"))
        cells += pd.read_csv(f"{PROC}/mcl_atac_atlaspeaks_{d}_cells.csv", header=None)[0].tolist()
    Ma = sp.vstack(mats).tocsr()
    assert Ma.shape[1] == len(atlas)
    oc = o.reindex(pd.Index(cells))
    oc["is_tumor"] = oc.is_tumor.astype(object).fillna(False).astype(bool)
    tum = {}
    for d in ("M102", "M413"):
        msk = ((oc.donor_id == d) & oc.is_tumor).values
        tum[d] = score(np.asarray(Ma[np.flatnonzero(msk)].sum(0)).ravel())
        tum[d]["n"] = int(msk.sum())
    mn = ((oc.donor_id == "M413") & (~oc.is_tumor)).values
    nontum = score(np.asarray(Ma[np.flatnonzero(mn)].sum(0)).ravel())
    nontum["n"] = int(mn.sum())
    t413 = np.flatnonzero(((oc.donor_id == "M413") & oc.is_tumor).values)
    sub = [score(np.asarray(Ma[rng.choice(t413, nontum["n"], replace=False)].sum(0)).ravel())["A"] for _ in range(200)]
    allA = np.array([x["A"] for x in ref.values()])
    out["R4"] = {"ref_states": ref, "tumour": tum, "M413_nontumour_B": nontum,
                 "V5_M413_tumour_subsampled_to_nontumour_n": {"p2.5": float(np.percentile(sub, 2.5)),
                                                             "median": float(np.median(sub)),
                                                             "p97.5": float(np.percentile(sub, 97.5))},
                 "tumour_minus_nontumour_M413": {d: tum[d]["A"] - nontum["A"] for d in tum},
                 "tumour_minus_ncsMBC": {d: tum[d]["A"] - ref["ncsMBC"]["A"] for d in tum},
                 "tumour_rank_among_ref_states": {d: f"{int((allA < tum[d]['A']).sum())}/{len(allA)}" for d in tum},
                 "NBC_early_activation_minus_NBC": ref["NBC early activation"]["A"] - ref["NBC"]["A"]}
    log("R4", {k: out["R4"][k] for k in ("tumour_minus_nontumour_M413", "tumour_minus_ncsMBC",
                                       "tumour_rank_among_ref_states", "NBC_early_activation_minus_NBC")})

    out["R5_rna_descriptive_not_blind"] = {ct: {gn: grp(ct, gn) for gn in ("SLC7A11", "SLC3A2", "IRF4")}
                                           for ct in ("Naive_B", "Mem_B", "Bulk_B", "Effector_CD4pos_T")}
    out["predictions"] = {
        "P1_L3_pass": bool(out["L3"]["pass"]),
        "P2_verdict_partial": out["verdict"] == "部分",
        "P3_dose_positive": bool((out["R3_dose"]["spearman_bin_vs_excess"] or 0) > 0),
        "P4_both_tumours_above_nontumour": bool(all(x > 0 for x in out["R4"]["tumour_minus_nontumour_M413"].values())),
    }
    json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    log("寫出", OUT)
    log(json.dumps({k: out[k] for k in ("verdict", "predictions")}, ensure_ascii=False))


if __name__ == "__main__":
    main()
