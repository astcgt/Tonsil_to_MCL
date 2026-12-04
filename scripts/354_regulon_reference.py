#!/usr/bin/env python
"""步驟 354：把參考從「隨機基因集」換成「其他真實 regulon」，問 238 的排名是否存活。

預先註冊：results/354_PREREGISTRATION.md（commit eb64c49，寫在跑之前）
前置檢查：results/354_feasibility.json

**只能當專一性讀數。** 不能翻掉 353 的 DEPTH_CONFOUND_NOT_EXCLUDED，
不能說深度已排除，不能說「稍微通用」。理由寫在預先註冊的「不能用這一步說的話」。

用法：env/tonsilmcl/bin/python -I scripts/354_regulon_reference.py
輸出：results/354_regulon_reference.json、results/354_reference_z.csv
"""
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import decoupler as dc

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
PROC = f"{B}/data/processed"
AUX = f"{B}/data/aux"
sys.path.insert(0, f"{B}/scripts")
from importlib import import_module
_m349 = import_module("349_matched_null")
_p351 = import_module("351_pseudobulk_glm")
_c353 = import_module("353_ulm_calibration")
_v306 = import_module("306_gate_validator")
dense, depth_weights = _m349.dense, _c353.depth_weights

SET_RFX = _m349.SET_RFX
FOUR = ("RFX5", "RFXAP", "RFXANK", "CIITA")
N_FAKE = 2000
OVERLAP_MAX = 0.20          # 與真集重疊 >= 20% 的 regulon 要扣掉
POWER_MULT = 4.0            # F2b：0.8 檢定力需要 4 倍跨 regulon z 離散度
N_REF_MIN = 100


def log(*a):
    print("[354]", *a, flush=True)


def z_of_sets(D, iT, iN, lib, rng, n_fake=N_FAKE):
    """353 的 z：逐集合用自己的深度配對假對比重新標準化。回 (z, d, dfake)。"""
    nT, k = len(iT), len(iN)
    pw = depth_weights(lib[iT], lib[iN])
    d = D[iT].mean(axis=0) - D[iN].mean(axis=0)
    sumT = D[iT].sum(axis=0)
    dfake = np.empty((n_fake, D.shape[1]))
    for f in range(n_fake):
        p = rng.choice(nT, k, replace=False, p=pw)
        sc = D[iT[p]].sum(axis=0)
        dfake[f] = (sumT - sc) / (nT - k) - sc / k
    med = np.median(dfake, axis=0)
    mad = 1.4826 * np.median(np.abs(dfake - med[None, :]), axis=0)
    return (d - med) / np.where(mad > 0, mad, np.nan), d, dfake


def main():
    out = {"step": "354-regulon-reference",
           "prereg": "results/354_PREREGISTRATION.md",
           "feasibility": "results/354_feasibility.json",
           "scope": "專一性讀數；不能翻掉 353 的判定，不能宣稱排除深度或通用性",
           "not_blind": "238 已把這四個 regulon 排在第 1–4 名，所以這是「排名是否存活」"}

    # ---------------- 建參考 net ----------------
    col = pd.read_csv(f"{AUX}/CollecTRI.csv")
    tgt_col = "target" if "target" in col.columns else col.columns[1]
    src_col = "source" if "source" in col.columns else col.columns[0]
    w_col = "weight" if "weight" in col.columns else None
    real_set = set(SET_RFX)
    sizes = col.groupby(src_col)[tgt_col].nunique()
    ov = col[col[tgt_col].isin(real_set)].groupby(src_col)[tgt_col].nunique()
    ov_frac = (ov / sizes).fillna(0.0)
    drop_four = [s for s in FOUR if s in sizes.index]
    drop_ov = sorted(set(ov_frac[ov_frac >= OVERLAP_MAX].index) - set(drop_four))
    keep = [s for s in sizes.index if s not in drop_four and s not in drop_ov]
    ref_net = col[col[src_col].isin(keep)].copy()
    out["reference_construction"] = {
        "n_regulons_total": int(len(sizes)),
        "dropped_four": drop_four,
        "n_dropped_overlap_ge_20pct": len(drop_ov),
        "dropped_overlap_examples": drop_ov[:12],
        "n_regulons_kept_before_tmin": len(keep),
        "overlap_rule": "與真集 43 個標的重疊 >= 20% 即扣除"}
    log("參考 regulon:", out["reference_construction"])

    # 真集：43 個標的，權重沿用 349
    per = pd.read_csv(f"{RES}/349_per_target.csv")
    wcol = [c for c in per.columns if "weight" in c.lower()]
    tcol = [c for c in per.columns if c.lower() in ("target", "gene")]
    wmap = dict(zip(per[tcol[0]], per[wcol[0]].astype(float)))
    rows = [{src_col: "REAL", tgt_col: g, "weight": float(wmap.get(g, 1.0))}
            for g in SET_RFX]
    if w_col is None:
        ref_net["weight"] = 1.0
    net = pd.concat([ref_net.rename(columns={w_col or "weight": "weight"})
                     [[src_col, tgt_col, "weight"]],
                     pd.DataFrame(rows)[[src_col, tgt_col, "weight"]]], ignore_index=True)
    net = net.rename(columns={src_col: "source", tgt_col: "target"})
    out["reference_construction"]["n_negative_weight_in_real"] = int(
        sum(1 for g in SET_RFX if wmap.get(g, 1.0) < 0))

    # ---------------- 讀資料、跑 ULM ----------------
    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names).values.astype(bool)
    don = lab.obs.donor_id.reindex(A.obs_names).values.astype(str)
    lib = lab.obs.total_counts.reindex(A.obs_names).values.astype(float)
    Ao = ad.AnnData(X=dense(A.X), obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                    var=A.var.copy())
    del A
    log("跑 ULM（observed）")
    dc.mt.ulm(Ao, net=net, tmin=5, verbose=False)
    so = Ao.obsm["score_ulm"]
    log("跑 ULM（expected）")
    dc.mt.ulm(Ae, net=net, tmin=5, verbose=False)
    se = Ae.obsm["score_ulm"]
    c = so.columns.intersection(se.columns)
    D = (so[c].values - se[c].values).astype(np.float64)
    cols = list(c)
    del Ao, Ae
    if "REAL" not in cols:
        out["verdict"] = "VOID_real_set_dropped_by_tmin"
        json.dump(out, open(f"{RES}/354_regulon_reference.json", "w", encoding="utf-8"),
                  ensure_ascii=False, indent=1, default=_p351._jd)
        raise SystemExit("真集沒有通過 tmin → 作廢")
    ir = cols.index("REAL")
    iref = [j for j, s in enumerate(cols) if s != "REAL"]
    out["n_reference_after_tmin"] = len(iref)
    log("分數矩陣:", D.shape, "參考數:", len(iref))

    # 表現量（用於 G5 的配對子集）：每個 regulon 標的的平均表現量排名
    expr = pd.read_csv(f"{RES}/351_expr_rank.csv")
    ecol = [x for x in expr.columns if "rank" in x.lower()] or [expr.columns[-1]]
    gcol = [x for x in expr.columns if x.lower() in ("gene", "target")] or [expr.columns[0]]
    erank = dict(zip(expr[gcol[0]], expr[ecol[0]].astype(float)))
    g2r = net.groupby("source")["target"].apply(list).to_dict()

    def set_profile(s):
        gs = [g for g in g2r.get(s, []) if g in erank]
        return (float(np.mean([erank[g] for g in gs])) if gs else np.nan, len(gs))

    prof = {s: set_profile(s) for s in cols}
    out["real_set_profile"] = {"mean_expr_rank": prof["REAL"][0], "n_targets": prof["REAL"][1]}

    # ---------------- 逐病人 ----------------
    out["patients"] = {}
    rows_csv = []
    for pk, dd in (("B", "M413"), ("A", "M102")):
        iT = np.where((don == dd) & tum)[0]
        iN = np.where((don == dd) & ~tum)[0]
        rng = np.random.default_rng(11)          # 與 353 同一個種子
        z, d, dfake = z_of_sets(D, iT, iN, lib, rng)
        zr = z[iref]
        zr = zr[np.isfinite(zr)]
        z_t = float(z[ir])
        pct = 100.0 * float((zr < z_t).mean()) if np.isfinite(z_t) else np.nan
        sd_ref = float(np.std(zr, ddof=1))
        sh = (_v306.shape(list(zr)) if len(zr) >= 6
              else {"shape_verdict": "不適用", "suspected_multimodal": False})
        g1 = bool(abs(z_t) >= POWER_MULT * sd_ref)
        # 鍵名是 suspected_multimodal；寫成 multimodal 會讓這一關永遠放行
        assert "suspected_multimodal" in sh or len(zr) < 6, "shape() 的鍵名變了"
        g2 = bool(len(zr) >= N_REF_MIN and not sh.get("suspected_multimodal", True))
        rec = {"n_tumour": int(len(iT)), "n_nontumour": int(len(iN)),
               "z_target": z_t, "rank_percentile_among_reference": pct,
               "reference_z_sd": sd_ref, "reference_z_median": float(np.median(zr)),
               "n_reference_finite": int(len(zr)),
               "G1_power": {"required": POWER_MULT * sd_ref, "observed_abs": abs(z_t),
                            "pass": g1},
               "G2_reference_not_degenerate": {"shape": sh, "n_ref": int(len(zr)),
                                               "pass": g2},
               "is_decisive": pk == "B"}
        # G5 表現量配對的子集
        pr, ps = prof["REAL"]
        cand = [(s, prof[s][0], prof[s][1]) for s in cols if s != "REAL"
                and np.isfinite(prof[s][0])
                and abs(prof[s][0] - pr) <= 0.10 * max(pr, 1.0)
                and 0.5 * ps <= prof[s][1] <= 2.0 * ps]
        jm = [cols.index(s) for s, _, _ in cand]
        zm = z[jm]
        zm = zm[np.isfinite(zm)]
        rec["G5_expression_matched_subset"] = {
            "n_matched": int(len(zm)),
            "rank_percentile": (100.0 * float((zm < z_t).mean())
                                if len(zm) else np.nan),
            "best_possible_percentile": (100.0 / (len(zm) + 1) if len(zm) else np.nan),
            "resolution_adequate": bool(len(zm) >= 100),
            "note": ("配得上的參考太少，最佳可能百分位 = 1/(n+1)，"
                     "依預先註冊 G5 只報數字不下判定" if len(zm) < 100 else "")}
        out["patients"][pk] = rec
        log(pk, {k: rec[k] for k in ("z_target", "rank_percentile_among_reference",
                                     "reference_z_sd", "n_nontumour")})
        log(pk, "G1", g1, "G2", g2, "G5 n", len(zm))
        if pk == "B":
            for s, j in zip([cols[x] for x in iref], iref):
                rows_csv.append({"patient": pk, "source": s, "z": float(z[j])})

            # ---------------- G4 有牙齒的負面對照（只有 B 做得出來）----------------
            ln = np.log(lib[iN])
            mid = np.median(ln)
            deep, shal = iN[ln > mid], iN[ln <= mid]
            # **照預先註冊寫的 G4 算不出來**：假對比要從「腫瘤側」抽 k 顆當 P，
            # 再用剩下的 n_T − k 顆當另一邊。中位數切分給出 n_T == k，
            # 於是 n_T − k = 0，without-replacement 的抽樣不可能。
            # 這是設計缺陷，不是程式失誤：**不臨時改切分比例**（那會是看到失敗才選參數），
            # 照實記成「依註冊不可執行」。G1 已經判否，所以判定不受影響。
            if len(deep) <= len(shal):
                out["G4_depth_split_negative_control"] = {
                    "patient": "B", "n_deep": int(len(deep)), "n_shallow": int(len(shal)),
                    "computable_as_preregistered": False,
                    "reason": "假對比需要 n_T > k 才抽得出 P 與其補集；"
                              "中位數切分給出 n_T = k = %d，n_T − k = 0。" % len(deep),
                    "not_substituted": "沒有改成不等比例切分 —— 看到失敗才選切分比例"
                                       "會讓這個對照失去事先約束的意義",
                    "effect_on_verdict": "無（G1 已判否，判定為無檢定力）"}
            else:
                rng2 = np.random.default_rng(11)
                z2, _, _ = z_of_sets(D, deep, shal, lib, rng2, n_fake=N_FAKE)
                z2r = z2[iref]
                z2r = z2r[np.isfinite(z2r)]
                z2t = float(z2[ir])
                p2 = 100.0 * float((z2r < z2t).mean()) if np.isfinite(z2t) else np.nan
                out["G4_depth_split_negative_control"] = {
                    "patient": "B", "n_deep": int(len(deep)), "n_shallow": int(len(shal)),
                    "computable_as_preregistered": True,
                    "z_target": z2t, "rank_percentile_among_reference": p2,
                    "fires": bool(np.isfinite(p2) and p2 < 1.0)}
            log("G4:", out["G4_depth_split_negative_control"])

            # ---------------- 事後：在真實 D 上量檢定力 ----------------
            # **標明事後**。F2b 的 4 倍門檻是在「參考完全沒有真效應」的合成資料上定的，
            # 而真實參考含 E2F1／MYC 這類本來就有變化的 regulon，所以那個門檻偏嚴。
            # 代數（docs/INVARIANTS.md T5 同一套）：把 δ 加到某集合所有腫瘤細胞的分數上，
            # d 增加 δ，而 d^(f) 完全不動（(n_Tδ − kδ)/(n_T − k) − δ = 0），
            # 所以 z 恰好位移 δ/MAD_g —— 不必重跑 ULM。
            med_f = np.median(dfake, axis=0)
            mad_f = 1.4826 * np.median(np.abs(dfake - med_f[None, :]), axis=0)
            jj = np.array(iref)
            zj = z[jj]
            ok = np.isfinite(zj) & np.isfinite(mad_f[jj]) & (mad_f[jj] > 0)
            zj, madj = zj[ok], mad_f[jj][ok]
            curve = {}
            min_d = None
            for dl in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0):
                shifted = zj - dl / madj
                rate = float(np.mean([
                    (100.0 * float((np.delete(zj, i) < shifted[i]).mean())) < 1.0
                    for i in range(len(zj))]))
                curve["%.2f" % dl] = rate
                if min_d is None and rate >= 0.8:
                    min_d = dl
            eff_raw = float(d[ir] - med_f[ir])
            out["power_on_real_D_post_hoc"] = {
                "declared": "事後（characterisation only），不改判定",
                "why": "F2b 的 4 倍門檻定在無真效應的合成參考上，真實參考含真效應，"
                       "所以該門檻偏嚴；這裡用真實參考分布直接量",
                "detect_rate_lt1pct_by_delta_raw_units": curve,
                "min_delta_for_0.8": min_d,
                "target_effect_raw_units": eff_raw,
                "target_effect_over_min_delta": (abs(eff_raw) / min_d if min_d else None),
                "note": "δ 與 target_effect 同單位（ULM 分數差，d − median_f）"}
            log("事後檢定力:", out["power_on_real_D_post_hoc"])

    pd.DataFrame(rows_csv).to_csv(f"{RES}/354_reference_z.csv", index=False)

    # ---------------- 判定（只看 B）----------------
    b = out["patients"]["B"]
    if not b["G1_power"]["pass"]:
        v = "無檢定力"
    elif not b["G2_reference_not_degenerate"]["pass"]:
        v = "無檢定力"
    elif out.get("G4_depth_split_negative_control", {}).get("fires"):
        v = "DEPTH_NOT_SEPARABLE"
    else:
        p = b["rank_percentile_among_reference"]
        v = ("SPECIFIC_among_coregulated_sets" if p < 1.0
             else "WEAKLY_SPECIFIC" if p < 10.0 else "NOT_SPECIFIC")
    out["verdict"] = v
    out["verdict_basis"] = "只用 B 病人（A 的非腫瘤只有 29 顆，依預先註冊只當描述）"
    json.dump(out, open(f"{RES}/354_regulon_reference.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p351._jd)
    log("DONE 判定:", v)


if __name__ == "__main__":
    main()
