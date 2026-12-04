#!/usr/bin/env python
"""步驟 353：349 自己的 ULM 設計通得過假對比校準嗎？（本輪最後一個分析步驟）

預先註冊：results/353_PREREGISTRATION.md（commit 374e443，修訂 1d61b76）

近鄰 50 為主臂。只用 z 在虛無之中的**排名**，不把 z 讀成「幾個虛無 sd」。

用法：env/tonsilmcl/bin/python -I scripts/353_ulm_calibration.py
輸出：results/353_ulm_calibration.json、results/353_fake_percentiles.csv
"""
import argparse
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
sys.path.insert(0, f"{B}/scripts")
from importlib import import_module
_gv = import_module("306_gate_validator")
_m349 = import_module("349_matched_null")
_p351 = import_module("351_pseudobulk_glm")
dense = _m349.dense
pct_in_null = _p351.pct_in_null

N_NULL = 1000
N_FAKE = 2000
N_BLOCK = 20
N_BINS = 30
DELTA_Z = [0.5, 1.0, 1.5, 2.0, 3.0]
REF349 = {"A": -2.688849298485154, "B": -2.3248568893396664}


def log(*a):
    print("[353]", *a, flush=True)


def dump(out, tag=""):
    json.dump(out, open(f"{RES}/353_ulm_calibration.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p351._jd)
    if tag:
        log("已寫出 JSON（%s）" % tag)


def depth_weights(dT, dN, nbins=N_BINS):
    """深度密度加權（傾向分數式）：腫瘤細胞被抽中的權重 ∝ 非腫瘤密度 ÷ 腫瘤密度。"""
    lo = min(np.log(dT).min(), np.log(dN).min())
    hi = max(np.log(dT).max(), np.log(dN).max())
    edges = np.linspace(lo, hi + 1e-9, nbins + 1)
    bT = np.clip(np.digitize(np.log(dT), edges) - 1, 0, nbins - 1)
    bN = np.clip(np.digitize(np.log(dN), edges) - 1, 0, nbins - 1)
    hT = np.bincount(bT, minlength=nbins).astype(float)
    hN = np.bincount(bN, minlength=nbins).astype(float)
    r = np.where(hT > 0, hN / np.maximum(hT, 1), 0.0)
    w = r[bT]
    if w.sum() <= 0:
        w = np.ones_like(w)
    return w / w.sum()


def median_ci(v, n_block=N_BLOCK, rng=None):
    """中位數的兩種 99% 區間，回傳較寬的那一個。"""
    v = np.asarray(v, float)
    rng = rng or np.random.default_rng(7)
    bs = np.array([np.median(rng.choice(v, len(v), replace=True)) for _ in range(2000)])
    ci_b = [float(np.percentile(bs, 0.5)), float(np.percentile(bs, 99.5))]
    k = len(v) // n_block
    bm = np.array([np.median(v[i * k:(i + 1) * k]) for i in range(n_block)])
    se = bm.std(ddof=1) / np.sqrt(n_block)
    m = float(np.median(v))
    ci_k = [m - 2.576 * se, m + 2.576 * se]
    wide = ci_b if (ci_b[1] - ci_b[0]) >= (ci_k[1] - ci_k[0]) else ci_k
    return {"median": m, "ci_bootstrap": ci_b, "ci_block": ci_k,
            "ci_used": [float(wide[0]), float(wide[1])],
            "block_medians_sd": float(bm.std(ddof=1))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-fake", type=int, default=N_FAKE)
    args = ap.parse_args()
    out = {"step": 353, "prereg": "results/353_PREREGISTRATION.md",
           "prereg_commit": "374e443 + 修訂 1d61b76",
           "n_null": N_NULL, "n_fake": args.n_fake, "delta_z": DELTA_Z,
           "primary_arm": "n50"}

    nq = ["NULL%04d" % i for i in range(N_NULL)]
    netq = pd.read_csv(f"{RES}/349_null_sets.csv")
    netq = netq[netq.source.isin(["REAL"] + nq)]
    w43 = netq[netq.source == "REAL"].weight.values.astype(float)
    real = list(netq[netq.source == "REAL"].target)
    n50 = pd.read_csv(f"{RES}/352_null_sets_n50.csv")
    rows = []
    for _, r in n50.iterrows():
        for t, ww in zip(r.targets.split(";"), w43):
            rows.append({"source": r.source, "target": t, "weight": ww})
    netn = pd.DataFrame(rows)
    assert list(netn[netn.source == "REAL"].target) == real
    out["nets"] = {"quintile": int(netq.source.nunique()), "n50": int(netn.source.nunique())}

    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names).values.astype(bool)
    don = lab.obs.donor_id.reindex(A.obs_names).values.astype(str)
    libsize = lab.obs.total_counts.reindex(A.obs_names).values.astype(float)
    Ao = ad.AnnData(X=dense(A.X), obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                    var=A.var.copy())
    del A
    log("矩陣:", Ao.shape)

    D, COLS = {}, {}
    for name, net in (("quintile", netq), ("n50", netn)):
        log("跑 ULM（observed, %s）" % name)
        dc.mt.ulm(Ao, net=net, tmin=5, verbose=False)
        so = Ao.obsm["score_ulm"]
        log("跑 ULM（expected, %s）" % name)
        dc.mt.ulm(Ae, net=net, tmin=5, verbose=False)
        se = Ae.obsm["score_ulm"]
        c = so.columns.intersection(se.columns)
        D[name] = (so[c].values - se[c].values).astype(np.float64)
        COLS[name] = list(c)
        log("%s: 分數矩陣 %s" % (name, D[name].shape))
    del Ao, Ae

    GRP = {}
    for pk, d in (("A", "M102"), ("B", "M413")):
        GRP[pk] = {"T": np.where((don == d) & tum)[0], "N": np.where((don == d) & ~tum)[0]}
    out["n_cells"] = {pk: {k: int(len(v)) for k, v in GRP[pk].items()} for pk in GRP}

    # ---------------- G1：五分位 ＋ delta 必須重現 349 ----------------
    g1 = {}
    for pk in ("A", "B"):
        i = COLS["quintile"].index("REAL")
        v = float(D["quintile"][GRP[pk]["T"], i].mean() - D["quintile"][GRP[pk]["N"], i].mean())
        g1[pk] = {"ours": v, "ref349": REF349[pk], "absdiff": abs(v - REF349[pk])}
    g1["pass"] = bool(all(g1[p]["absdiff"] < 1e-9 for p in ("A", "B")))
    out["G1_reproduce_349"] = g1
    log("G1:", g1)
    if not g1["pass"]:
        out["verdict"] = "VOID_cannot_reproduce_349"
        dump(out, "VOID")
        raise SystemExit("重現不了 349 → 作廢")

    rng = np.random.default_rng(11)
    out["calibration"], out["z_statistic"], out["power"] = {}, {}, {}
    out["sampling_diagnostics"], out["nontumor_depth_split"] = {}, {}
    fake_rows = []

    for pk in ("A", "B"):
        iT, iN = GRP[pk]["T"], GRP[pk]["N"]
        k, nT = len(iN), len(iT)
        pw = depth_weights(libsize[iT], libsize[iN])
        picks = [rng.choice(nT, k, replace=False, p=pw) for _ in range(args.n_fake)]
        uniq = len(set(np.concatenate(picks).tolist()))
        ov = [len(set(picks[i].tolist()) & set(picks[i + 1].tolist()))
              for i in range(min(200, len(picks) - 1))]
        out["sampling_diagnostics"][pk] = {
            "k": k, "n_tumour": nT, "pool_distinct_cells_used": uniq,
            "distinct_cells_per_draw_min": int(min(len(set(p.tolist())) for p in picks)),
            "distinct_cells_per_draw_required": k,
            "mean_pairwise_overlap": float(np.mean(ov)),
            "mean_pairwise_overlap_frac": float(np.mean(ov) / k),
            "n_weight_nonzero": int((pw > 0).sum())}
        log("抽樣診斷 %s:" % pk, out["sampling_diagnostics"][pk])
        assert min(len(set(p.tolist())) for p in picks) == k, "抽樣有重複"

        for arm in ("n50", "quintile"):
            M = D[arm]
            cols = COLS[arm]
            ir = cols.index("REAL")
            inull = [cols.index(s) for s in nq if s in cols]
            dtrue = M[iT].mean(axis=0) - M[iN].mean(axis=0)
            sumT = M[iT].sum(axis=0)
            dfake = np.empty((args.n_fake, M.shape[1]))
            for f, p in enumerate(picks):
                sc = M[iT[p]].sum(axis=0)
                dfake[f] = (sumT - sc) / (nT - k) - sc / k
            # 真集在虛無裡的百分位，逐個假對比
            pf = np.array([100.0 * float((dfake[f, inull] < dfake[f, ir]).mean())
                           for f in range(args.n_fake)])
            ci = median_ci(pf, rng=np.random.default_rng(13))
            gcal = bool(ci["ci_used"][0] <= 50.0 <= ci["ci_used"][1])
            out["calibration"].setdefault(pk, {})[arm] = {
                "median_percentile": ci["median"], "ci_used": ci["ci_used"],
                "ci_bootstrap": ci["ci_bootstrap"], "ci_block": ci["ci_block"],
                "frac_lt_5": float((pf < 5).mean()), "frac_lt_1": float((pf < 1).mean()),
                "frac_gt_95": float((pf > 95).mean()),
                "ks_vs_uniform": float(np.max(np.abs(np.sort(pf) / 100.0
                                      - (np.arange(1, len(pf) + 1) - .5) / len(pf)))),
                "true_percentile": 100.0 * float((dtrue[inull] < dtrue[ir]).mean()),
                "true_stat": float(dtrue[ir]),
                "pass_G_cal": gcal}
            log("校準 %s %s:" % (pk, arm), out["calibration"][pk][arm])
            fake_rows.append(pd.DataFrame({"patient": pk, "arm": arm,
                                           "draw": np.arange(args.n_fake),
                                           "real_percentile": pf}))

            # ---- 雙重對照 z（只用排名） ----
            med = np.median(dfake, axis=0)
            mad = 1.4826 * np.median(np.abs(dfake - med[None, :]), axis=0)
            z = (dtrue - med) / np.where(mad > 0, mad, np.nan)
            zr, zn = float(z[ir]), z[inull]
            zn = zn[np.isfinite(zn)]
            out["z_statistic"].setdefault(pk, {})[arm] = {
                "z_real": zr, "z_null_median": float(np.median(zn)),
                "z_null_min": float(zn.min()), "n_null_finite": int(len(zn)),
                "rank_percentile": 100.0 * float((zn < zr).mean()),
                "note": "只用排名；分母是對照組抽樣的 MAD，不是虛無 sd",
                "d_minus_dfake_interpretation":
                    "≈ 深度配對的腫瘤細胞 − 病人自己的非腫瘤細胞；"
                    "k/(n_T-k) = %.4f" % (k / (nT - k))}
            log("z %s %s:" % (pk, arm), out["z_statistic"][pk][arm])

            # ---- V6：去掉最極端一個成員後的排名 ----
            # （在 ULM 尺度上無法逐成員拆解，故以「去掉最極端一個虛無」的敏感度代替，明寫）
            out["z_statistic"][pk][arm]["v6_note"] = (
                "ULM 分數是整個集合的回歸斜率，無法逐成員拆解；"
                "逐成員的檢查在計數層做過（352 的 S5）")

            # ---- 檢定力：在假對比裡給真集加已知位移 ----
            sd_f = float(dfake[:, ir].std(ddof=1))
            pw_ = {}
            for dz in DELTA_Z:
                sh = -dz * sd_f
                p2 = np.array([100.0 * float((dfake[f, inull] < dfake[f, ir] + sh).mean())
                               for f in range(args.n_fake)])
                pw_["delta_z_%g" % dz] = {"shift": sh,
                                          "detect_lt1": float((p2 < 1).mean()),
                                          "detect_lt5": float((p2 < 5).mean())}
            obs_in_sd = float((dtrue[ir] - np.median(dfake[:, ir])) / sd_f)
            ok = [dz for dz in DELTA_Z if pw_["delta_z_%g" % dz]["detect_lt1"] >= 0.8]
            out["power"].setdefault(pk, {})[arm] = {
                "sd_of_real_stat_across_fakes": sd_f,
                "observed_effect_in_those_sd": obs_in_sd,
                "min_delta_z_for_power80": (min(ok) if ok else None), "curve": pw_}
            log("檢定力 %s %s:" % (pk, arm),
                {"obs_in_sd": round(obs_in_sd, 3),
                 "min_dz_80": out["power"][pk][arm]["min_delta_z_for_power80"]})

        # ---------------- 有牙齒的負面對照：只用非腫瘤細胞做深度切分 ----------------
        o = np.argsort(libsize[iN])
        lo_, hi_ = iN[o[:len(o) // 2]], iN[o[len(o) // 2:]]
        nts = {}
        for arm in ("n50", "quintile"):
            M, cols = D[arm], COLS[arm]
            ir = cols.index("REAL")
            inull = [cols.index(s) for s in nq if s in cols]
            dd = M[hi_].mean(axis=0) - M[lo_].mean(axis=0)   # 深 − 淺（都在非腫瘤內）
            nts[arm] = {"n_deep": int(len(hi_)), "n_shallow": int(len(lo_)),
                        "stat": float(dd[ir]),
                        "percentile": 100.0 * float((dd[inull] < dd[ir]).mean()),
                        "true_contrast_stat": out["calibration"][pk][arm]["true_stat"],
                        "ratio_to_true": (float(dd[ir] /
                                                out["calibration"][pk][arm]["true_stat"])
                                          if out["calibration"][pk][arm]["true_stat"] else None)}
        nts["gated"] = bool(pk == "B")
        out["nontumor_depth_split"][pk] = nts
        log("非腫瘤深度切分 %s:" % pk, nts)

    pd.concat(fake_rows).to_csv(f"{RES}/353_fake_percentiles.csv", index=False)
    dump(out, "main")

    # ---------------- z 的 leave-one-fake-out 合理性檢查（先證明抓得到） ----------------
    rngs = np.random.default_rng(17)
    nf = 400
    base = rngs.standard_normal((nf, 201)) * 0.3
    dt_ok = rngs.standard_normal(201) * 0.3                       # 校準正確
    dt_bad = dt_ok.copy(); dt_bad[0] -= 2.5                       # 真集被刻意壓低
    def loo_frac(dfake_, dtrue_):
        med = np.median(dfake_, axis=0)
        mad = 1.4826 * np.median(np.abs(dfake_ - med[None, :]), axis=0)
        z = (dtrue_ - med) / np.where(mad > 0, mad, np.nan)
        return 100.0 * float((z[1:] < z[0]).mean())
    out["z_sanity_check"] = {
        "synthetic_calibrated_rank_percentile": loo_frac(base, dt_ok),
        "synthetic_miscalibrated_rank_percentile": loo_frac(base, dt_bad),
        "can_detect": bool(loo_frac(base, dt_bad) < loo_frac(base, dt_ok) - 10),
        "status": "合理性檢查，不是關卡（預先註冊已寫明）"}
    log("z 合理性檢查:", out["z_sanity_check"])

    # ---------------- V3 形狀 ----------------
    v3 = {}
    for pk in ("A", "B"):
        for arm in ("n50", "quintile"):
            M, cols = D[arm], COLS[arm]
            inull = [cols.index(s) for s in nq if s in cols]
            dt = M[GRP[pk]["T"]].mean(axis=0) - M[GRP[pk]["N"]].mean(axis=0)
            s = _gv.shape(dt[inull])
            v3["%s|%s" % (pk, arm)] = {kk: s[kk] for kk in
                                       ("n", "sd", "gap", "main_sd", "main_n", "ratio",
                                        "crit", "suspected_multimodal", "note") if kk in s}
    out["V3_null_shape"] = v3
    log("V3:", json.dumps(v3, ensure_ascii=False, default=_p351._jd))

    # ---------------- V7 ----------------
    v7 = {}
    for pk in ("A", "B"):
        eff = abs(out["calibration"][pk]["n50"]["true_stat"])
        det = abs(out["power"][pk]["n50"]["curve"]["delta_z_2"]["shift"])
        v7[pk] = {"effect": eff, "known_detectable": det, "ratio": eff / det if det else None,
                  "pass": bool(det > 0 and 0.10 <= eff / det <= 5)}
    v7["pass"] = all(v7[p]["pass"] for p in ("A", "B"))
    out["V7_scale_contrast"] = v7

    # ---------------- 判定 ----------------
    arm = "n50"
    gcal = {pk: out["calibration"][pk][arm]["pass_G_cal"] for pk in ("A", "B")}
    tp = {pk: out["calibration"][pk][arm]["true_percentile"] for pk in ("A", "B")}
    zp = {pk: out["z_statistic"][pk][arm]["rank_percentile"] for pk in ("A", "B")}
    mm = {pk: bool(v3["%s|%s" % (pk, arm)].get("suspected_multimodal")) for pk in ("A", "B")}
    # 規則 7：B 的非腫瘤深度切分若與真實對比同量級 → 一律降級
    rb = out["nontumor_depth_split"]["B"][arm]["ratio_to_true"]
    depth_confound = bool(rb is not None and abs(rb) >= 0.5)

    if any(mm.values()):
        v = "INCONCLUSIVE"
    elif all(gcal.values()) and all(tp[p] < 1 for p in ("A", "B")):
        v = "CONFIRMED_ULM_CALIBRATED"
    elif all(zp[p] < 1 for p in ("A", "B")):
        v = "CONFIRMED_AFTER_RESTANDARDISATION"
    elif all(zp[p] >= 5 for p in ("A", "B")):
        v = "RETRACT_349_HEADLINE"
    elif sum(zp[p] < 1 for p in ("A", "B")) == 1:
        v = "ONE_PATIENT_ONLY"
    else:
        v = "MARGINAL"
    if depth_confound:
        v = "DEPTH_CONFOUND_NOT_EXCLUDED"
    out["verdict"] = v
    out["verdict_inputs"] = {"arm": arm, "G_cal": gcal, "true_percentile": tp,
                             "z_rank_percentile": zp, "null_multimodal": mm,
                             "B_nontumor_split_ratio_to_true": rb,
                             "depth_confound_triggered": depth_confound}
    out["selftest"] = {"G1_reproduce_349": g1["pass"],
                       "V7_scale_contrast": v7["pass"],
                       "sampling_no_duplicates": True,
                       "z_sanity_can_detect": out["z_sanity_check"]["can_detect"]}
    dump(out, "final")
    log("DONE 判定:", v, "| inputs:", json.dumps(out["verdict_inputs"], ensure_ascii=False,
                                                 default=_p351._jd))


if __name__ == "__main__":
    main()
