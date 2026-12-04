#!/usr/bin/env python
"""步驟 354 的可行性前置檢查：**在寫預先註冊之前**，先問每個候選檢定「它有可能失敗嗎」。

兩個候選都用**合成資料**檢定，不碰真實資料，所以這一支本身不產生科學結論。

F1  標籤重排（permutation）校準 —— 預期**不可用**，要證明它不可用
     F1a  z 把每個集合自己的尺度除掉，所以刻意失準的集合在重排下仍然均勻
     F1b  更糟：**按深度分層**的重排會把受測的深度不平衡本身抹掉，
          於是一個純粹由深度驅動的效應會被重排檢定判成顯著（偽陽性）
F2  以**其他真實 regulon** 當參考分布（CAMERA 式的修法）—— 要證明它可能失敗
     F2a  沒有真效應時，目標 regulon 在其他 regulon 之中的排名均勻
     F2b  植入觀測到的效應量時抓得到
     F2c  **全域深度假影**（每個 regulon 都帶深度係數、沒有任何真效應）時排名仍均勻
          —— 這是用真實 regulon 當參考的關鍵好處：全域假影同時移動參考與目標

用法：env/tonsilmcl/bin/python -I scripts/354_feasibility.py
輸出：results/354_feasibility.json
"""
import json
import os
import sys

import numpy as np

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
sys.path.insert(0, f"{B}/scripts")
from importlib import import_module
_p351 = import_module("351_pseudobulk_glm")
_c353 = import_module("353_ulm_calibration")
depth_weights = _c353.depth_weights

# 真實資料的形狀（results/353_ulm_calibration.json、353_supplement.json）
N_T, N_N = 10001, 29          # A 病人；A 是較差的那一位，用它當壓力測試
DEPTH_GAP = 0.5335            # A 的 log2 文庫 腫瘤 − 非腫瘤
N_FAKE = 300
N_SET = 201
N_REP = 400


def log(*a):
    print("[354f]", *a, flush=True)


def z_rank_percentile(D, lab_T, lab_N, rng, n_fake=N_FAKE, strata=None):
    """353 的統計量：逐集合用自己的假對比重新標準化，回真集（第 0 欄）在虛無之中的排名百分位。

    D       細胞 × 集合 的分數矩陣
    lab_T   腫瘤側的細胞索引；lab_N 非腫瘤側
    strata  若給，假對比的 P 只在同層內抽（深度配對）
    """
    nT, k = len(lab_T), len(lab_N)
    d = D[lab_T].mean(axis=0) - D[lab_N].mean(axis=0)
    sumT = D[lab_T].sum(axis=0)
    dfake = np.empty((n_fake, D.shape[1]))
    for f in range(n_fake):
        if strata is None:
            p = rng.choice(nT, k, replace=False)
        else:
            p = _draw_stratified(strata, k, rng)
        sc = D[lab_T[p]].sum(axis=0)
        dfake[f] = (sumT - sc) / (nT - k) - sc / k
    med = np.median(dfake, axis=0)
    mad = 1.4826 * np.median(np.abs(dfake - med[None, :]), axis=0)
    z = (d - med) / np.where(mad > 0, mad, np.nan)
    zn = z[1:][np.isfinite(z[1:])]
    return 100.0 * float((zn < z[0]).mean()) if np.isfinite(z[0]) else np.nan


def _draw_stratified(strata, k, rng):
    """按層抽 k 個（層的配額依 strata 的 counts）。strata = (assign, quota)。"""
    assign, quota = strata
    out = []
    for s, q in enumerate(quota):
        if q:
            pool = assign[s]
            out.append(rng.choice(pool, min(q, len(pool)), replace=False))
    return np.concatenate(out)


# --------------------------------------------------------------- F1
def f1():
    """重排校準：(a) 對逐集合尺度失準無感；(b) 分層重排會認證純深度假影。"""
    rng = np.random.default_rng(101)
    # 深度：腫瘤比非腫瘤深 DEPTH_GAP
    depth = np.r_[rng.normal(DEPTH_GAP, 1.0, N_T), rng.normal(0.0, 1.0, N_N)]
    iT, iN = np.arange(N_T), np.arange(N_T, N_T + N_N)

    # ---- F1a：真集的細胞分數離散度是虛無的 3 倍，沒有任何真效應 ----
    Dm = rng.standard_normal((N_T + N_N, N_SET))
    Dm[:, 0] *= 3.0
    obs_a = z_rank_percentile(Dm, iT, iN, np.random.default_rng(1))
    perm_a = []
    for r in range(N_REP):
        rr = np.random.default_rng(1000 + r)
        pm = rr.permutation(N_T + N_N)
        perm_a.append(z_rank_percentile(Dm, pm[:N_T], pm[N_T:], rr, n_fake=60))
    perm_a = np.array(perm_a, float)
    # 「抓得到」＝重排分布明顯不均勻（真集在重排下也常落在尾端）
    tail_a = float(np.nanmean(perm_a < 5))
    detect_a = bool(tail_a > 0.15)

    # ---- F1b：真集的分數**只由深度驅動**，沒有任何腫瘤效應 ----
    Dd = rng.standard_normal((N_T + N_N, N_SET)) * 0.3
    Dd[:, 0] += -1.2 * depth                       # 純深度假影
    obs_b = z_rank_percentile(Dd, iT, iN, np.random.default_rng(2))
    # 按深度分層重排（五層等頻）
    edges = np.quantile(depth, np.linspace(0, 1, 6))
    sb = np.clip(np.digitize(depth, edges[1:-1]), 0, 4)
    perm_b = []
    for r in range(N_REP):
        rr = np.random.default_rng(2000 + r)
        pm = np.arange(N_T + N_N)
        # 在每一層內部重排標籤：抽 k 個當 pseudo-N，層配額按 N 在各層的個數
        qN = np.bincount(sb[iN], minlength=5)
        picks = []
        for s in range(5):
            pool = pm[sb == s]
            if qN[s]:
                picks.append(rr.choice(pool, qN[s], replace=False))
        pn = np.concatenate(picks)
        pt = np.setdiff1d(pm, pn, assume_unique=False)
        perm_b.append(z_rank_percentile(Dd, pt, pn, rr, n_fake=60))
    perm_b = np.array(perm_b, float)
    # 百分位越小越極端，所以「比觀測更極端」是 <=，不是 >（第一版寫反了）
    more_extreme = float(np.nanmean(perm_b <= obs_b))
    at_floor = float(np.nanmean(perm_b <= 0.0))
    return {
        "F1a_scale_miscalibration": {
            "observed_percentile": obs_a,
            "permutation_tail_lt5": tail_a,
            "nominal_tail_lt5": 0.05,
            "can_detect": detect_a,
            "note": "真集離散度是虛無的 3 倍而完全沒有真效應；重排下仍接近名目"
                    " → 重排校準對逐集合尺度失準無感（z 已把尺度除掉）"},
        "F1b_depth_only_effect": {
            "observed_percentile_of_depth_artefact": obs_b,
            "permutation_median_percentile": float(np.nanmedian(perm_b)),
            "frac_permutations_at_least_as_extreme": more_extreme,
            "frac_permutations_at_percentile_floor": at_floor,
            "observed_distinguishable_from_permutations": bool(more_extreme < 0.05),
            "note": "真集的分數**只**由深度驅動、沒有腫瘤效應。觀測與分層重排"
                    "兩者都被壓在百分位下限，所以重排參考在這個問題上沒有解析度"
                    "（不是偽陽性，是分不開）"},
    }


# --------------------------------------------------------------- F2
def f2():
    """以其他真實 regulon 當參考：要在無效應時均勻、在觀測效應量抓得到、對全域深度假影免疫。"""
    rng = np.random.default_rng(303)
    R = 300                      # regulon 數（CollecTRI 過 tmin 的量級）
    depth = np.r_[rng.normal(DEPTH_GAP, 1.0, N_T), rng.normal(0.0, 1.0, N_N)]
    iT, iN = np.arange(N_T), np.arange(N_T, N_T + N_N)
    # regulon 之間相關（共調控）：共同因子 ＋ 自有成分
    common = rng.standard_normal(N_T + N_N)

    def build(effect=0.0, depth_coef_mean=0.0):
        D = np.empty((N_T + N_N, R))
        a = rng.normal(depth_coef_mean, 0.15, R)
        for g in range(R):
            D[:, g] = (0.5 * common + rng.standard_normal(N_T + N_N) * 0.5
                       + a[g] * depth)
        if effect:
            D[iT, 0] += effect
        return D

    def rank_among_regulons(D):
        """目標 regulon（第 0 欄）的 z 在其他 regulon 的 z 之中的排名百分位。"""
        nT, k = N_T, N_N
        d = D[iT].mean(axis=0) - D[iN].mean(axis=0)
        sumT = D[iT].sum(axis=0)
        dfake = np.empty((N_FAKE, R))
        for f in range(N_FAKE):
            p = rng.choice(nT, k, replace=False)
            sc = D[iT[p]].sum(axis=0)
            dfake[f] = (sumT - sc) / (nT - k) - sc / k
        med = np.median(dfake, axis=0)
        mad = 1.4826 * np.median(np.abs(dfake - med[None, :]), axis=0)
        z = (d - med) / np.where(mad > 0, mad, np.nan)
        zo = z[1:][np.isfinite(z[1:])]
        return 100.0 * float((zo < z[0]).mean()), float(z[0])

    # F2a 無效應 → 均勻
    ranks_null = [rank_among_regulons(build())[0] for _ in range(40)]
    ranks_null = np.array(ranks_null, float)
    unif = bool(20 <= np.nanmedian(ranks_null) <= 80
                and np.nanmean(ranks_null < 1) <= 0.10)

    # F2b 檢定力：**用跨 regulon 的 z 離散度當單位**，不要用合成尺度的任意數字
    #   （第一版植入 −0.25，那是合成尺度上的任意值，過不過都不帶資訊）
    #   先量「跨 regulon 的 z 離散度」對應多少原始位移，再掃需要幾倍才有 0.8 檢定力。
    def z_spread_and_unit():
        D = build()
        nT, k = N_T, N_N
        d = D[iT].mean(axis=0) - D[iN].mean(axis=0)
        sumT = D[iT].sum(axis=0)
        dfake = np.empty((N_FAKE, R))
        for f in range(N_FAKE):
            p = rng.choice(nT, k, replace=False)
            sc = D[iT[p]].sum(axis=0)
            dfake[f] = (sumT - sc) / (nT - k) - sc / k
        med = np.median(dfake, axis=0)
        mad = 1.4826 * np.median(np.abs(dfake - med[None, :]), axis=0)
        z = (d - med) / np.where(mad > 0, mad, np.nan)
        zf = z[np.isfinite(z)]
        # 1 單位原始位移 → 多少 z：用該集合自己的 MAD 當換算
        return float(np.nanstd(zf, ddof=1)), float(np.nanmedian(mad))

    z_spread, mad_unit = z_spread_and_unit()
    curve = {}
    min_mult = None
    for mult in (1.0, 2.0, 3.0, 4.0, 6.0):
        eff = -mult * z_spread * mad_unit          # mult 倍的跨 regulon z 離散度
        r = np.array([rank_among_regulons(build(effect=eff))[0] for _ in range(20)], float)
        rate = float(np.nanmean(r < 1))
        curve["%.0f_x_across_regulon_z_sd" % mult] = rate
        if min_mult is None and rate >= 0.8:
            min_mult = mult
    powered = min_mult is not None

    # F2c 全域深度假影、無真效應 → 仍均勻（參考與目標一起被移動）
    r_dep = np.array([rank_among_regulons(build(depth_coef_mean=-1.0))[0]
                      for _ in range(40)], float)
    dep_ok = bool(20 <= np.nanmedian(r_dep) <= 80 and np.nanmean(r_dep < 1) <= 0.10)

    # F2d **目標專一的**深度敏感度，而且 P 用真實管線的深度配對抽法
    #   （F2a／F2c 讓目標與參考可交換，所以它們是構造上必過；只有 F2d 帶資訊）
    lib = np.exp2(np.r_[rng.normal(12.0 + DEPTH_GAP, 1.0, N_T),
                        rng.normal(12.0, 1.0, N_N)])
    pw = depth_weights(lib[iT], lib[iN])
    ldep = np.log2(lib) - np.log2(lib).mean()

    def rank_depth_matched(target_depth_coef):
        D = np.empty((N_T + N_N, R))
        a = rng.normal(0.0, 0.15, R)
        for g in range(R):
            D[:, g] = (0.5 * common + rng.standard_normal(N_T + N_N) * 0.5
                       + a[g] * ldep)
        D[:, 0] += target_depth_coef * ldep          # 只有目標帶強深度係數
        d = D[iT].mean(axis=0) - D[iN].mean(axis=0)
        sumT = D[iT].sum(axis=0)
        dfake = np.empty((N_FAKE, R))
        for f in range(N_FAKE):
            p = rng.choice(N_T, N_N, replace=False, p=pw)   # 深度配對，與 353 相同
            sc = D[iT[p]].sum(axis=0)
            dfake[f] = (sumT - sc) / (N_T - N_N) - sc / N_N
        med = np.median(dfake, axis=0)
        mad = 1.4826 * np.median(np.abs(dfake - med[None, :]), axis=0)
        z = (d - med) / np.where(mad > 0, mad, np.nan)
        zo = z[1:][np.isfinite(z[1:])]
        return 100.0 * float((zo < z[0]).mean())

    r_t = np.array([rank_depth_matched(-1.2) for _ in range(40)], float)
    td_uniform = bool(20 <= np.nanmedian(r_t) <= 80 and np.nanmean(r_t < 1) <= 0.10)

    return {
        "F2d_target_specific_depth_sensitivity": {
            "target_depth_coef": -1.2,
            "median_rank": float(np.nanmedian(r_t)),
            "frac_lt1": float(np.nanmean(r_t < 1)),
            "uniform": td_uniform,
            "P_drawn_with": "depth_weights()（與 353 相同的深度配對抽法）",
            "note": "只有目標帶深度係數、完全沒有腫瘤效應。均勻 → 深度配對的抽法"
                    "吸收掉**對 log 深度線性**的那一種敏感度",
            "what_this_does_NOT_test": "步驟 243 的**隨表現量傾斜**不是逐集合的線性深度"
                                       "係數（那是「錨點校正後中等表現基因被過度校正」，"
                                       "是 e_g 的函數），本合成模型沒有它，所以 F2d 過"
                                       "**不代表** 354 能排除深度"},
        "F2a_null_uniform": {"median_rank": float(np.nanmedian(ranks_null)),
                             "frac_lt1": float(np.nanmean(ranks_null < 1)),
                             "pass": unif},
        "F2b_power_in_across_regulon_units": {
            "across_regulon_z_sd": z_spread,
            "median_mad_of_fake_contrasts": mad_unit,
            "detect_rate_lt1_by_multiple": curve,
            "min_multiple_for_0.8": min_mult,
            "pass": powered,
            "note": "單位是「跨 regulon 的 z 離散度」，所以這條曲線可以直接拿去問"
                    "真實的 −6.671（A）／−18.487（B）夠不夠大"},
        "F2c_global_depth_artefact_immune": {"median_rank": float(np.nanmedian(r_dep)),
                                             "frac_lt1": float(np.nanmean(r_dep < 1)),
                                             "pass": dep_ok,
                                             "note": "每個 regulon 都帶深度係數（平均 −1.0）、"
                                                     "沒有任何真效應；目標仍應均勻"},
        "feasible_as_specificity": bool(unif and powered),
        "absorbs_linear_depth_sensitivity": bool(dep_ok and td_uniform),
        "can_exclude_depth": False,
        "can_exclude_depth_reason": "只測過線性深度敏感度；243 的隨表現量傾斜未測，"
                                    "且 353 的規則 7 依事先寫定仍然成立",
    }


def main():
    out = {"step": "354-feasibility", "kind": "合成資料前置檢查，不產生科學結論",
           "shape_source": "results/353_ulm_calibration.json（A：n_T 10001、n_N 29）"}
    log("F1 重排校準")
    out["F1_permutation"] = f1()
    log("F1:", json.dumps(out["F1_permutation"], ensure_ascii=False)[:400])
    log("F2 其他真實 regulon 當參考")
    out["F2_regulon_reference"] = f2()
    log("F2:", json.dumps(out["F2_regulon_reference"], ensure_ascii=False)[:400])

    f1a = out["F1_permutation"]["F1a_scale_miscalibration"]["can_detect"]
    f1b = out["F1_permutation"]["F1b_depth_only_effect"][
        "observed_distinguishable_from_permutations"]
    out["decision"] = {
        "permutation_test": "放棄" if (not f1a and not f1b) else "可考慮",
        "permutation_reason": ("F1a 抓不到逐集合尺度失準" if not f1a else "")
                              + ("；F1b 在純深度假影上與重排分不開" if not f1b else ""),
        "regulon_reference_test": ("可做（只能當專一性）"
            if out["F2_regulon_reference"]["feasible_as_specificity"] else "放棄"),
        "regulon_reference_can_exclude_depth": out["F2_regulon_reference"]["can_exclude_depth"],
        "regulon_reference_absorbs_linear_depth": out["F2_regulon_reference"]["absorbs_linear_depth_sensitivity"],
    }
    log("決定:", out["decision"])
    json.dump(out, open(f"{RES}/354_feasibility.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p351._jd)
    log("DONE")


if __name__ == "__main__":
    main()
