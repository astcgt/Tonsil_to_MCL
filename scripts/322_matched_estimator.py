#!/usr/bin/env python
"""步驟 322：用**估計量相符**的方式重測 Q1 的普遍性（D-009 的 b）。

規則來自 `results/322_PREREGISTRATION.md`。

步驟 275／278 已在保留集上檢定過並**判撤回**，而 2.28.1 節自己留下一個缺口：
宣告集用的是跨樣本的逐基因**中位數**，保留集用的是跨細胞的**平均**。
本支把保留集改成**跨捐贈者的中位數**，**虛無也一併改成捐贈者層級切分**
（只改真實對比而不改虛無，就是拿兩個不同層級的量互比 —— 第 151 列那類錯誤）。

**撤回不會被改回去**（負責人裁示的 a）；本步驟最多在 2.28.1 旁邊加一條限制。

**C0 是最重要的守門**：用 275 原本的細胞層級估計量重算，必須重現它的
0.176／0.223，否則「改了估計量」就不是唯一的差異。

用法：
    env/tonsilmcl/bin/python -I scripts/322_matched_estimator.py
    env/tonsilmcl/bin/python -I scripts/322_matched_estimator.py --score_only
"""
# preflight-env: env/tonsilmcl
import argparse
import importlib.util as _u
import json
import os
import sys
from math import comb

import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
IDX = os.environ.get("CXG_INDEX", "/var/tmp/cxg_datasets.json")
DL = os.environ.get("MK_DL", "/var/tmp/cxg_matched_dl")
CACHE = os.environ.get("MK_CACHE2", "/var/tmp/cxg_matched_cache")

MIN_DONORS = 10          # C1：對齊宣告集的 10–19
MIN_CELLS_PER_DONOR = 20  # C2
MIN_DATASETS = 12        # 納入後的下限
SEED = 0
# C0：275 在同一批資料集上量到的中位數（results/275_markers_heldout.csv）
REF_REAL, REF_NULL, REF_TOL = 0.176, 0.223, 0.02
# 門檻由原檢定 16/19 的單尾二項尾機率翻譯而來，見註冊第 5 節
ORIG_K, ORIG_N = 16, 19

_sp = _u.spec_from_file_location("_m275", f"{BASE}/scripts/275_markers_heldout.py")
_m275 = _u.module_from_spec(_sp)
try:
    _sp.loader.exec_module(_m275)
except SystemExit:
    pass

_sp6 = _u.spec_from_file_location("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m306 = _u.module_from_spec(_sp6)
try:
    _sp6.loader.exec_module(_m306)
except SystemExit:
    pass


def log(*a):
    print("[322]", *a, flush=True)


def sign_threshold(orig_k=ORIG_K, orig_n=ORIG_N, n=None):
    """把 orig_k/orig_n 的單尾二項尾機率，翻譯成 n 個資料集下的等價門檻。"""
    p0 = sum(comb(orig_n, k) for k in range(orig_k, orig_n + 1)) / 2.0 ** orig_n
    for m in range(n, 0, -1):
        p = sum(comb(n, k) for k in range(m, n + 1)) / 2.0 ** n
        if p > p0:
            return m + 1, p0
    return 1, p0


def wilcoxon_one_sided(a, b):
    """配對 Wilcoxon 單尾（a < b），常態近似含並列修正。"""
    d = np.asarray(b, float) - np.asarray(a, float)
    d = d[np.isfinite(d) & (d != 0)]
    n = len(d)
    if n < 6:
        return float("nan"), n
    r = pd.Series(np.abs(d)).rank().to_numpy()
    w = float(r[d > 0].sum())
    mu = n * (n + 1) / 4.0
    _, cnt = np.unique(np.abs(d), return_counts=True)
    tie = float(np.sum(cnt ** 3 - cnt))
    var = n * (n + 1) * (2 * n + 1) / 24.0 - tie / 48.0
    if var <= 0:
        return float("nan"), n
    from math import erfc, sqrt
    z = (w - mu - 0.5) / sqrt(var)
    return float(0.5 * erfc(z / sqrt(2.0))), n


def eligible():
    """從本地索引挑出捐贈者數 ≥ MIN_DONORS 的保留集。"""
    if not os.path.exists(IDX):
        sys.exit("[322] 缺索引 %s" % IDX)
    idx = json.load(open(IDX))
    rows = idx if isinstance(idx, list) else idx.get("datasets", [])
    by = {r.get("dataset_id"): r for r in rows if r.get("dataset_id")}
    H = pd.read_csv(f"{RES}/275_markers_heldout.csv")
    out, dropped = [], []
    for _, h in H.iterrows():
        r = by.get(h.dataset_id)
        if r is None:
            dropped.append((h.dataset_id, "索引裡沒有"))
            continue
        don = r.get("donor_id")
        nd = len(don) if isinstance(don, list) else 0
        if nd < MIN_DONORS:
            dropped.append((h.dataset_id, "索引的捐贈者數 %d < %d" % (nd, MIN_DONORS)))
            continue
        out.append({"dataset_id": h.dataset_id, "disease": h.disease,
                    "index_n_donors": nd})
    return out, dropped


def group_means(X, groups, labels, min_cells):
    """每個 group 的逐基因平均（稀疏，不展開成稠密）。回傳 (矩陣, 用到的 label)。"""
    rows, used = [], []
    for g in labels:
        ix = np.where(groups == g)[0]
        if len(ix) < min_cells:
            continue
        rows.append(np.asarray(X[ix].mean(axis=0)).ravel())
        used.append(g)
    return (np.vstack(rows) if rows else np.zeros((0, X.shape[1]))), used


def process_one(row, rng):
    """一個資料集：同時算細胞層級（C0）與捐贈者層級（H1）兩套結果。"""
    import scanpy as sc
    did, tgt = row["dataset_id"], row["disease"]
    urls = _m275.resolve_urls({did})
    if did not in urls:
        raise RuntimeError("索引裡沒有 URL")
    url, mb = urls[did]
    path = f"{DL}/{did}.h5ad"
    os.makedirs(DL, exist_ok=True)

    def fetch():
        import urllib.request
        tmp = path + ".part"
        log("  下載 %s（%.0f MB）…" % (did[:8], mb))
        req = urllib.request.Request(
            url, headers={"User-Agent": "regulatory-genomics-pipeline"})
        with urllib.request.urlopen(req, timeout=3600) as r, open(tmp, "wb") as fh:
            while True:
                chunk = r.read(1 << 22)
                if not chunk:
                    break
                fh.write(chunk)
        os.replace(tmp, path)

    # 檔案大小不是完整性的證明（275 的教訓）：唯一可靠的驗證是真的打開它。
    A = None
    for attempt in (1, 2):
        if not os.path.exists(path):
            fetch()
        try:
            A = sc.read_h5ad(path)
            break
        except Exception as e:                      # noqa: BLE001
            if os.path.exists(path):
                os.remove(path)
            if attempt == 2:
                raise RuntimeError("兩次下載都無法開啟：%s" % e)
            log("  %s 無法開啟（%s），刪除重抓" % (did[:8], type(e).__name__))

    if "donor_id" not in A.obs.columns:
        raise RuntimeError("C1：obs 裡沒有 donor_id")
    dis = A.obs["disease"].astype(str).to_numpy()
    m_n, m_d = dis == "normal", dis == tgt
    if m_n.sum() < 500 or m_d.sum() < 500:
        raise RuntimeError("群組細胞數不足：normal %d、%s %d" % (m_n.sum(), m_d.sum()))
    A = A[m_n | m_d].copy()
    dis = A.obs["disease"].astype(str).to_numpy()
    donor = A.obs["donor_id"].astype(str).to_numpy()
    m_n, m_d = dis == "normal", dis == tgt

    # 基因符號（275 的教訓：var 索引是 ENSEMBL，直接用會讓核糖體前綴比對全落空）
    def symbols(frame, fallback):
        if "feature_name" in frame.columns:
            v = pd.Series(frame["feature_name"]).astype(str)
            if (~v.str.upper().str.startswith("ENSG")).mean() > 0.5:
                return v.to_numpy()
        return np.asarray(fallback).astype(str)

    if A.raw is not None and A.raw.shape[1] >= A.shape[1]:
        Xc, names = A.raw.X, symbols(A.raw.var, A.raw.var_names)
    else:
        Xc, names = A.X, symbols(A.var, A.var_names)
    Xc = sp.csr_matrix(Xc)
    smp = Xc[:200].data[:5000]
    is_count = bool(len(smp) == 0 or np.allclose(smp, np.round(smp)))
    B = sc.AnnData(Xc)
    B.var_names = names
    if is_count:
        sc.pp.normalize_total(B, target_sum=1e4)
        sc.pp.log1p(B)
    X = sp.csr_matrix(B.X)
    det = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    ok = det >= _m275.MIN_DETECT
    X, names = X[:, ok], names[ok]
    n_ribo = int(sum(_m275.is_ribo(g) for g in names))
    if n_ribo < _m275.MIN_RIBO_AVAILABLE:
        raise RuntimeError("C3：可分析基因裡只有 %d 個核糖體基因（需 ≥%d）"
                           % (n_ribo, _m275.MIN_RIBO_AVAILABLE))

    abund = np.asarray(X.mean(axis=0)).ravel()
    i_n, i_d = np.where(m_n)[0], np.where(m_d)[0]

    def cmean(rows):
        return np.asarray(X[rows].mean(axis=0)).ravel()

    # --- (A) 細胞層級，完全照 275（C0 用）---
    d_real_cell = cmean(i_d) - cmean(i_n)
    idx = i_d.copy()
    rng.shuffle(idx)
    nb = int(m_n.sum())
    if len(idx) < nb + 50:
        nb = max(len(idx) // 2, 50)
    d_null_cell = cmean(idx[:nb]) - cmean(idx[nb:])

    # --- (B) 捐贈者層級（本步驟的新估計量）---
    dn = np.unique(donor[m_d])
    nn = np.unique(donor[m_n])
    Md, used_d = group_means(X, donor, dn, MIN_CELLS_PER_DONOR)
    Mn, used_n = group_means(X, donor, nn, MIN_CELLS_PER_DONOR)
    n_don = len(used_d) + len(used_n)
    if len(used_d) < 3 or len(used_n) < 3 or n_don < MIN_DONORS:
        raise RuntimeError("C2：可用捐贈者不足（疾病 %d、正常 %d，合計 %d < %d）"
                           % (len(used_d), len(used_n), n_don, MIN_DONORS))
    d_real_don = np.median(Md, axis=0) - np.median(Mn, axis=0)
    # **虛無也在捐贈者層級切分** —— 把疾病組的捐贈者隨機分兩半
    order = np.arange(len(used_d))
    rng.shuffle(order)
    half = max(len(order) // 2, 1)
    if len(order) < 4:
        raise RuntimeError("C2：疾病組捐贈者只有 %d 個，切不出捐贈者層級虛無"
                           % len(used_d))
    d_null_don = (np.median(Md[order[:half]], axis=0)
                  - np.median(Md[order[half:]], axis=0))

    out = {"dataset_id": did, "disease": tgt, "is_count": is_count,
           "n_genes": int(ok.sum()), "n_ribo_available": n_ribo,
           "n_cells": int(X.shape[0]),
           "n_donors_disease": len(used_d), "n_donors_normal": len(used_n),
           "null_split_units": len(used_d),      # C4：切分單位數＝捐贈者數
           "null_split_level": "donor"}
    for tag, dr, dnull in (("cell", d_real_cell, d_null_cell),
                           ("donor", d_real_don, d_null_don)):
        LR = _m275.lists_from(abund, dr, names)
        LN = _m275.lists_from(abund, dnull, names)
        if LR is None or LN is None:
            raise RuntimeError("可用分箱不足（%s）" % tag)
        LR.pop("sd_series", None)
        LN.pop("sd_series", None)
        out.update({"%s_%s" % (tag, k): v for k, v in LR.items()})
        out.update({"%s_null_%s" % (tag, k): v for k, v in LN.items()})
    del A, B, X
    return out


def judge(rows, dropped, outstem):
    thr, p0 = sign_threshold(n=len(rows))
    out = {"prereg": "results/322_PREREGISTRATION.md",
           "estimator_change": ("真實對比與虛無都改成跨捐贈者的中位數；"
                                "275 原本是跨細胞的平均 ＋ 細胞層級虛無"),
           "retraction_status": ("2.28.1 的撤回**維持不變**（負責人裁示的 a）；"
                                 "本步驟最多在它旁邊加一條限制"),
           "n_datasets": len(rows), "dropped": dropped,
           "sign_threshold": {"k": thr, "n": len(rows),
                              "orig": "%d/%d" % (ORIG_K, ORIG_N),
                              "orig_one_sided_binom_p": p0},
           "rows": rows}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    if len(rows) < MIN_DATASETS:
        out["verdict"] = {"call": "VOID_too_few_datasets", "n": len(rows)}
        log("*** VOID_too_few_datasets（%d < %d）***" % (len(rows), MIN_DATASETS))
        return write(1)
    df = pd.DataFrame(rows)
    df.to_csv(f"{outstem}.csv", index=False)

    # --- C4：虛無層級一致 ---
    bad4 = df[(df.null_split_level != "donor")
              | (df.null_split_units > df.n_donors_disease)]
    out["C4_null_level"] = {"pass": bool(len(bad4) == 0),
                            "n_bad": int(len(bad4))}
    if len(bad4):
        out["verdict"] = {"call": "VOID_null_level_mismatch"}
        log("*** VOID_null_level_mismatch ***")
        return write(1)
    log("C4 虛無層級：全部是捐贈者層級，切分單位數中位 %.0f（細胞數中位 %.0f）→ 過"
        % (df.null_split_units.median(), df.n_cells.median()))

    # --- C0：重現 275 的細胞層級數字 ---
    mr, mn = float(df.cell_jaccard.median()), float(df.cell_null_jaccard.median())
    ok0 = bool(abs(mr - REF_REAL) <= REF_TOL and abs(mn - REF_NULL) <= REF_TOL)
    out["C0_reproduce_275"] = {"real_median": mr, "null_median": mn,
                               "ref_real": REF_REAL, "ref_null": REF_NULL,
                               "tol": REF_TOL, "pass": ok0}
    log("C0 重現 275（細胞層級）：真實中位 %.3f（參考 %.3f）、虛無中位 %.3f（參考 %.3f）"
        "，容差 ±%.2f → %s" % (mr, REF_REAL, mn, REF_NULL, REF_TOL,
                                "過" if ok0 else "**不過**"))
    if not ok0:
        out["verdict"] = {"call": "VOID_pipeline_mismatch"}
        log("*** VOID_pipeline_mismatch —— 改了估計量不是唯一的差異，比較無意義 ***")
        return write(1)

    # --- H1：捐贈者層級的符號一致性與配對檢定 ---
    a, b = df.donor_jaccard.values, df.donor_null_jaccard.values
    n_consistent = int(np.sum(a < b))
    p_w, n_w = wilcoxon_one_sided(a, b)
    gap = float(np.median(b) - np.median(a))
    out["V2_V3_null_shape"] = {k: v for k, v in _m306.shape(b).items()}
    # **結論稽核需要的每個數字都要存下來並印出來。** 本專案已兩次在稽核紀錄裡
    # 憑印象填入日誌沒印的數字（316 的最大間隔、322 的 main_sd），兩次都被 A10 抓到。
    # 修法不是放寬檢查，是讓數字有檔案可指。
    dif = b - a
    out["paired_difference"] = {
        "mean": float(np.mean(dif)), "median": float(np.median(dif)),
        "sd": float(np.std(dif, ddof=1)), "n": int(len(dif)),
        "sem": float(np.std(dif, ddof=1) / np.sqrt(len(dif))),
        "two_sem": float(2 * np.std(dif, ddof=1) / np.sqrt(len(dif))),
        "note": ("平均與中位數差很多就是右偏，兩個都要報；"
                 "註冊的 H2 指定中位數")}
    out["same_subset_cell_level"] = {
        "real_median": float(df.cell_jaccard.median()),
        "null_median": float(df.cell_null_jaccard.median()),
        "gap": float(df.cell_null_jaccard.median() - df.cell_jaccard.median()),
        "note": "同一批 16 個資料集的細胞層級差距，用來與捐贈者層級 like-for-like 比"}
    passed = bool(n_consistent >= thr and np.isfinite(p_w) and p_w < 0.05)
    out["H1"] = {"n_consistent": n_consistent, "threshold": thr, "n": len(df),
                 "wilcoxon_one_sided_p": p_w, "n_pairs": n_w,
                 "donor_real_median": float(np.median(a)),
                 "donor_null_median": float(np.median(b)),
                 "gap": gap, "pass": passed}
    log("\nH1 捐贈者層級：真實中位 %.3f vs 虛無中位 %.3f（差距 %.3f）；"
        "符號一致 %d/%d（門檻 %d）；配對 Wilcoxon 單尾 p = %.4g → %s"
        % (np.median(a), np.median(b), gap, n_consistent, len(df), thr, p_w,
           "過" if passed else "**不過**"))
    sh = out["V2_V3_null_shape"]
    log("V2／V3 虛無形狀：sd %.4f、最大間隔 %.4f、主群 sd %.4f、"
        "間隔／主群 sd %.2f、臨界 %.2f → %s"
        % (sh["sd"], sh["max_gap"], sh["main_sd"], sh["gap_over_main_sd"],
           sh["gap_crit_95"],
           "多峰，不以 sd 為尺" if sh["suspected_multimodal"] else "非多峰"))
    pd_ = out["paired_difference"]
    log("配對差值：平均 %.4f、中位 %.4f、sd %.4f、標準誤 %.4f、2 倍標準誤 %.4f（n=%d）"
        % (pd_["mean"], pd_["median"], pd_["sd"], pd_["sem"], pd_["two_sem"],
           pd_["n"]))
    sc = out["same_subset_cell_level"]
    log("同一批 %d 個資料集的細胞層級差距 %.4f（對比捐贈者層級 %.4f）"
        % (len(df), sc["gap"], gap))

    # --- H2 與 V7：與宣告集的 0.826 比 ---
    DECL_GAP = 0.860 - 0.034
    out["H2_vs_declaration"] = {
        "declaration_gap": DECL_GAP, "heldout_gap_matched": gap,
        "heldout_gap_original_275": 0.223 - 0.176,
        "frac_of_declaration": gap / DECL_GAP if DECL_GAP else float("nan"),
        "note": "描述性，不設門檻；跨兩者只能當方向參考（V5）"}
    out["V7_power"] = {"known_detectable": DECL_GAP,
                       "min_meaningful": 0.10 * DECL_GAP,
                       "observed": gap,
                       "underpowered": bool(abs(gap) < 0.10 * DECL_GAP)}
    log("H2 差距：本步驟 %.3f｜275 原本 %.3f｜宣告集 %.3f（本步驟是宣告集的 %.1f%%）"
        % (gap, 0.223 - 0.176, DECL_GAP, 100 * gap / DECL_GAP))
    if out["V7_power"]["underpowered"]:
        log("V7：差距 < 宣告集的 10%%（%.3f）→ 依註冊判**無檢定力**，不是否決"
            % (0.10 * DECL_GAP))

    if passed:
        call = "generality_supported_under_matched_estimator"
    elif out["V7_power"]["underpowered"]:
        call = "no_power_under_matched_estimator"
    else:
        call = "generality_still_rejected_under_matched_estimator"
    out["verdict"] = {
        "call": call,
        "meaning": ("估計量相符之後保留集支持普遍性（**但只在這個估計量下**，"
                    "且 2.28.1 的撤回仍維持）" if passed else
                    ("差距小於宣告集已知效應的 10%，本檢定對它沒有檢定力"
                     if out["V7_power"]["underpowered"] else
                     "估計量相符之後仍然判否 —— 2.28.1 的撤回不只成立，"
                     "而且它的理由不是估計量不對稱"))}
    log("\n*** 判定：%s ***" % call)
    log("提醒：結論要先寫 results/322_CONCLUSION_AUDIT.md 並通過 313 檢查")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    os.makedirs(CACHE, exist_ok=True)
    elig, dropped = eligible()
    log("索引篩選：%d 個保留集符合捐贈者數 ≥ %d，排除 %d 個"
        % (len(elig), MIN_DONORS, len(dropped)))
    for d, why in dropped:
        log("  排除 %s：%s" % (d[:8], why))
    rows, failed = [], list(dropped)
    rng = np.random.default_rng(SEED)
    for r in elig:
        cf = "%s/%s.json" % (CACHE, r["dataset_id"])
        if os.path.exists(cf):
            c = json.load(open(cf))
            (rows if "error" not in c else failed).append(
                c if "error" not in c else (r["dataset_id"], c["error"]))
            continue
        if a.score_only:
            log("  %s 尚無快取，--score_only 跳過" % r["dataset_id"][:8])
            continue
        try:
            res = process_one(r, rng)
            json.dump(res, open(cf, "w"))
            rows.append(res)
            log("  %s（%s）完成：捐贈者 疾病 %d／正常 %d"
                % (r["dataset_id"][:8], r["disease"][:20],
                   res["n_donors_disease"], res["n_donors_normal"]))
        except Exception as e:                      # noqa: BLE001
            json.dump({"error": "%s: %s" % (type(e).__name__, e)}, open(cf, "w"))
            failed.append((r["dataset_id"], "%s: %s" % (type(e).__name__, e)))
            log("  %s 失敗：%s" % (r["dataset_id"][:8], e))
    log("可用 %d 個資料集，失敗／排除 %d 個" % (len(rows), len(failed)))
    return judge(rows, [list(x) if isinstance(x, tuple) else x for x in failed],
                 f"{RES}/322_matched_estimator")


if __name__ == "__main__":
    sys.exit(main())
