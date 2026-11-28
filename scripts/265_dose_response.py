#!/usr/bin/env python
"""步驟 265：傾斜需要生物學嗎？—— 單一生物群體內的劑量反應曲線。

規則來自 `results/265_PREREGISTRATION.md`（在跑之前提交，commit 42a0158）。
核心著力點：只用 `normal` 組（**單一生物群體**），按每細胞偵測基因數切出
一系列複雜度對比 —— 每一個都**沒有生物差異**。那條曲線就是純假象的劑量反應。
再問真實的疾病 vs 正常對比落不落在線上。
"""
import json
import os
import re
import sys
import time

for _v in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
    os.environ[_v] = "/etc/ssl/certs/ca-certificates.crt"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "16")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _compat  # noqa

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
# 下載與快取目錄可由環境變數覆寫，因為宣告集與保留集**必須分開快取** ——
# 否則兩組會混在同一個目錄裡，而步驟 265／267 各自的預先註冊都只針對自己那一組。
# （自訂環境變數在 `python -I` 下是看得到的；`-I` 只影響 PYTHON* 等啟動時變數。）
DL = os.environ.get("DOSE_DL", "/var/tmp/cxg_dose")
CACHE = os.environ.get("DOSE_CACHE", "/var/tmp/cxg_dose_cache")
SEL = os.environ.get("DOSE_SEL", "/var/tmp/tilt_selected.csv")
MIN_DETECT, N_DEC, SEED = 0.02, 10, 0
# 事先指定的切點（低分位上界, 高分位下界）
CUTS = [(0.10, 0.90), (0.20, 0.80), (0.25, 0.75), (0.30, 0.70),
        (0.35, 0.65), (0.40, 0.60), (0.50, 0.50)]
H1_TOL, H1_MIN, C0_RATIO, C1_MIN_R = 0.50, 12, 0.20, 0.70


def log(*a):
    print("[265]", *a, flush=True)


def decile_range(abund, delta):
    q = pd.qcut(pd.Series(abund), N_DEC, labels=False, duplicates="drop")
    df = pd.DataFrame({"d": q, "v": delta}).dropna()
    med = df.groupby("d")["v"].median()
    if len(med) < 5:
        return None
    return float(med.to_numpy()[-1] - med.to_numpy()[0])


def prep(path, disease):
    A = sc.read_h5ad(path)
    dis = A.obs["disease"].astype(str).to_numpy()
    mn, md = dis == "normal", dis == disease
    if mn.sum() < 500 or md.sum() < 500:
        raise RuntimeError("群組細胞不足")
    A = A[mn | md].copy()
    dis = A.obs["disease"].astype(str).to_numpy()
    mn, md = dis == "normal", dis == disease
    Xc = A.raw.X if (A.raw is not None and A.raw.shape[1] >= A.shape[1]) else A.X
    names = np.asarray(A.raw.var_names if (A.raw is not None
                                           and A.raw.shape[1] >= A.shape[1])
                       else A.var_names)
    Xc = sp.csr_matrix(Xc)
    samp = Xc[:200].data[:5000]
    is_count = bool(len(samp) == 0 or np.allclose(samp, np.round(samp)))
    ngene = np.asarray((Xc > 0).sum(axis=1)).ravel()      # 複雜度：偵測基因數
    B = sc.AnnData(Xc)
    B.var_names = names
    if is_count:
        sc.pp.normalize_total(B, target_sum=1e4)
        sc.pp.log1p(B)
    X = sp.csr_matrix(B.X)
    det = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    X = X[:, det >= MIN_DETECT]
    del A, B
    return X, mn, md, ngene, is_count


def main():
    os.makedirs(DL, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    S = pd.read_csv(SEL)
    rng = np.random.default_rng(SEED)
    rows, failed = [], []
    t0 = time.time()
    for i, r in S.iterrows():
        cf = f"{CACHE}/{r.dataset_id}.json"
        if os.path.exists(cf):
            try:
                c = json.load(open(cf))
                (rows if c.get("ok") else failed).append(
                    c["res"] if c.get("ok") else
                    {"dataset_id": r.dataset_id, "error": c.get("error")})
                continue
            except Exception:
                pass
        p = f"{DL}/{r.dataset_id}.h5ad"
        try:
            if not os.path.exists(p):
                import urllib.request
                req = urllib.request.Request(
                    r.url, headers={"User-Agent": "regulatory-genomics-pipeline"})
                with urllib.request.urlopen(req, timeout=1200) as rr, open(p, "wb") as fh:
                    while True:
                        b = rr.read(1 << 22)
                        if not b:
                            break
                        fh.write(b)
            X, mn, md, ngene, is_count = prep(p, r.disease)
            i_n = np.where(mn)[0]
            abund = np.asarray(X.mean(axis=0)).ravel()

            def cm(rows_):
                return np.asarray(X[rows_].mean(axis=0)).ravel()

            # ---- 真實對比 ----
            real_rng = decile_range(abund, cm(np.where(md)[0]) - cm(i_n))
            g_d = ngene[md].mean()
            g_n = ngene[mn].mean()
            real_cx = float(g_d / g_n)

            # ---- 曲線：只用 normal 組，按偵測基因數切 ----
            ng_n = ngene[i_n]
            order = i_n[np.argsort(ng_n)]
            curve = []
            for lo, hi in CUTS:
                nlo = max(int(len(order) * lo), 30)
                nhi = max(int(len(order) * (1 - hi)), 30)
                if nlo + nhi > len(order):
                    continue
                low = order[:nlo]
                high = order[-nhi:]
                cx = float(ngene[high].mean() / ngene[low].mean())
                rgv = decile_range(abund, cm(high) - cm(low))
                if rgv is None:
                    continue
                curve.append({"cut": [lo, hi], "cx": cx, "range": rgv})
            # ---- 隨機切（C0）----
            idx = i_n.copy()
            rng.shuffle(idx)
            h = len(idx) // 2
            rnd_rng = decile_range(abund, cm(idx[h:]) - cm(idx[:h]))
            rnd_cx = float(ngene[idx[h:]].mean() / ngene[idx[:h]].mean())

            res = {"dataset_id": r.dataset_id, "disease": r.disease,
                   "is_count": is_count,
                   "n_normal": int(mn.sum()), "n_disease": int(md.sum()),
                   "real_range": real_rng, "real_cx": real_cx,
                   "random_range": rnd_rng, "random_cx": rnd_cx,
                   "curve": curve}
            json.dump({"ok": True, "res": res}, open(cf, "w"))
            rows.append(res)
            log("  [%2d/%d] %-28s 真實 cx %.3f 幅度 %+.4f｜隨機 %+.4f｜曲線 %d 點"
                % (i + 1, len(S), r.disease[:28], real_cx, real_rng, rnd_rng,
                   len(curve)))
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, str(e)[:160])
            json.dump({"ok": False, "error": msg}, open(cf, "w"))
            failed.append({"dataset_id": r.dataset_id, "error": msg})
            log("  [%2d/%d] %-28s **失敗** %s" % (i + 1, len(S), r.disease[:28], msg))
        finally:
            if os.path.exists(p):
                os.remove(p)

    log("\n成功 %d／失敗 %d（%.1f 分）" % (len(rows), len(failed),
                                           (time.time() - t0) / 60))
    out = {"n_selected": int(len(S)), "n_ok": len(rows), "n_failed": len(failed),
           "failures": failed, "cuts": CUTS,
           "prereg": "results/265_PREREGISTRATION.md"}
    if len(rows) < 10:
        out["verdict"] = "VOID_too_few"
        json.dump(out, open(f"{RES}/265_dose_response.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # ---------------------------------------------------------- C0 / C1 ---
    c0_ok, c1_ok, recs = 0, 0, []
    for r in rows:
        cur = [c for c in r["curve"] if c["cx"] > 1.0001]
        if len(cur) < 4:
            continue
        mx = max(abs(c["range"]) for c in cur)
        c0 = abs(r["random_range"]) <= C0_RATIO * mx
        rs = spearmanr([np.log(c["cx"]) for c in cur],
                       [abs(c["range"]) for c in cur])
        c1 = abs(rs.statistic) > C1_MIN_R
        c0_ok += int(c0); c1_ok += int(c1)
        # 曲線在真實 cx 處的預測值（對 log(cx) 做線性內插／外推）
        xs = np.array([np.log(c["cx"]) for c in cur])
        ys = np.array([c["range"] for c in cur])
        if len(xs) >= 2:
            sl, ic = np.polyfit(xs, ys, 1)
            pred = float(sl * np.log(max(r["real_cx"], 1e-6)) + ic)
        else:
            pred = float("nan")
        obs = r["real_range"]
        explained = bool(np.isfinite(pred) and abs(pred) > 1e-9
                         and abs(obs - pred) <= H1_TOL * abs(pred))
        recs.append({"disease": r["disease"], "real_cx": r["real_cx"],
                     "observed": obs, "predicted": pred,
                     "residual": float(obs - pred) if np.isfinite(pred) else None,
                     "c0": c0, "c1": c1, "curve_spearman": float(rs.statistic),
                     "explained": explained, "n_curve": len(cur)})
    R = pd.DataFrame(recs)
    R.to_csv(f"{RES}/265_dose_response.csv", index=False)
    n = len(R)

    out["C0_random_split_flat"] = {"n_pass": int(c0_ok), "n": n,
                                   "pass": bool(c0_ok >= 0.8 * n)}
    out["C1_curve_monotone"] = {"n_pass": int(c1_ok), "n": n,
                                "median_spearman": float(R.curve_spearman.median()),
                                "pass": bool(c1_ok >= 0.8 * n)}
    log("\nC0 隨機切夠平（幅度 ≤ 最極端複雜度切的 1/5）：%d/%d → %s"
        % (c0_ok, n, "過" if out["C0_random_split_flat"]["pass"] else "**不過**"))
    log("C1 曲線單調（|Spearman| > %.1f）：%d/%d，中位 %.3f → %s"
        % (C1_MIN_R, c1_ok, n, R.curve_spearman.median(),
           "過" if out["C1_curve_monotone"]["pass"] else "**不過**"))
    if not (out["C0_random_split_flat"]["pass"] and out["C1_curve_monotone"]["pass"]):
        out["verdict"] = "VOID_design_invalid"
        log("\n*** 判定：VOID_design_invalid ***")
        json.dump(out, open(f"{RES}/265_dose_response.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    n_exp = int(R.explained.sum())
    h1 = bool(n_exp >= H1_MIN)
    rs2 = spearmanr(R.observed.abs(), R.predicted.abs())
    h2 = bool(rs2.statistic > 0.5)
    resid = R.residual.dropna()
    out["H1_real_point_on_curve"] = {
        "rule": "真實幅度在曲線預測值的 ±%.0f%% 內者 ≥ %d/%d"
                % (H1_TOL * 100, H1_MIN, n),
        "n_explained": n_exp, "n": n, "confirmed": h1}
    out["H2_correlation"] = {"spearman_r": float(rs2.statistic),
                             "pvalue": float(rs2.pvalue), "confirmed": h2}
    out["H3_residual_direction"] = {
        "median_residual": float(resid.median()),
        "n_positive": int((resid > 0).sum()), "n": int(len(resid)),
        "note": "系統性為正 → 複雜度之外還有東西（可能是生物）"}

    log("\n=== 事先註冊的假設 ===")
    log("  H1 真實點落在曲線 ±%.0f%% 內：**%d/%d**（門檻 ≥%d，我猜 12–18）→ %s"
        % (H1_TOL * 100, n_exp, n, H1_MIN, "成立" if h1 else "判否"))
    log("  H2 觀測 vs 曲線預測 Spearman = **%+.3f**（p=%.3g，門檻 >0.5）→ %s"
        % (rs2.statistic, rs2.pvalue, "成立" if h2 else "判否"))
    log("  H3 殘差中位 **%+.4f**，為正者 %d/%d"
        % (resid.median(), (resid > 0).sum(), len(resid)))

    log("\n=== 逐資料集 ===")
    log("%-30s %8s %11s %11s %10s %6s"
        % ("疾病", "真實 cx", "觀測幅度", "曲線預測", "殘差", "落線上"))
    for _, r in R.sort_values("real_cx").iterrows():
        log("%-30s %8.3f %+11.4f %+11.4f %+10.4f %6s"
            % (str(r.disease)[:30], r.real_cx, r.observed, r.predicted,
               r.residual if r.residual is not None else float("nan"),
               "是" if r.explained else ""))

    out["verdict"] = ("tilt_needs_no_biology" if (h1 and h2) else
                      "complexity_insufficient" if not h1 else "partial")
    log("\n*** 判定：%s ***" % out["verdict"])
    if out["verdict"] == "tilt_needs_no_biology":
        log("    真實對比落在一條**完全沒有生物差異**的曲線上 →")
        log("    複雜度差異單獨就足以解釋傾斜的量級。")
    elif out["verdict"] == "complexity_insufficient":
        log("    複雜度解釋不了全部。殘差方向決定下一步：")
        log("    系統性為正 → 假象與真實訊號混在一起，那是更重要也更難的結論。")
    json.dump(out, open(f"{RES}/265_dose_response.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/265_dose_response.json、265_dose_response.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
