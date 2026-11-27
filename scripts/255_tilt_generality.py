#!/usr/bin/env python
"""步驟 255：表現量傾斜是 CP10K 的通性，還是本專案那個對比的特例？

規則全部來自 `results/255_PREREGISTRATION.md`（在下載任何外部表現資料之前提交，
commit e8d0ae4）。方法與步驟 248 完全相同，只換資料。
下載到 /var/tmp（不吃 raid），逐資料集快取結果，可中斷續跑。
"""
import json
import os
import sys
import time

for _v in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
    os.environ[_v] = "/etc/ssl/certs/ca-certificates.crt"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _compat  # noqa

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
DL = "/var/tmp/cxg_tilt"
CACHE = "/var/tmp/cxg_tilt_cache" + os.environ.get("TILT_TAG", "")
SEL = os.environ.get("TILT_SEL", "/var/tmp/tilt_selected.csv")
TAG = os.environ.get("TILT_TAG", "")
MIN_DETECT = 0.02
N_DEC = 10
C0_MAX_NULL, H1_MIN, H2_MIN_RATIO = 3, 15, 5.0
SEED = 0


def log(*a):
    print("[255]", *a, flush=True)


def decile_trend(abund, delta):
    """回傳 (Spearman(十分位序, 十分位 delta 中位), 十分位中位數清單)。"""
    q = pd.qcut(pd.Series(abund), N_DEC, labels=False, duplicates="drop")
    df = pd.DataFrame({"d": q, "v": delta}).dropna()
    med = df.groupby("d")["v"].median()
    if len(med) < 5:
        return float("nan"), []
    r = spearmanr(med.index.to_numpy(), med.to_numpy())
    return float(r.statistic), [float(x) for x in med.to_numpy()]


def process(row, rng):
    did = row.dataset_id
    path = f"{DL}/{did}.h5ad"
    if not os.path.exists(path) or os.path.getsize(path) < row.size_mb * 1e6 * 0.7:
        import urllib.request
        log("  下載 %s（%.0f MB）…" % (did[:8], row.size_mb))
        req = urllib.request.Request(
            row.url, headers={"User-Agent": "regulatory-genomics-pipeline"})
        with urllib.request.urlopen(req, timeout=900) as r, open(path, "wb") as fh:
            while True:
                b = r.read(1 << 22)
                if not b:
                    break
                fh.write(b)
    A = sc.read_h5ad(path)
    dis_col = A.obs["disease"].astype(str).to_numpy()
    tgt = row.disease
    m_n = dis_col == "normal"
    m_d = dis_col == tgt
    if m_n.sum() < 500 or m_d.sum() < 500:
        raise RuntimeError("群組細胞數不足：normal %d、%s %d"
                           % (m_n.sum(), tgt, m_d.sum()))
    A = A[m_n | m_d].copy()
    dis_col = A.obs["disease"].astype(str).to_numpy()
    m_n, m_d = dis_col == "normal", dis_col == tgt
    # 以原始 count 為準：若 X 已經正規化過，raw 優先
    if A.raw is not None and A.raw.shape[1] >= A.shape[1]:
        Xc = A.raw.X
        names = np.asarray(A.raw.var_names)
    else:
        Xc = A.X
        names = np.asarray(A.var_names)
    Xc = sp.csr_matrix(Xc)
    # 用整數性判斷是不是 count；非 count 就不做 CP10K（照實記錄）
    sample = Xc[:200].data[:5000]
    is_count = bool(len(sample) == 0 or np.allclose(sample, np.round(sample)))
    B = sc.AnnData(Xc)
    B.var_names = names
    if is_count:
        sc.pp.normalize_total(B, target_sum=1e4)
        sc.pp.log1p(B)
    # **全程稀疏**：保留集有 10 萬細胞級的資料集，densify 會吃掉數 GB 甚至 OOM。
    # 稀疏的 axis-0 平均與 (X>0) 計數都很便宜，所以不需要 toarray()。
    X = sp.csr_matrix(B.X)

    def cmean(Xs, rows=None):
        Y = Xs[rows] if rows is not None else Xs
        return np.asarray(Y.mean(axis=0)).ravel()

    det = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    ok = det >= MIN_DETECT
    X = X[:, ok]
    abund = cmean(X)
    i_n, i_d = np.where(m_n)[0], np.where(m_d)[0]
    d_real = cmean(X, i_d) - cmean(X, i_n)
    idx = i_d.copy()
    rng.shuffle(idx)
    nb = int(m_n.sum())
    if len(idx) < nb + 50:
        nb = max(len(idx) // 2, 50)
    hb, ha = idx[:nb], idx[nb:]
    d_null = cmean(X, ha) - cmean(X, hb)
    r_real, med_real = decile_trend(abund, d_real)
    r_null, med_null = decile_trend(abund, d_null)
    tot_n = float(np.asarray(X[i_n].sum(axis=1)).ravel().mean())
    tot_d = float(np.asarray(X[i_d].sum(axis=1)).ravel().mean())
    res = {"dataset_id": did, "disease": tgt, "is_count": is_count,
           "n_normal": int(m_n.sum()), "n_disease": int(m_d.sum()),
           "n_genes": int(ok.sum()),
           "spearman_real": r_real, "spearman_null": r_null,
           "range_real": (float(med_real[-1] - med_real[0]) if med_real else None),
           "range_null": (float(med_null[-1] - med_null[0]) if med_null else None),
           "decile_real": med_real, "decile_null": med_null,
           "mean_total_normal": tot_n, "mean_total_disease": tot_d}
    del A, B, X
    return res


def main():
    os.makedirs(DL, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    S = pd.read_csv(SEL)
    log("母體 %d 個資料集（事先固定，見 255_PREREGISTRATION.md）" % len(S))
    rng = np.random.default_rng(SEED)
    rows, failed = [], []
    t0 = time.time()
    for i, row in S.iterrows():
        cf = f"{CACHE}/{row.dataset_id}.json"
        if os.path.exists(cf):
            try:
                c = json.load(open(cf))
                (rows if c.get("ok") else failed).append(
                    c["res"] if c.get("ok") else
                    {"dataset_id": row.dataset_id, "error": c.get("error")})
                continue
            except Exception:
                pass
        try:
            res = process(row, rng)
            json.dump({"ok": True, "res": res}, open(cf, "w"))
            rows.append(res)
            log("  [%2d/%d] %-28s |r| 真實 %.3f｜虛無 %.3f｜幅度 %.4f vs %.4f"
                % (i + 1, len(S), row.disease[:28], abs(res["spearman_real"]),
                   abs(res["spearman_null"]), res["range_real"], res["range_null"]))
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, str(e)[:180])
            json.dump({"ok": False, "error": msg}, open(cf, "w"))
            failed.append({"dataset_id": row.dataset_id, "error": msg})
            log("  [%2d/%d] %-28s **失敗** %s" % (i + 1, len(S), row.disease[:28], msg))
        if os.path.exists(f"{DL}/{row.dataset_id}.h5ad"):
            os.remove(f"{DL}/{row.dataset_id}.h5ad")      # 用完即刪，不累積磁碟

    D = pd.DataFrame([{k: v for k, v in r.items()
                       if k not in ("decile_real", "decile_null")} for r in rows])
    if len(D):
        D.to_csv(f"{RES}/255_tilt_per_dataset{TAG}.csv", index=False)
    log("\n成功 %d／失敗 %d（耗時 %.1f 分）" % (len(rows), len(failed),
                                              (time.time() - t0) / 60))
    out = {"n_selected": int(len(S)), "n_ok": len(rows), "n_failed": len(failed),
           "failures": failed, "per_dataset": rows}
    if len(rows) < 10:
        out["verdict"] = "VOID_too_few_datasets"
        json.dump(out, open(f"{RES}/255_tilt_generality{TAG}.json", "w"),
                  indent=2, ensure_ascii=False)
        log("可用資料集不足 10 個 → 作廢")
        return 1

    ar = np.abs([r["spearman_real"] for r in rows])
    an = np.abs([r["spearman_null"] for r in rows])
    rr = np.abs([r["range_real"] for r in rows if r["range_real"] is not None])
    rn = np.abs([r["range_null"] for r in rows if r["range_null"] is not None])

    n_null_bad = int((an > 0.8).sum())
    c0 = bool(n_null_bad <= C0_MAX_NULL)
    out["C0_null_gate"] = {"rule": "虛無 |Spearman| > 0.8 的資料集 ≤ %d" % C0_MAX_NULL,
                           "n_null_monotone": n_null_bad, "n_total": len(rows),
                           "pass": c0}
    log("\nC0 虛無守門：虛無 |r| > 0.8 的有 **%d/%d** → %s"
        % (n_null_bad, len(rows), "過" if c0 else "**不過，整支作廢**"))
    if not c0:
        out["verdict"] = "VOID_statistic_creates_trend"
        json.dump(out, open(f"{RES}/255_tilt_generality{TAG}.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    n_real = int((ar > 0.8).sum())
    h1 = bool(n_real >= H1_MIN)
    ratio = float(np.median(rr) / np.median(rn)) if len(rn) and np.median(rn) > 0 else float("inf")
    h2 = bool(ratio > H2_MIN_RATIO)
    same_dir = [bool((r["mean_total_disease"] > r["mean_total_normal"])
                     == (r["spearman_real"] > 0)) for r in rows]
    h3 = float(np.mean(same_dir))

    out["H1_monotone_in_most"] = {
        "rule": "真實 |Spearman| > 0.8 的資料集 ≥ %d/%d" % (H1_MIN, len(rows)),
        "n_monotone": n_real, "n_total": len(rows),
        "median_abs_spearman": float(np.median(ar)), "confirmed": h1}
    out["H2_magnitude"] = {
        "rule": "真實幅度中位 ÷ 虛無幅度中位 > %.0f" % H2_MIN_RATIO,
        "median_range_real": float(np.median(rr)),
        "median_range_null": float(np.median(rn)),
        "ratio": ratio, "confirmed": h2}
    out["H3_direction_predictable"] = {
        "note": "描述性，不當門檻：傾斜方向是否與『哪一組平均總表現較高』一致",
        "agreement": h3}

    log("\n=== 事先註冊的假設 ===")
    log("  H1 真實 |r| > 0.8：**%d/%d**（預測 ≥%d，我猜 17–20）→ %s"
        % (n_real, len(rows), H1_MIN, "成立" if h1 else "判否"))
    log("     真實 |r| 中位 **%.3f**｜虛無 |r| 中位 %.3f"
        % (np.median(ar), np.median(an)))
    log("  H2 幅度比 = **%.1f 倍**（真實 %.4f vs 虛無 %.4f，預測 >5，我猜 >10）→ %s"
        % (ratio, np.median(rr), np.median(rn), "成立" if h2 else "判否"))
    log("  H3 方向一致率 **%.0f%%**（我猜 >80%%，描述性）" % (h3 * 100))

    log("\n=== 逐資料集 ===")
    log("%-30s %9s %9s %11s %11s" % ("疾病", "真實|r|", "虛無|r|", "真實幅度", "虛無幅度"))
    for r in sorted(rows, key=lambda x: -abs(x["spearman_real"])):
        log("%-30s %9.3f %9.3f %11.4f %11.4f"
            % (r["disease"][:30], abs(r["spearman_real"]), abs(r["spearman_null"]),
               r["range_real"] or float("nan"), r["range_null"] or float("nan")))

    out["verdict"] = ("tilt_is_general" if (h1 and h2) else
                      "tilt_is_specific_to_our_contrast" if not h1 else "partial")
    log("\n*** 判定：%s ***" % out["verdict"])
    if out["verdict"] == "tilt_is_general":
        log("    傾斜是 CP10K 的通性，不是本專案的特例 ——")
        log("    事先註冊、20 個獨立公開資料集、跨八種組織。")
    elif out["verdict"].startswith("tilt_is_specific"):
        log("    傾斜只在本專案那個對比上成立 → 方法學故事線只剩篩檢工具，照實寫。")
    json.dump(out, open(f"{RES}/255_tilt_generality{TAG}.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/255_tilt_generality%s.json、255_tilt_per_dataset%s.csv" % (TAG, TAG))
    return 0


if __name__ == "__main__":
    sys.exit(main())
