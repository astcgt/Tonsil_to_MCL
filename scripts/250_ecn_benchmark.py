#!/usr/bin/env python
"""步驟 250：已發表的「疾病 vs 正常」單細胞資料，對照組的有效捐贈者數是多少？

規則全部來自 `results/250_PREREGISTRATION.md`（在看到任何分布之前提交，commit 2cc0fd4）。
只用 HTTP range request 讀 h5ad 的 `obs`，**不下載表現矩陣**。
結果逐資料集快取到磁碟，可中斷續跑。
"""
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

for _v in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
    os.environ[_v] = "/etc/ssl/certs/ca-certificates.crt"

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CACHE = "/var/tmp/cxg_ecn_cache"          # 不吃 raid 配額
CAND = "/var/tmp/cxg_candidates.json"
API = "https://api.cellxgene.cziscience.com/curation/v1/datasets?limit=3000"
UA = "regulatory-genomics-pipeline"
PER_DATASET_TIMEOUT = 240
# 瓶頸是請求延遲不是頻寬（遠端 h5ad 的 obs 要很多次 range request），
# 所以用執行緒並行。**母體不變**（仍是全部 323 個），只改處理順序與並行度，
# 因此不影響 250_PREREGISTRATION.md 的任何判準。
N_WORKERS = 16
BLOCK = 2 ** 23          # 8 MiB，減少 round trip 次數


def log(*a):
    print("[250]", *a, flush=True)


def fetch_candidates():
    """事先固定的母體：人類、未 tombstone、disease 同時含 normal 與至少一個疾病。"""
    import ssl
    import urllib.request
    ctx = ssl.create_default_context(cafile="/etc/ssl/certs/ca-certificates.crt")
    req = urllib.request.Request(API, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=180, context=ctx) as r:
        D = json.load(r)
    out = []
    for d in D:
        if d.get("tombstone"):
            continue
        if "Homo sapiens" not in [o["label"] for o in (d.get("organism") or [])]:
            continue
        dis = [x["label"] for x in (d.get("disease") or [])]
        if "normal" not in dis or len(dis) < 2:
            continue
        h5 = [a for a in (d.get("assets") or []) if a.get("filetype") == "H5AD"]
        if not h5:
            continue
        out.append({"dataset_id": d["dataset_id"], "url": h5[0]["url"],
                    "filesize": h5[0]["filesize"],
                    "cell_count": d.get("cell_count"),
                    "n_donors_api": len(d.get("donor_id") or []),
                    "diseases": dis,
                    "collection": (d.get("collection_name") or "")[:90],
                    "doi": d.get("collection_doi") or ""})
    return out


def read_obs_cols(url, cols=("donor_id", "disease", "cell_type")):
    import fsspec
    import h5py
    fs = fsspec.filesystem("https", client_kwargs={"trust_env": False})
    res = {}
    with fs.open(url, "rb", block_size=BLOCK) as f:
        with h5py.File(f, "r") as h:
            obs = h["obs"]
            for c in cols:
                if c not in obs:
                    res[c] = None
                    continue
                g = obs[c]
                if isinstance(g, h5py.Group):
                    cats = [x.decode() if isinstance(x, bytes) else str(x)
                            for x in g["categories"][:]]
                    codes = g["codes"][:]
                    res[c] = np.array([cats[i] if 0 <= i < len(cats) else "NA"
                                       for i in codes])
                else:
                    v = g[:]
                    res[c] = np.array([x.decode() if isinstance(x, bytes) else str(x)
                                       for x in v])
    return res


def ecn(counts):
    n = np.asarray(counts, dtype=float)
    p = n / n.sum()
    return float(1.0 / np.sum(p ** 2))


def main():
    os.makedirs(CACHE, exist_ok=True)
    if os.path.exists(CAND):
        cands = json.load(open(CAND))
        if cands and "dataset_id" not in cands[0]:
            cands = None
    else:
        cands = None
    if not cands:
        log("向 curation API 取母體…")
        cands = fetch_candidates()
        json.dump(cands, open(CAND, "w"))
    log("母體：%d 個人類資料集（disease 同時含 normal 與疾病）" % len(cands))

    rows, failed = [], []
    t0 = time.time()

    todo = []
    for c in cands:
        cf = f"{CACHE}/{c['dataset_id']}.json"
        if os.path.exists(cf):
            try:
                cached = json.load(open(cf))
                if cached.get("ok"):
                    rows.extend(cached["rows"])
                else:
                    failed.append({"dataset_id": c["dataset_id"],
                                   "error": cached.get("error", "cached_fail")})
                continue
            except Exception:
                pass
        todo.append(c)
    todo.sort(key=lambda c: c["filesize"])      # 小檔先，部分結果早可用
    log("快取已有 %d 個群組、%d 個失敗；待處理 %d 個資料集（小檔優先，%d 執行緒）"
        % (len(rows), len(failed), len(todo), N_WORKERS))

    def one(c):
        try:
            o = read_obs_cols(c["url"])
            don, dis = o["donor_id"], o["disease"]
            if don is None or dis is None:
                raise RuntimeError("obs 缺 donor_id 或 disease")
            rr = []
            for d in np.unique(dis):
                m = dis == d
                u, ct = np.unique(don[m], return_counts=True)
                rr.append({"dataset_id": c["dataset_id"],
                           "collection": c["collection"], "doi": c["doi"],
                           "group": str(d), "is_normal": bool(d == "normal"),
                           "n_cells": int(m.sum()), "n_donors": int(len(u)),
                           "ECN": ecn(ct),
                           "max_donor_frac": float(ct.max() / ct.sum()),
                           "n_donors_api": c["n_donors_api"],
                           "filesize_mb": round(c["filesize"] / 1e6, 1)})
            json.dump({"ok": True, "rows": rr},
                      open(f"{CACHE}/{c['dataset_id']}.json", "w"))
            return c["dataset_id"], rr, None
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, str(e)[:160])
            json.dump({"ok": False, "error": msg},
                      open(f"{CACHE}/{c['dataset_id']}.json", "w"))
            return c["dataset_id"], None, msg

    done = 0
    with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
        futs = {ex.submit(one, c): c for c in todo}
        for fu in as_completed(futs):
            did, rr, err = fu.result()
            done += 1
            if rr is not None:
                rows.extend(rr)
            else:
                failed.append({"dataset_id": did, "error": err})
            if done % 20 == 0 or done == len(todo):
                log("  %d/%d（群組 %d、失敗 %d、已耗 %.1f 分）"
                    % (done, len(todo), len(rows), len(failed),
                       (time.time() - t0) / 60))

    D = pd.DataFrame(rows)
    D.to_csv(f"{RES}/250_ecn_benchmark.csv.gz", index=False, compression="gzip")
    log("\n讀成功 %d 個資料集、共 %d 個群組｜失敗 %d 個資料集"
        % (D.dataset_id.nunique() if len(D) else 0, len(D), len(failed)))

    out = {"n_candidates": len(cands),
           "n_datasets_read": int(D.dataset_id.nunique()) if len(D) else 0,
           "n_groups": int(len(D)), "n_failed": len(failed),
           "failures": failed[:40]}
    if not len(D):
        out["verdict"] = "VOID_no_data"
        json.dump(out, open(f"{RES}/250_ecn_benchmark.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # ------------------------------------------------------ C0 / C1 ---
    bad = D[(D.ECN < 1 - 1e-9) | (D.ECN > D.n_donors + 1e-9)]
    c0 = bool(len(bad) == 0)
    one = D[D.n_donors == 1]
    c1 = bool(len(one) == 0 or np.allclose(one.ECN, 1.0))
    out["C0_bounds"] = {"rule": "1 ≤ ECN ≤ D", "n_violations": int(len(bad)),
                        "pass": c0}
    out["C1_single_donor"] = {"rule": "單一捐贈者群組的 ECN 必須恰為 1",
                              "n_single_donor_groups": int(len(one)), "pass": c1}
    log("\nC0 邊界（1 ≤ ECN ≤ D）：違反 %d 筆 → %s" % (len(bad), "過" if c0 else "不過"))
    log("C1 單一捐贈者群組 %d 個，ECN 是否恰為 1 → %s"
        % (len(one), "過" if c1 else "不過"))
    if not (c0 and c1):
        out["verdict"] = "VOID_implementation_error"
        json.dump(out, open(f"{RES}/250_ecn_benchmark.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    # ------------------------------------------------------ H1–H4 ---
    N = D[D.is_normal].copy()
    N["ecn_over_d"] = N.ECN / N.n_donors
    log("\n=== 對照組（normal 群組）共 %d 個 ===" % len(N))
    log("  細胞數   中位 %8.0f（IQR %.0f–%.0f）"
        % (N.n_cells.median(), N.n_cells.quantile(.25), N.n_cells.quantile(.75)))
    log("  捐贈者 D 中位 %8.1f（IQR %.0f–%.0f）"
        % (N.n_donors.median(), N.n_donors.quantile(.25), N.n_donors.quantile(.75)))
    log("  **ECN**   中位 %8.2f（IQR %.2f–%.2f）"
        % (N.ECN.median(), N.ECN.quantile(.25), N.ECN.quantile(.75)))

    h1_med = float(N.ecn_over_d.median())
    h1 = bool(0.6 <= h1_med <= 0.8)
    big = N[N.n_donors >= 5]
    h2_frac = float((big.ECN < 3).mean()) if len(big) else float("nan")
    h2 = bool(0.25 <= h2_frac <= 0.50) if len(big) else False
    h3_frac = float((N.ECN < 1.5).mean())
    h3 = bool(0.10 <= h3_frac <= 0.25)
    from scipy.stats import spearmanr
    rs = spearmanr(N.n_cells, N.ECN)
    h4 = bool(abs(rs.statistic) < 0.3)

    out["H1_ecn_over_d"] = {"prediction": "中位 0.6–0.8", "median": h1_med,
                            "iqr": [float(N.ecn_over_d.quantile(.25)),
                                    float(N.ecn_over_d.quantile(.75))],
                            "confirmed": h1}
    out["H2_many_reported_few_effective"] = {
        "prediction": "D≥5 的對照組中 ECN<3 的比例 25–50%",
        "n_with_d_ge_5": int(len(big)), "frac": h2_frac, "confirmed": h2}
    out["H3_effectively_one_donor"] = {
        "prediction": "對照組 ECN<1.5 的比例 10–25%",
        "frac": h3_frac, "n": int((N.ECN < 1.5).sum()), "confirmed": h3}
    out["H4_independent_of_cell_count"] = {
        "prediction": "|Spearman(N_cells, ECN)| < 0.3",
        "spearman_r": float(rs.statistic), "pvalue": float(rs.pvalue),
        "confirmed": h4}
    out["descriptives"] = {
        "normal_groups": int(len(N)),
        "median_cells": float(N.n_cells.median()),
        "median_donors": float(N.n_donors.median()),
        "median_ECN": float(N.ECN.median()),
        "frac_ecn_lt_2": float((N.ECN < 2).mean()),
        "frac_ecn_lt_1_5": h3_frac,
        "frac_ecn_lt_1_2": float((N.ECN < 1.2).mean()),
        "median_max_donor_frac": float(N.max_donor_frac.median())}

    log("\n=== 事先註冊的四個假設 ===")
    log("  H1 ECN/D 中位 = **%.3f**（預測 0.6–0.8）→ %s" % (h1_med, "成立" if h1 else "判否"))
    log("  H2 D≥5 的對照組（n=%d）中 ECN<3 的比例 = **%.1f%%**（預測 25–50%%）→ %s"
        % (len(big), h2_frac * 100, "成立" if h2 else "判否"))
    log("  H3 對照組 ECN<1.5 的比例 = **%.1f%%**（%d/%d，預測 10–25%%）→ %s"
        % (h3_frac * 100, (N.ECN < 1.5).sum(), len(N), "成立" if h3 else "判否"))
    log("  H4 Spearman(細胞數, ECN) = **%+.3f**（p=%.3g，預測 |r|<0.3）→ %s"
        % (rs.statistic, rs.pvalue, "成立" if h4 else "判否"))
    log("\n  其他描述：ECN<2 的比例 %.1f%%｜ECN<1.2 的比例 %.1f%%｜"
        "最大捐贈者佔比中位 %.3f"
        % ((N.ECN < 2).mean() * 100, (N.ECN < 1.2).mean() * 100,
           N.max_donor_frac.median()))
    log("  對照：本專案的被減數 ECN = 1.073、最大捐贈者佔比 0.965")

    out["verdict"] = {"H1": h1, "H2": h2, "H3": h3, "H4": h4,
                      "n_confirmed": int(sum([h1, h2, h3, h4]))}
    json.dump(out, open(f"{RES}/250_ecn_benchmark.json", "w"),
              indent=2, ensure_ascii=False)
    log("\n→ results/250_ecn_benchmark.json、250_ecn_benchmark.csv.gz")
    return 0


if __name__ == "__main__":
    sys.exit(main())
