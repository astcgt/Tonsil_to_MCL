#!/usr/bin/env python
"""步驟 275：標記清單被豐度傾斜改寫 —— 在 20 個保留集公開資料集上檢定。

規則來自 `results/275_PREREGISTRATION.md`（在下載任何保留集資料之前提交，commit 050ebf0）。
方法與步驟 271／273 完全相同，只換資料。下載到 /var/tmp、用完即刪、逐資料集快取可續跑。
"""
import json
import os
import sys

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
DL = os.environ.get("MK_DL", "/var/tmp/cxg_markers_ho")
CACHE = os.environ.get("MK_CACHE", "/var/tmp/cxg_markers_ho_cache")
IDX = os.environ.get("CXG_INDEX", "/var/tmp/cxg_datasets.json")
HO = f"{RES}/255_tilt_per_dataset_heldout.csv"

MIN_DETECT = 0.02
TOPN, N_BINS = 200, 50
RIBO_PREFIX = ("RPL", "RPS", "MRPL", "MRPS", "EEF", "EIF")
G0_MAX_RIBO_NULL = 0.05
# 修訂 2026-11-28：讓 G0 有可能失敗的前置條件（見 275_PREREGISTRATION.md 修訂節）
MIN_RIBO_AVAILABLE = 20
G1_MIN_SD_R = 0.5
H_MIN_PASS = 12
H1_MIN_EXPLAINED = 0.50
H2_MAX_JACCARD = 0.33
SEED = 0


def log(*a):
    print("[275]", *a, flush=True)


def is_ribo(g):
    return str(g).upper().startswith(RIBO_PREFIX)


def resolve_urls(ids):
    """從本機既有的 CELLxGENE 索引解析下載 URL —— 不新增 API 查詢。"""
    idx = json.load(open(IDX))
    recs = idx if isinstance(idx, list) else idx.get("datasets", idx)
    out = {}
    for d in recs:
        did = d.get("dataset_id") or d.get("id")
        if did not in ids:
            continue
        for a in d.get("assets", []) or []:
            if str(a.get("filetype", "")).upper() == "H5AD" or \
               str(a.get("url", "")).endswith(".h5ad"):
                out[did] = (a.get("url"), float(a.get("filesize", 0)) / 1e6)
                break
    return out


def lists_from(abund, delta, names):
    """回傳 (前200 原始名單, 前200 z 名單, 指標, 分箱標準差序列)。"""
    x = np.log10(abund + 1e-9)
    q = np.quantile(x, np.linspace(0, 1, N_BINS + 1))
    q[0] -= 1e-9
    b = np.clip(np.digitize(x, q[1:-1]), 0, N_BINS - 1)
    cx, cy = [], []
    for k in range(N_BINS):
        m = b == k
        if m.sum() >= 5:
            cx.append(float(np.median(x[m])))
            cy.append(float(np.median(delta[m])))
    if len(cx) < 10:
        return None
    resid = delta - np.interp(x, cx, cy)
    sd = np.full(N_BINS, np.nan)
    for k in range(N_BINS):
        m = b == k
        if m.sum() >= 5:
            sd[k] = float(np.std(resid[m]))
    per = sd[b]
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(np.isfinite(per) & (per > 0), resid / per, -np.inf)
    raw_i = np.argsort(-delta)[:TOPN]
    z_i = np.argsort(-z)[:TOPN]
    raw, zc = set(names[raw_i]), set(names[z_i])
    inter = len(raw & zc)
    explained = float((np.abs(resid[raw_i]) < per[raw_i]).mean())
    return dict(jaccard=inter / (2 * TOPN - inter), n_intersect=int(inter),
                frac_explained=explained,
                ribo_raw=float(np.mean([is_ribo(g) for g in names[raw_i]])),
                ribo_z=float(np.mean([is_ribo(g) for g in names[z_i]])),
                sd_series=sd)


def process(row, rng):
    did, url, mb = row["dataset_id"], row["url"], row["size_mb"]
    path = f"{DL}/{did}.h5ad"

    def fetch():
        import urllib.request
        tmp = path + ".part"
        log("  下載 %s（%.0f MB）…" % (did[:8], mb))
        req = urllib.request.Request(
            url, headers={"User-Agent": "regulatory-genomics-pipeline"})
        with urllib.request.urlopen(req, timeout=1800) as r, open(tmp, "wb") as fh:
            while True:
                chunk = r.read(1 << 22)
                if not chunk:
                    break
                fh.write(chunk)
        os.replace(tmp, path)        # 只有下載完整才會出現在最終路徑

    # **檔案大小不是完整性的證明**（2026-11-28 實測：被中斷的下載留下 70% 以上
    # 的檔案，大小檢查放它過關，然後 h5py 以 "truncated file" 失敗）。
    # 唯一可靠的驗證是真的打開它。失敗就刪掉重抓一次。
    A = None
    for attempt in (1, 2):
        if not os.path.exists(path):
            fetch()
        try:
            A = sc.read_h5ad(path)
            break
        except Exception as e:
            if os.path.exists(path):
                os.remove(path)
            if attempt == 2:
                raise RuntimeError("兩次下載都無法開啟：%s" % e)
            log("  %s 檔案無法開啟（%s），刪除重抓" % (did[:8], type(e).__name__))
    dis = A.obs["disease"].astype(str).to_numpy()
    tgt = row["disease"]
    m_n, m_d = dis == "normal", dis == tgt
    if m_n.sum() < 500 or m_d.sum() < 500:
        raise RuntimeError("群組細胞數不足：normal %d、%s %d" % (m_n.sum(), tgt, m_d.sum()))
    A = A[m_n | m_d].copy()
    dis = A.obs["disease"].astype(str).to_numpy()
    m_n, m_d = dis == "normal", dis == tgt
    # **基因名必須是符號**。CELLxGENE schema 要求 var 索引是 ENSEMBL／GENCODE 識別碼
    # （/var/tmp/cxg_schema7.md:283），所以直接用 var_names 會讓所有前綴比對落空 ——
    # 2026-11-28 第一次執行就是這樣讓 G0 變成永遠通過的假閘門。
    # `feature_name` 是 CELLxGENE Discover 強制標註的符號欄位。
    def symbols(frame, fallback):
        # 用 pandas 的字串運算，不要用 np.char —— feature_name 常是 object/category
        # dtype，np.char 會丟 TypeError: string operation on non-string array。
        if "feature_name" in frame.columns:
            v = pd.Series(frame["feature_name"]).astype(str)
            if (~v.str.upper().str.startswith("ENSG")).mean() > 0.5:
                return v.to_numpy()
        return np.asarray(fallback).astype(str)

    if A.raw is not None and A.raw.shape[1] >= A.shape[1]:
        Xc = A.raw.X
        names = symbols(A.raw.var, A.raw.var_names)
    else:
        Xc = A.X
        names = symbols(A.var, A.var_names)
    Xc = sp.csr_matrix(Xc)
    sample = Xc[:200].data[:5000]
    is_count = bool(len(sample) == 0 or np.allclose(sample, np.round(sample)))
    B = sc.AnnData(Xc)
    B.var_names = names
    if is_count:
        sc.pp.normalize_total(B, target_sum=1e4)
        sc.pp.log1p(B)
    X = sp.csr_matrix(B.X)

    def cmean(Xs, rows=None):
        Y = Xs[rows] if rows is not None else Xs
        return np.asarray(Y.mean(axis=0)).ravel()

    det = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    ok = det >= MIN_DETECT
    X, names = X[:, ok], names[ok]
    # 前置條件（修訂 2026-11-28）：核糖體統計量必須有機會非零，否則 G0 不可能失敗。
    n_ribo = int(sum(is_ribo(g) for g in names))
    if n_ribo < MIN_RIBO_AVAILABLE:
        raise RuntimeError("可分析基因裡只有 %d 個核糖體／轉譯基因（需 ≥%d）"
                           "→ H3／G0 不可解讀，排除" % (n_ribo, MIN_RIBO_AVAILABLE))
    abund = cmean(X)
    i_n, i_d = np.where(m_n)[0], np.where(m_d)[0]
    d_real = cmean(X, i_d) - cmean(X, i_n)
    idx = i_d.copy()
    rng.shuffle(idx)
    nb = int(m_n.sum())
    if len(idx) < nb + 50:
        nb = max(len(idx) // 2, 50)
    d_null = cmean(X, idx[:nb]) - cmean(X, idx[nb:])

    LR = lists_from(abund, d_real, names)
    LN = lists_from(abund, d_null, names)
    if LR is None or LN is None:
        raise RuntimeError("可用分箱不足")
    sd = LR.pop("sd_series")
    LN.pop("sd_series")
    good = np.isfinite(sd)
    r_sd, _ = spearmanr(np.where(good)[0], sd[good])
    res = {"dataset_id": did, "disease": tgt, "is_count": is_count,
           "n_normal": int(m_n.sum()), "n_disease": int(m_d.sum()),
           "n_genes": int(ok.sum()), "n_ribo_available": n_ribo,
           "sd_vs_bin_spearman": float(r_sd),
           "range_real": float(abs(np.nanmax(d_real) - np.nanmin(d_real))),
           **{k: v for k, v in LR.items()},
           **{"null_" + k: v for k, v in LN.items()}}
    del A, B, X
    return res


def main():
    os.makedirs(DL, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    rng = np.random.default_rng(SEED)
    H = pd.read_csv(HO)
    ids = set(H.dataset_id)
    urls = resolve_urls(ids)
    log("保留集 %d 個資料集｜索引解析出 URL %d 個" % (len(ids), len(urls)))
    miss = sorted(ids - set(urls))
    if miss:
        log("  ⚠ 無法解析 URL：%s" % ", ".join(x[:8] for x in miss))

    rows, failed = [], []
    for _, h in H.iterrows():
        did = h.dataset_id
        cf = f"{CACHE}/{did}.json"
        if os.path.exists(cf):
            c = json.load(open(cf))
            (rows if "error" not in c else failed).append(c)
            continue
        if did not in urls:
            failed.append({"dataset_id": did, "error": "no url in local index"})
            continue
        u, mb = urls[did]
        try:
            r = process({"dataset_id": did, "disease": h.disease,
                         "url": u, "size_mb": mb}, rng)
            json.dump(r, open(cf, "w"))
            rows.append(r)
            log("  %s %-34s 解釋掉 %.1f%%｜Jaccard %.3f｜核糖體 %.1f%%→%.1f%%"
                % (did[:8], str(h.disease)[:34], r["frac_explained"] * 100,
                   r["jaccard"], r["ribo_raw"] * 100, r["ribo_z"] * 100))
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, e)
            # 暫時性的 I/O／網路錯誤**不要**寫進快取 —— 否則一次斷線會被記成
            # 永久失敗，下次執行直接跳過（2026-11-28 實測踩到）。
            transient = isinstance(e, (OSError, IOError, TimeoutError)) or \
                "無法開啟" in str(e) or "truncated" in str(e).lower()
            if not transient:
                json.dump({"dataset_id": did, "error": msg}, open(cf, "w"))
            failed.append({"dataset_id": did, "error": msg,
                           "transient_not_cached": bool(transient)})
            log("  %s 失敗%s：%s"
                % (did[:8], "（暫時性，未快取）" if transient else "", msg[:110]))
        finally:
            if os.path.exists(f"{DL}/{did}.h5ad"):
                os.remove(f"{DL}/{did}.h5ad")      # 用完即刪，不累積磁碟

    D = pd.DataFrame(rows)
    out = {"prereg": "results/275_PREREGISTRATION.md",
           "n_selected": int(len(H)), "n_ok": int(len(D)),
           "n_failed": int(len(failed)), "failures": failed}
    if len(D) == 0:
        out["verdict"] = "VOID_no_usable_dataset"
        json.dump(out, open(f"{RES}/275_markers_heldout.json", "w"),
                  indent=1, ensure_ascii=False)
        log("*** 判定：VOID_no_usable_dataset ***")
        return 1

    # ---- G0 / G1 逐資料集守門 ----
    D["G0"] = D.null_ribo_z < G0_MAX_RIBO_NULL
    D["G1"] = D.sd_vs_bin_spearman > G1_MIN_SD_R
    U = D[D.G0 & D.G1].copy()
    out["G0_G1"] = {"n_total": int(len(D)),
                    "n_excluded_G0": int((~D.G0).sum()),
                    "n_excluded_G1": int((~D.G1).sum()),
                    "n_usable": int(len(U))}
    log("\nG0（虛無 z 清單核糖體 <5%%）排除 %d 個｜G1（殘差 sd 隨豐度升，Spearman >0.5）"
        "排除 %d 個 → 可用 %d/%d"
        % ((~D.G0).sum(), (~D.G1).sum(), len(U), len(D)))

    # ---- C1 改寫必須與傾斜連動 ----
    if len(U) >= 8:
        c1r, c1p = spearmanr(U.range_real, U.jaccard)
    else:
        c1r, c1p = float("nan"), 1.0
    c1 = bool(np.isfinite(c1r) and c1r < 0 and c1p < 0.05)
    out["C1_rewriting_tracks_tilt"] = {
        "spearman_range_vs_jaccard": float(c1r), "p": float(c1p),
        "n": int(len(U)), "rule": "r < 0 且 p < 0.05", "pass": c1}
    log("C1 傾斜幅度 vs Jaccard 的 Spearman = %+.3f（p=%.4g、n=%d）→ %s"
        % (c1r, c1p, len(U), "過" if c1 else "**否**"))
    D.to_csv(f"{RES}/275_markers_heldout.csv", index=False)
    if not c1:
        out["verdict"] = "VOID_rewriting_unrelated_to_tilt"
        json.dump(out, open(f"{RES}/275_markers_heldout.json", "w"),
                  indent=1, ensure_ascii=False)
        log("\n*** 判定：VOID_rewriting_unrelated_to_tilt ***")
        return 0

    # ---- H1 / H2 / H3 ----
    n1 = int((U.frac_explained >= H1_MIN_EXPLAINED).sum())
    n2 = int((U.jaccard < H2_MAX_JACCARD).sum())
    out["H1_list_composition"] = {
        "n_above": n1, "n_usable": int(len(U)), "rule": "≥ %d" % H_MIN_PASS,
        "median_frac_explained": float(U.frac_explained.median()),
        "confirmed": bool(n1 >= H_MIN_PASS)}
    out["H2_list_identity"] = {
        "n_below": n2, "n_usable": int(len(U)), "rule": "≥ %d" % H_MIN_PASS,
        "median_jaccard": float(U.jaccard.median()),
        "confirmed": bool(n2 >= H_MIN_PASS)}
    out["H3_list_character"] = {
        "median_ribo_raw": float(U.ribo_raw.median()),
        "median_ribo_z": float(U.ribo_z.median()),
        "declare_set_ribo_raw": 0.420, "declare_set_ribo_z": 0.010}
    log("\nH1 被傾斜解釋掉 ≥50%% 的資料集：**%d/%d**（中位 %.1f%%，門檻 ≥%d）→ %s"
        % (n1, len(U), U.frac_explained.median() * 100, H_MIN_PASS,
           "過" if n1 >= H_MIN_PASS else "否"))
    log("H2 Jaccard <0.33 的資料集：**%d/%d**（中位 %.3f，門檻 ≥%d）→ %s"
        % (n2, len(U), U.jaccard.median(), H_MIN_PASS,
           "過" if n2 >= H_MIN_PASS else "否"))
    log("H3 核糖體比例跨資料集中位：未校正 %.1f%% → z 校正 %.1f%%"
        "（宣告集是 42.0%% → 1.0%%）"
        % (U.ribo_raw.median() * 100, U.ribo_z.median() * 100))

    ok1, ok2 = n1 >= H_MIN_PASS, n2 >= H_MIN_PASS
    out["verdict"] = ("rewriting_general_on_heldout" if (ok1 and ok2)
                      else "partial" if (ok1 or ok2) else "not_general")
    json.dump(out, open(f"{RES}/275_markers_heldout.json", "w"),
              indent=1, ensure_ascii=False)
    log("\n" + "=" * 62)
    log("*** 判定：%s ***" % out["verdict"])
    log("→ results/275_markers_heldout.json、275_markers_heldout.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
