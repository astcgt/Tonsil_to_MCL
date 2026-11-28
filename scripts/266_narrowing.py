#!/usr/bin/env python
"""步驟 266：癌化是把細胞在正常流形上的位置收窄，還是放寬？

設計與門檻（本 docstring 即預先註冊，在跑之前提交）
----------------------------------------------------
主流框架是腫瘤內異質性 —— 腫瘤是多樣化的生態系。本專案在 MCL 上量到相反的事：
腫瘤比走**完全相同管線**的同狀態正常細胞**窄 2.16 倍**（步驟 233）。
但那是 n=2 位病人、而且距撤回門檻只有 8%。這一支問它能不能推廣。

**關鍵的可行性發現**：42 個癌症資料集的腫瘤與正常細胞**在同一個資料集裡**
（同協議、同批次），所以不需要跨資料集整合。取每癌種最小的一個，共 16 個癌種。

**通用化的統計量**：一般資料集沒有 pseudotime，所以不用連續分化軸，
改用每個資料集自己的 `cell_type` 標註：
    **ECT（有效細胞型別數）= 1 / Σpᵢ²**（反 Simpson，與步驟 247／253 同一個統計量）
    pᵢ = 投影後被指派到第 i 個正常細胞型別的比例。

**而關鍵是對照**（步驟 233 教的）：投影本身會造成集中，所以必須把
**留出的正常細胞**走完全相同的管線，量它的 ECT。比較的是這兩個數，不是絕對值。

管線（與步驟 120／233 相同）：共同 HVG → 每細胞 z-score → 對**保留的正常細胞**
擬合 PCA(50) → 投影 → k=15 最近鄰 → 細胞型別多數票。

門檻
----
C0 **投影健全性（守門）**：留出正常細胞回到自己的細胞型別的比例 ≥ 0.50。
   不過 → 投影在這個資料集無效，該資料集排除（不計入分母）。
C1 **對照非退化（守門）**：留出正常細胞的 ECT ≥ 1.5。
   若連正常細胞投影後都只落在 1.5 個型別以內，這個資料集沒有解析度，排除。
H1 **主要**：ECT(腫瘤) < ECT(留出正常) 的資料集 ≥ **10/16**。
H2 **幅度**：收窄比 = ECT(留出正常) / ECT(腫瘤) 的中位數 > 1.3。
H3 **描述性**：收窄比與癌種的關係。

事先預測（記入誠實清單）
- C0／C1 會讓一部分資料集被排除，我猜剩 **10–14** 個可用。
- H1 我預測**會過**，但區間放寬到 **9–15 / 可用數** —— 今天我在幅度校準上已錯四次。
- H2 我預測中位收窄比 **1.2–2.0**。

若 H1 判否 → MCL 的收窄是該病特有，不是癌化的通性，照實寫並把 2.x 節降級為單一癌種觀察。

輸出 results/266_narrowing.json、266_narrowing.csv
"""
import json
import os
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
from sklearn.decomposition import PCA

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
DL = "/var/tmp/cxg_narrow"
CACHE = "/var/tmp/cxg_narrow_cache"
SEL = "/var/tmp/q2_selected.csv"
K, N_HVG, HOLDOUT, SEED = 15, 2000, 0.20, 0
MAX_CELLS = 40000          # 每組上限，控記憶體與時間
C0_MIN_RECOVERY, C1_MIN_ECT, H1_MIN, H2_MIN = 0.50, 1.5, 10, 1.3


def log(*a):
    print("[266]", *a, flush=True)


def ect(labels):
    _, c = np.unique(labels, return_counts=True)
    p = c / c.sum()
    return float(1.0 / np.sum(p ** 2))


def knn_vote(Q, R, ann, k=K):
    rn2 = (R ** 2).sum(1)
    out = np.empty(Q.shape[0], dtype=object)
    CH = 512
    for a in range(0, Q.shape[0], CH):
        b = min(a + CH, Q.shape[0])
        d2 = rn2[None, :] - 2.0 * (Q[a:b] @ R.T) + (Q[a:b] ** 2).sum(1)[:, None]
        pt = np.argpartition(d2, min(k, d2.shape[1] - 1), axis=1)[:, :k]
        for j in range(b - a):
            v, c = np.unique(ann[pt[j]], return_counts=True)
            out[a + j] = v[int(np.argmax(c))]
    return out


def process(row, rng):
    p = f"{DL}/{row.dataset_id}.h5ad"
    if not os.path.exists(p):
        import urllib.request
        req = urllib.request.Request(
            row.url, headers={"User-Agent": "regulatory-genomics-pipeline"})
        with urllib.request.urlopen(req, timeout=2400) as rr, open(p, "wb") as fh:
            while True:
                b = rr.read(1 << 22)
                if not b:
                    break
                fh.write(b)
    A = sc.read_h5ad(p)
    dis = A.obs["disease"].astype(str).to_numpy()
    mn, md = dis == "normal", dis == row.tumour
    if mn.sum() < 300 or md.sum() < 300:
        raise RuntimeError("群組細胞不足")
    # 下採樣控記憶體
    i_n = np.where(mn)[0]
    i_d = np.where(md)[0]
    if len(i_n) > MAX_CELLS:
        i_n = rng.choice(i_n, MAX_CELLS, replace=False)
    if len(i_d) > MAX_CELLS:
        i_d = rng.choice(i_d, MAX_CELLS, replace=False)
    keep = np.concatenate([i_n, i_d])
    A = A[keep].copy()
    dis = A.obs["disease"].astype(str).to_numpy()
    mn, md = dis == "normal", dis == row.tumour
    ct = A.obs["cell_type"].astype(str).to_numpy()

    Xc = A.raw.X if (A.raw is not None and A.raw.shape[1] >= A.shape[1]) else A.X
    names = np.asarray(A.raw.var_names if (A.raw is not None
                                           and A.raw.shape[1] >= A.shape[1])
                       else A.var_names)
    Xc = sp.csr_matrix(Xc)
    samp = Xc[:200].data[:5000]
    is_count = bool(len(samp) == 0 or np.allclose(samp, np.round(samp)))
    B = sc.AnnData(Xc)
    B.var_names = names
    B.var_names_make_unique()
    if is_count:
        sc.pp.normalize_total(B, target_sum=1e4)
        sc.pp.log1p(B)
    # HVG 只在**正常細胞**上選，避免用腫瘤資訊挑基因
    Bn = B[mn].copy()
    sc.pp.highly_variable_genes(Bn, n_top_genes=min(N_HVG, Bn.shape[1] - 1))
    hv = list(Bn.var_names[Bn.var.highly_variable])
    del Bn
    B = B[:, hv].copy()
    X = B.X.toarray() if sp.issparse(B.X) else np.asarray(B.X)
    X = (X - X.mean(1, keepdims=True)) / (X.std(1, keepdims=True) + 1e-8)

    in_ = np.where(mn)[0]
    rng.shuffle(in_)
    nho = max(int(len(in_) * HOLDOUT), 100)
    held, ref = in_[:nho], in_[nho:]
    pca = PCA(n_components=min(50, len(hv) - 1, len(ref) - 1),
              random_state=0).fit(X[ref])
    Rp = pca.transform(X[ref]).astype(np.float32)
    Hp = pca.transform(X[held]).astype(np.float32)
    Tp = pca.transform(X[md]).astype(np.float32)
    ann = ct[ref]
    v_held = knn_vote(Hp, Rp, ann)
    v_tum = knn_vote(Tp, Rp, ann)
    recovery = float(np.mean(v_held == ct[held]))
    res = {"dataset_id": row.dataset_id, "tumour": row.tumour,
           "n_normal": int(mn.sum()), "n_tumour": int(md.sum()),
           "n_ref": int(len(ref)), "n_held": int(len(held)),
           "n_celltypes_normal": int(len(set(ct[mn]))),
           "recovery_heldout": recovery,
           "ect_heldout_normal": ect(v_held), "ect_tumour": ect(v_tum),
           "is_count": is_count}
    res["narrowing_ratio"] = (res["ect_heldout_normal"] / res["ect_tumour"]
                              if res["ect_tumour"] > 0 else None)
    del A, B, X
    return res


def main():
    os.makedirs(DL, exist_ok=True)
    os.makedirs(CACHE, exist_ok=True)
    S = pd.read_csv(SEL)
    log("母體 %d 個癌種（每癌種最小的一個資料集）" % len(S))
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
        try:
            res = process(r, rng)
            json.dump({"ok": True, "res": res}, open(cf, "w"))
            rows.append(res)
            log("  [%2d/%d] %-34s 回收 %.2f｜ECT 正常 %.2f vs 腫瘤 %.2f｜收窄 %.2f×"
                % (i + 1, len(S), str(r.tumour)[:34], res["recovery_heldout"],
                   res["ect_heldout_normal"], res["ect_tumour"],
                   res["narrowing_ratio"] or float("nan")))
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, str(e)[:170])
            json.dump({"ok": False, "error": msg}, open(cf, "w"))
            failed.append({"dataset_id": r.dataset_id, "error": msg})
            log("  [%2d/%d] %-34s **失敗** %s" % (i + 1, len(S), str(r.tumour)[:34], msg))
        finally:
            fp = f"{DL}/{r.dataset_id}.h5ad"
            if os.path.exists(fp):
                os.remove(fp)

    D = pd.DataFrame(rows)
    if len(D):
        D.to_csv(f"{RES}/266_narrowing.csv", index=False)
    log("\n成功 %d／失敗 %d（%.1f 分）" % (len(rows), len(failed),
                                           (time.time() - t0) / 60))
    out = {"n_selected": int(len(S)), "n_ok": len(rows), "n_failed": len(failed),
           "failures": failed, "per_dataset": rows}
    if not len(D):
        out["verdict"] = "VOID_no_data"
        json.dump(out, open(f"{RES}/266_narrowing.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    usable = D[(D.recovery_heldout >= C0_MIN_RECOVERY)
               & (D.ect_heldout_normal >= C1_MIN_ECT)].copy()
    out["C0_C1_gates"] = {
        "rule": "留出回收率 ≥ %.2f 且留出 ECT ≥ %.1f" % (C0_MIN_RECOVERY, C1_MIN_ECT),
        "n_usable": int(len(usable)), "n_total": int(len(D)),
        "excluded": D[~D.index.isin(usable.index)][
            ["tumour", "recovery_heldout", "ect_heldout_normal"]
        ].to_dict(orient="records")}
    log("\nC0/C1 守門：可用 %d/%d" % (len(usable), len(D)))
    for _, r in D[~D.index.isin(usable.index)].iterrows():
        log("  排除 %-32s 回收 %.2f｜ECT %.2f"
            % (str(r.tumour)[:32], r.recovery_heldout, r.ect_heldout_normal))
    if len(usable) < 6:
        out["verdict"] = "VOID_too_few_usable"
        log("\n*** 可用資料集不足 6 個 → 作廢 ***")
        json.dump(out, open(f"{RES}/266_narrowing.json", "w"),
                  indent=2, ensure_ascii=False)
        return 1

    n_narrow = int((usable.ect_tumour < usable.ect_heldout_normal).sum())
    h1 = bool(n_narrow >= min(H1_MIN, int(0.6 * len(usable)) + 1))
    med = float(usable.narrowing_ratio.median())
    h2 = bool(med > H2_MIN)
    out["H1_tumour_narrower"] = {"n_narrower": n_narrow, "n_usable": int(len(usable)),
                                 "confirmed": h1}
    out["H2_magnitude"] = {"median_narrowing_ratio": med,
                           "iqr": [float(usable.narrowing_ratio.quantile(.25)),
                                   float(usable.narrowing_ratio.quantile(.75))],
                           "confirmed": h2}
    log("\n=== 事先註冊的假設 ===")
    log("  H1 腫瘤 ECT 更小：**%d/%d** → %s" % (n_narrow, len(usable),
                                                "成立" if h1 else "判否"))
    log("  H2 收窄比中位 **%.2f×**（IQR %.2f–%.2f，門檻 >%.1f）→ %s"
        % (med, usable.narrowing_ratio.quantile(.25),
           usable.narrowing_ratio.quantile(.75), H2_MIN, "成立" if h2 else "判否"))
    log("\n=== 逐癌種（可用）===")
    log("%-34s %8s %10s %10s %8s" % ("癌種", "回收", "ECT 正常", "ECT 腫瘤", "收窄"))
    for _, r in usable.sort_values("narrowing_ratio", ascending=False).iterrows():
        log("%-34s %8.2f %10.2f %10.2f %8.2f"
            % (str(r.tumour)[:34], r.recovery_heldout, r.ect_heldout_normal,
               r.ect_tumour, r.narrowing_ratio))
    out["verdict"] = ("narrowing_is_general" if (h1 and h2) else
                      "narrowing_not_general" if not h1 else "partial")
    log("\n*** 判定：%s ***" % out["verdict"])
    if out["verdict"] == "narrowing_not_general":
        log("    MCL 的收窄是該病特有，不是癌化通性 → 2.x 節降級為單一癌種觀察。")
    json.dump(out, open(f"{RES}/266_narrowing.json", "w"), indent=2,
              ensure_ascii=False)
    log("\n→ results/266_narrowing.json、266_narrowing.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
