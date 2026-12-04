#!/usr/bin/env python
"""步驟 351 的前置驗證：349 dump 出來的虛無集，是不是 349 實際用的那一組？

預先註冊修訂 10（results/351_PREREGISTRATION.md，commit 59c3d5a）。

做兩件事：
  1. 用 dump 出來的 net 只跑 REAL＋NULL0000–NULL0019 的 ULM，
     比對 results/349_null_deltas.csv 的對應值。相符 → 同一組虛無。
  2. 把 349 用來分層的表現量（lognorm 逐基因平均）與排名寫出來，
     給 351 的「近鄰配對」臂 S1 用，省得主腳本再讀 4.6 GB 的殘差檔。

用法：env/tonsilmcl/bin/python -I scripts/351_verify_null_sets.py
輸出：results/351_verify.json、results/351_expr_rank.csv
"""
import json
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import anndata as ad
import numpy as np
import pandas as pd
import decoupler as dc
import scipy.sparse as sp

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
PROC = f"{B}/data/processed"
N_CHECK = 20
TOL = 1e-9
N_STRATA = 5


def log(*a):
    print("[351v]", *a, flush=True)


def dense(M):
    return M.toarray() if sp.issparse(M) else np.asarray(M)


def per_patient_delta(score, don, tum):
    out = {}
    for key, d in (("A", "M102"), ("B", "M413")):
        out[key] = score[(don == d) & tum].mean(axis=0) - score[(don == d) & ~tum].mean(axis=0)
    return out


def main():
    out = {"step": "351-verify", "prereg": "results/351_PREREGISTRATION.md",
           "n_check": N_CHECK, "tol": TOL}

    net = pd.read_csv(f"{RES}/349_null_sets.csv")
    keep = ["REAL"] + ["NULL%04d" % i for i in range(N_CHECK)]
    sub = net[net.source.isin(keep)].copy()
    out["net"] = {"file": "results/349_null_sets.csv", "n_rows_total": int(len(net)),
                  "n_sources_total": int(net.source.nunique()),
                  "n_rows_checked": int(len(sub))}
    log("net:", out["net"])

    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names).values.astype(bool)
    don = lab.obs.donor_id.reindex(A.obs_names).values.astype(str)
    genes = pd.Index(A.var_names)

    # ---------- 表現量與排名（與 349 同一條算法：dense(A.X).mean(axis=0)） ----------
    Xo = dense(A.X)
    expr = pd.Series(Xo.mean(axis=0), index=genes)
    rk = expr.rank(method="first")
    strata = pd.qcut(rk, N_STRATA, labels=False)
    er = pd.DataFrame({"gene": genes, "mean_expr": expr.values,
                       "rank": rk.values, "stratum": strata.values})
    er.to_csv(f"{RES}/351_expr_rank.csv", index=False)
    out["expr_rank"] = {"file": "results/351_expr_rank.csv", "n_genes": int(len(er)),
                        "note": "lognorm 逐基因平均，20794 顆 MCL B 細胞，與 349 同一算法"}
    log("expr_rank 已寫出", er.shape)

    # ---------- ULM 只跑 21 組 ----------
    Ao = ad.AnnData(X=Xo, obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                    var=A.var.copy())
    del Xo
    log("跑 ULM（observed）")
    dc.mt.ulm(Ao, net=sub, tmin=5, verbose=False)
    log("跑 ULM（expected）")
    dc.mt.ulm(Ae, net=sub, tmin=5, verbose=False)
    c = Ao.obsm["score_ulm"].columns.intersection(Ae.obsm["score_ulm"].columns)
    D = Ao.obsm["score_ulm"][c].values - Ae.obsm["score_ulm"][c].values
    d = {k: pd.Series(v, index=c) for k, v in per_patient_delta(D, don, tum).items()}

    ref = pd.read_csv(f"{RES}/349_null_deltas.csv", index_col=0)
    rows = []
    for i in range(N_CHECK):
        s = "NULL%04d" % i
        if s not in c:
            rows.append({"source": s, "in_ulm": False})
            continue
        rows.append({"source": s, "in_ulm": True,
                     "ours_A": float(d["A"][s]), "ref_A": float(ref.loc[s, "null_delta_A"]),
                     "ours_B": float(d["B"][s]), "ref_B": float(ref.loc[s, "null_delta_B"])})
        rows[-1]["maxdiff"] = max(abs(rows[-1]["ours_A"] - rows[-1]["ref_A"]),
                                  abs(rows[-1]["ours_B"] - rows[-1]["ref_B"]))
    cmp = pd.DataFrame(rows)
    ok = bool(cmp["in_ulm"].all() and (cmp["maxdiff"] < TOL).all())
    out["G1c_null_set_identity"] = {
        "requirement": "dump 出來的 NULL0000–%04d 的 ULM delta 與 349_null_deltas.csv "
                       "相差 < %g" % (N_CHECK - 1, TOL),
        "max_over_sets": float(cmp["maxdiff"].max()) if "maxdiff" in cmp else None,
        "n_compared": int(cmp["in_ulm"].sum()),
        "per_set": rows, "pass": ok}
    log("G1c:", ok, "| 最大差", out["G1c_null_set_identity"]["max_over_sets"])

    if "REAL" in c:
        out["real_delta_from_dumped_net"] = {"A": float(d["A"]["REAL"]),
                                            "B": float(d["B"]["REAL"])}
        log("REAL delta（用 dump 的 net）:", out["real_delta_from_dumped_net"])

    out["verdict"] = "SAME_NULL_SETS" if ok else "VOID_set_mismatch"
    json.dump(out, open(f"{RES}/351_verify.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=float)
    log("DONE 判定:", out["verdict"])
    if not ok:
        raise SystemExit("虛無集身分不符 → 351 不可用這組虛無")


if __name__ == "__main__":
    main()
