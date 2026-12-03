#!/usr/bin/env python
"""步驟 347c（**未預先註冊的描述**）：`SLC7A11` 的「約 200 倍窗口」按病人拆開是多少？

為什麼有這一步
--------------
步驟 347 查外部活化 B 細胞時，順手看到腫瘤的 `SLC7A11` 兩位病人差很多。
主線第 4 節的窗口是兩位合併的數字。本步驟只把同一份資料按病人拆開描述，
所有組別都用同一個估計量（原始計數的 pseudobulk：總計數 ÷ 總文庫 × 1e6）。

**本步驟沒有預先註冊**，只能用來**削弱**或限定既有主張，不能支持新主張。

用法：env/tonsilmcl/bin/python -I scripts/347c_slc7a11_by_patient.py
輸出：results/347c_slc7a11_by_patient.json
"""
import json
import os

import anndata as ad
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.dirname(HERE)
GENE = "SLC7A11"


def pb_cpm(X, rows, j):
    sub = X[rows]
    tot = float(sub.sum())
    return float(sub[:, j].sum() / tot * 1e6) if tot > 0 else float("nan")


def main():
    raw = ad.read_h5ad(f"{B}/data/processed/mcl_gex_raw.h5ad")
    lab = ad.read_h5ad(f"{B}/data/processed/mcl_tumor_labeled.h5ad", backed="r")
    obs = lab.obs[["donor_id", "is_tumor"]].copy()
    obs["is_tumor"] = obs.is_tumor.astype(str) == "True"
    idx = pd.Index(raw.obs_names).get_indexer(obs.index)
    assert (idx >= 0).all()
    X = raw.X.tocsr()
    j = list(raw.var_names).index(GENE)
    out = {"step": "347c", "preregistered": False, "estimator": "pseudobulk CPM = 總計數 ÷ 總文庫 × 1e6（原始計數）",
           "note": "未預先註冊的描述；只能限定既有主張"}
    mcl = {}
    for d in ("M102", "M413"):
        for nm, m in (("tumour", obs.is_tumor), ("nontumour_B", ~obs.is_tumor)):
            rows = idx[((obs.donor_id == d) & m).values]
            col = np.asarray(X[rows][:, j].todense()).ravel()
            mcl[f"{d}_{nm}"] = {"n_cells": int(len(rows)), "pseudobulk_cpm": pb_cpm(X, rows, j),
                                "frac_cells_pos": float((col > 0).mean()) if len(rows) else float("nan")}
    out["mcl"] = mcl
    R = ad.read_h5ad(f"{B}/data/processed/ref_normalB_multiome.h5ad")
    st = R.obs.annotation.astype(str).values
    Xr = R.X.tocsr()
    jr = list(R.var_names).index(GENE)
    out["tonsil"] = {s: {"n_cells": int((st == s).sum()), "pseudobulk_cpm": pb_cpm(Xr, np.flatnonzero(st == s), jr)}
                     for s in ("NBC", "NBC early activation", "ncsMBC", "csMBC")}
    m102, m413 = mcl["M102_tumour"]["pseudobulk_cpm"], mcl["M413_tumour"]["pseudobulk_cpm"]
    out["M102_over_M413_tumour"] = m102 / m413 if m413 > 0 else None
    out["M413_tumour_over_tonsil_ncsMBC"] = m413 / out["tonsil"]["ncsMBC"]["pseudobulk_cpm"]
    out["M102_tumour_over_tonsil_ncsMBC"] = m102 / out["tonsil"]["ncsMBC"]["pseudobulk_cpm"]
    json.dump(out, open(f"{B}/results/347c_slc7a11_by_patient.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
