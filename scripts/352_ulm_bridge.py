#!/usr/bin/env python
"""步驟 352（橋接臂）：351 相對 349 同時改了三件事，把它們拆開。

預先註冊：results/352_PREREGISTRATION.md（commit ad45edd）

三臂：
  B1  349 的統計量 ULM(obs) − ULM(exp)，配**近鄰 50** 虛無（只改配對解析度）
  B2  同一統計量拆成 observed 項與 expected 項（真集與全部虛無都算）
  B3  ULM 尺度、只用 observed（即拿掉圖譜扣除），配兩條虛無臂

`per_patient_delta` 與 `dense` 直接 import 349，確保與 349 逐字相同。

用法：env/tonsilmcl/bin/python -I scripts/352_ulm_bridge.py
輸出：results/352_ulm_bridge.json、results/352_ulm_null_stats.csv
"""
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
dense, per_patient_delta = _m349.dense, _m349.per_patient_delta
pct_in_null = _p351.pct_in_null

N_NULL = 1000
REF349 = {"A": -2.688849298485154, "B": -2.3248568893396664}   # 349 的真集 delta


def log(*a):
    print("[352b]", *a, flush=True)


def dump(out, tag=""):
    json.dump(out, open(f"{RES}/352_ulm_bridge.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p351._jd)
    if tag:
        log("已寫出 JSON（%s）" % tag)


def main():
    out = {"step": 352, "arm": "ulm_bridge", "prereg": "results/352_PREREGISTRATION.md",
           "prereg_commit": "ad45edd", "n_null": N_NULL}

    nq = ["NULL%04d" % i for i in range(N_NULL)]
    # 五分位 net（349 原本那組）
    netq = pd.read_csv(f"{RES}/349_null_sets.csv")
    netq = netq[netq.source.isin(["REAL"] + nq)]
    w = netq[netq.source == "REAL"].weight.values.astype(float)
    real = list(netq[netq.source == "REAL"].target)
    # 近鄰 50 net（352 的計數層臂產生的那一份，權重逐位置沿用）
    n50 = pd.read_csv(f"{RES}/352_null_sets_n50.csv")
    rows = []
    for _, r in n50.iterrows():
        tg = r.targets.split(";")
        assert len(tg) == len(w), "近鄰集合大小不符"
        for t, ww in zip(tg, w):
            rows.append({"source": r.source, "target": t, "weight": ww})
    netn = pd.DataFrame(rows)
    assert list(netn[netn.source == "REAL"].target) == real, "近鄰 net 的真集與五分位 net 不同"
    out["nets"] = {"quintile": list(netq.shape), "n50": list(netn.shape),
                   "n_sources": {"quintile": int(netq.source.nunique()),
                                 "n50": int(netn.source.nunique())}}
    log("nets:", out["nets"])

    log("讀 mcl_with_residual.h5ad")
    A = ad.read_h5ad(f"{PROC}/mcl_with_residual.h5ad")
    lab = ad.read_h5ad(f"{PROC}/mcl_tumor_labeled.h5ad", backed="r")
    tum = (lab.obs.is_tumor.astype(str) == "True").reindex(A.obs_names).values.astype(bool)
    don = lab.obs.donor_id.reindex(A.obs_names).values.astype(str)
    Ao = ad.AnnData(X=dense(A.X), obs=pd.DataFrame(index=A.obs_names), var=A.var.copy())
    Ae = ad.AnnData(X=dense(A.layers["expected"]), obs=pd.DataFrame(index=A.obs_names),
                    var=A.var.copy())
    del A
    log("矩陣:", Ao.shape)

    res, keep = {}, []
    for name, net in (("quintile", netq), ("n50", netn)):
        log("跑 ULM（observed, %s）" % name)
        dc.mt.ulm(Ao, net=net, tmin=5, verbose=False)
        so = Ao.obsm["score_ulm"]
        log("跑 ULM（expected, %s）" % name)
        dc.mt.ulm(Ae, net=net, tmin=5, verbose=False)
        se = Ae.obsm["score_ulm"]
        c = so.columns.intersection(se.columns)
        parts = {"delta": so[c].values - se[c].values,
                 "observed": so[c].values, "expected": se[c].values}
        res[name] = {}
        for part, Dm in parts.items():
            d = per_patient_delta(Dm, don, tum)
            res[name][part] = {k: pd.Series(v, index=c) for k, v in d.items()}
        out.setdefault("n_sources_scored", {})[name] = int(len(c))
        for part in parts:
            for pk in ("A", "B"):
                s = res[name][part][pk]
                keep.append(pd.DataFrame({"net": name, "part": part, "patient": pk,
                                          "source": s.index, "value": s.values}))
    pd.concat(keep).to_csv(f"{RES}/352_ulm_null_stats.csv", index=False)

    def read(name, part, pk):
        s = res[name][part][pk]
        nulls = s.reindex([x for x in nq if x in s.index]).dropna().values
        rv = float(s["REAL"])
        return {"real": rv, "null_median": float(np.median(nulls)),
                "null_sd": float(nulls.std(ddof=1)), "null_min": float(nulls.min()),
                "n_null": int(len(nulls)), "percentile": pct_in_null(rv, nulls),
                "z": float((rv - nulls.mean()) / nulls.std(ddof=1))}

    # ---------- G1：五分位 ＋ delta 必須重現 349 ----------
    g1 = {}
    for pk in ("A", "B"):
        r = read("quintile", "delta", pk)
        g1[pk] = {"ours": r["real"], "ref349": REF349[pk],
                  "absdiff": abs(r["real"] - REF349[pk]), "percentile": r["percentile"]}
    g1["pass"] = bool(all(g1[p]["absdiff"] < 1e-9 for p in ("A", "B")))
    out["G1_reproduce_349"] = g1
    log("G1:", g1)
    if not g1["pass"]:
        out["verdict"] = "VOID_cannot_reproduce_349"
        dump(out, "VOID")
        raise SystemExit("重現不了 349 的真集 delta → 作廢")

    # ---------- 三臂讀數 ----------
    out["arms"] = {}
    for name in ("quintile", "n50"):
        for part in ("delta", "observed", "expected"):
            for pk in ("A", "B"):
                out["arms"]["%s|%s|%s" % (name, part, pk)] = read(name, part, pk)
    for k, v in out["arms"].items():
        log(k, {kk: round(vv, 4) if isinstance(vv, float) else vv for kk, vv in v.items()})

    # ---------- B1 判定：配對解析度 ----------
    b1 = {"question": "只把配對解析度換成近鄰 50，B 還在嗎？"}
    for pk in ("A", "B"):
        b1[pk] = {"quintile_percentile": out["arms"]["quintile|delta|%s" % pk]["percentile"],
                  "n50_percentile": out["arms"]["n50|delta|%s" % pk]["percentile"],
                  "quintile_z": out["arms"]["quintile|delta|%s" % pk]["z"],
                  "n50_z": out["arms"]["n50|delta|%s" % pk]["z"]}
    b1["B_survives_fine_match"] = bool(b1["B"]["n50_percentile"] < 1)
    b1["conclusion"] = ("配對解析度不是 B 塌掉的原因" if b1["B_survives_fine_match"]
                        else "**細配對下 B 也塌掉 → 349 的「兩位病人都 7.5 sd」必須降級**")
    out["B1_match_resolution"] = b1
    log("B1:", b1)

    # ---------- B2 判定：訊號在 observed 還是 expected ----------
    b2 = {"question": "349 的訊號主要來自 observed 項還是 expected 項？"}
    for pk in ("A", "B"):
        o_ = out["arms"]["quintile|observed|%s" % pk]
        e_ = out["arms"]["quintile|expected|%s" % pk]
        d_ = out["arms"]["quintile|delta|%s" % pk]
        b2[pk] = {"observed_real": o_["real"], "expected_real": e_["real"],
                  "delta_real": d_["real"],
                  "observed_z": o_["z"], "expected_z": e_["z"], "delta_z": d_["z"],
                  "observed_pct": o_["percentile"], "expected_pct": e_["percentile"],
                  "share_from_expected_term": (abs(e_["real"]) /
                                               (abs(o_["real"]) + abs(e_["real"]))
                                               if (abs(o_["real"]) + abs(e_["real"])) > 0
                                               else None)}
    b2["dominant"] = {pk: ("expected" if abs(b2[pk]["expected_real"]) >
                           abs(b2[pk]["observed_real"]) else "observed")
                      for pk in ("A", "B")}
    b2["conclusion"] = ("訊號主要在 expected 項 → 宣稱只能是「低於配對到的正常狀態所預測的水準」"
                        if "expected" in b2["dominant"].values()
                        else "訊號主要在 observed 項 → 圖譜扣除不是必要條件")
    out["B2_decomposition"] = b2
    log("B2:", b2)

    # ---------- B3 判定：拿掉圖譜扣除 ----------
    b3 = {"question": "ULM 尺度、但不做圖譜扣除（只用 observed），B 還在嗎？"}
    for pk in ("A", "B"):
        b3[pk] = {"quintile_percentile": out["arms"]["quintile|observed|%s" % pk]["percentile"],
                  "n50_percentile": out["arms"]["n50|observed|%s" % pk]["percentile"]}
    b3["B_survives_without_atlas"] = bool(b3["B"]["n50_percentile"] < 1
                                          and b3["B"]["quintile_percentile"] < 1)
    out["B3_no_atlas"] = b3
    log("B3:", b3)

    # ---------- V3 形狀 ----------
    v3 = {}
    for name in ("quintile", "n50"):
        for part in ("delta", "observed", "expected"):
            for pk in ("A", "B"):
                s = res[name][part][pk]
                nl = s.reindex([x for x in nq if x in s.index]).dropna().values
                sh = _gv.shape(nl)
                v3["%s|%s|%s" % (name, part, pk)] = {
                    k: sh[k] for k in ("n", "sd", "gap", "main_sd", "main_n", "ratio",
                                       "crit", "suspected_multimodal", "note") if k in sh}
    out["V3_null_shape"] = v3
    nmm = [k for k, v in v3.items() if v.get("suspected_multimodal")]
    out["V3_multimodal_arms"] = nmm
    log("V3 多峰的臂:", nmm)

    # ---------- 歸因 ----------
    att = {"349_quintile_delta": {pk: out["arms"]["quintile|delta|%s" % pk]["percentile"]
                                  for pk in ("A", "B")},
           "change_match_only": {pk: out["arms"]["n50|delta|%s" % pk]["percentile"]
                                 for pk in ("A", "B")},
           "change_atlas_only": {pk: out["arms"]["quintile|observed|%s" % pk]["percentile"]
                                 for pk in ("A", "B")},
           "change_both": {pk: out["arms"]["n50|observed|%s" % pk]["percentile"]
                           for pk in ("A", "B")},
           "count_level_351": {"A": {"quintile": 0.8, "n50": 0.0},
                               "B": {"quintile": 18.7, "n50": 6.2}},
           "note": "計數層那一列是 351 已申報的讀數，列在這裡供歸因對照"}
    out["attribution"] = att
    log("歸因:", json.dumps(att, ensure_ascii=False))

    out["verdict"] = ("MATCH_RESOLUTION_NOT_THE_CAUSE" if b1["B_survives_fine_match"]
                      else "B_COLLAPSES_UNDER_FINE_MATCH")
    out["selftest"] = {"G1_reproduce_349": g1["pass"]}
    dump(out, "final")
    log("DONE 判定:", out["verdict"])


if __name__ == "__main__":
    main()
