#!/usr/bin/env python
"""步驟 309：與模型無關的耦合能計分器，在同一組實測真值上有多少區辨力。

規則來自 `results/309_PREREGISTRATION.md`（算分數之前提交，commit ea7cfa7）。
真值與步驟 307 完全相同（`Reinke et al., Science 2013`，CC-BY，
出處見 `results/307_pairs_SOURCE.md`）。耦合能取自 `Vinson 2006 BBA` Table 1
（開放取用、逐格核對）。**零 GPU、零新運算。**

**不設分數門檻**（尺規驗證 V1：加總不完整，不能當絕對自由能），統計量是 AUC。

用法：env/protdes/bin/python -I scripts/309_coupling_benchmark.py
"""
# preflight-env: env/protdes
import argparse
import csv
import importlib.util as _u
import json
import os
import sys

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
AUX = f"{BASE}/data/aux/uniprot"
KD_CUT = 5000.0
BOOT = 10000
MIN_REGISTER_AGREE = 0.60
MIN_SCORABLE_PAIRS = 400
MIN_PER_CLASS = 80
D_FAVOURED = set("LIVMF")        # 定框用：白胺酸拉鍊的 d 位偏好
CAND = set("IVLNK")              # Vinson 表格涵蓋的殘基

_sp = _u.spec_from_file_location("_m307", f"{BASE}/scripts/307_measured_benchmark.py")
_m307 = _u.module_from_spec(_sp)
_sp.loader.exec_module(_m307)

AA = _u.spec_from_file_location("_m300", f"{BASE}/scripts/300_coupling_design.py")
_m300 = _u.module_from_spec(AA)
_m300.__dict__["__name__"] = "_m300"
AA.loader.exec_module(_m300)


def log(*a):
    print("[309]", *a, flush=True)


def ddg(x, y):
    """a–a′ 耦合能（兩方向平均）。查不到回 None。"""
    v = []
    if x in _m300.AA and y in _m300.AA[x]:
        v.append(_m300.AA[x][y])
    if y in _m300.AA and x in _m300.AA[y]:
        v.append(_m300.AA[y][x])
    return float(np.mean(v)) if v else None


def ge(x, y):
    v = []
    if x in _m300.GE and y in _m300.GE[x]:
        v.append(_m300.GE[x][y])
    if y in _m300.GE and x in _m300.GE[y]:
        v.append(_m300.GE[y][x])
    return float(np.mean(v)) if v else None


def best_frame(seq):
    """7 框法：以 d 位上 {L,I,V,M,F} 的個數計分，取最高；同分取框號最小。"""
    best, bf = -1, 0
    for f in range(7):
        d = [i for i in range(len(seq)) if (i - f) % 7 == 3]
        n = sum(1 for i in d if seq[i] in D_FAVOURED)
        if n > best:
            best, bf = n, f
    return bf, best


def positions(seq, frame, letter):
    k = {"a": 0, "d": 3, "e": 4, "g": 6}[letter]
    return [i for i in range(len(seq)) if (i - frame) % 7 == k]


def register_agreement(gene, win_seq, win_src, frame):
    """G1：預測的 d 位與 UniProt 標註的 leucine-zipper 區內 Leu 是否同框。

    **這個操作化定義是在實作時補上的**（預先註冊只寫「與 UniProt 標註比對」），
    補在算任何分數之前：取標註區間內的 Leu，看多少比例落在預測的 d 位；
    ≥ 50% 視為該蛋白同框。
    """
    p = f"{AUX}/{gene}.json"
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    seq = d.get("sequence", {}).get("value", "")
    lz = [f for f in d.get("features", [])
          if f.get("type") == "Region"
          and "leucine-zipper" in (f.get("description") or "").lower()]
    if not lz:
        return None
    try:
        acc, span = win_src.split(":")
        a0, b0 = [int(x) for x in span.split("-")]
    except ValueError:
        return None
    dpos = set(positions(win_seq, frame, "d"))
    tot = hit = 0
    for f in lz:
        s = f["location"]["start"]["value"]
        e = f["location"]["end"]["value"]
        for g1 in range(max(s, a0), min(e, b0) + 1):
            if g1 - 1 < len(seq) and seq[g1 - 1] == "L":
                tot += 1
                if (g1 - a0) in dpos:
                    hit += 1
    if tot == 0:
        return None
    return hit / tot


def score_pair(s1, f1, s2, f2, with_ge=False):
    """a–a′（必要）＋ g↔e′（可選）的耦合能加總。回傳 (分數, 可計分 a 對數)。"""
    a1, a2 = positions(s1, f1, "a"), positions(s2, f2, "a")
    n = min(len(a1), len(a2))
    tot, k = 0.0, 0
    for i in range(n):
        v = ddg(s1[a1[i]], s2[a2[i]])
        if v is not None:
            tot += v
            k += 1
    if with_ge:
        g1, e2 = positions(s1, f1, "g"), positions(s2, f2, "e")
        for i in range(min(len(g1), len(e2))):
            v = ge(s1[g1[i]], s2[e2[i]])
            if v is not None:
                tot += v
        g2, e1 = positions(s2, f2, "g"), positions(s1, f1, "e")
        for i in range(min(len(g2), len(e1))):
            v = ge(s2[g2[i]], s1[e1[i]])
            if v is not None:
                tot += v
    return tot, k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outstem", default=f"{RES}/309_coupling_benchmark")
    a = ap.parse_args()

    truth = _m307.load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win = {}
    for g in names:
        w, why = _m307.zipper_window(g)
        if w:
            win[g] = (w, why)
    log("可取到 zipper 視窗的蛋白 %d 個" % len(win))

    frames, agree = {}, {}
    for g, (w, src) in win.items():
        f, nd = best_frame(w)
        frames[g] = f
        ag = register_agreement(g, w, src, f)
        if ag is not None:
            agree[g] = ag
    n_ag = sum(1 for v in agree.values() if v >= 0.5)
    rate = n_ag / len(agree) if agree else float("nan")
    out = {"prereg": "results/309_PREREGISTRATION.md",
           "truth_source": "Reinke 2013 via Potapov 2015 S2 Data (CC-BY)",
           "energy_source": "Vinson, Acharya & Taparowsky, BBA 1759:4-12 (2006) Table 1",
           "zero_gpu": True, "no_score_threshold": True,
           "G1_register": {"n_with_annotation": len(agree), "n_agree": n_ag,
                           "agreement_rate": rate,
                           "min_required": MIN_REGISTER_AGREE,
                           "per_protein": agree,
                           "operationalisation_added_at_implementation": True,
                           "pass": bool(np.isfinite(rate)
                                        and rate >= MIN_REGISTER_AGREE)}}
    log("G1 定框一致率 %.0f%%（%d/%d 個有標註的蛋白）→ %s"
        % (100 * rate, n_ag, len(agree),
           "過" if out["G1_register"]["pass"] else "**不過**"))

    def write(rc):
        json.dump(out, open(f"{a.outstem}.json", "w"), indent=2, ensure_ascii=False)
        return rc

    if not out["G1_register"]["pass"]:
        out["verdict"] = {"call": "VOID_register_unreliable",
                          "reason": "定框與 UniProt 標註不一致，分數無意義"}
        log("*** 判定：VOID_register_unreliable ***")
        return write(1)

    rows = []
    for r in truth:
        p1, p2 = r["p1"], r["p2"]
        if p1 not in win or p2 not in win:
            continue
        s1, s2 = win[p1][0], win[p2][0]
        f1, f2 = frames[p1], frames[p2]
        sc, k = score_pair(s1, f1, s2, f2, with_ge=False)
        sc2, _ = score_pair(s1, f1, s2, f2, with_ge=True)
        rows.append({"p1": p1, "p2": p2, "name": "%s__%s" % (p1, p2),
                     "kd": r["kd"], "binder": int(r["kd"] < KD_CUT),
                     "score_aa": sc, "score_aa_ge": sc2, "n_scorable_a": k})
    df = pd.DataFrame(rows)
    df.to_csv(f"{RES}/309_coupling_scores.csv", index=False)
    sc = df[df.n_scorable_a > 0]
    out["G2_coverage"] = {"n_pairs": int(len(df)), "n_scorable": int(len(sc)),
                          "n_binders": int(sc.binder.sum()),
                          "n_nonbinders": int((1 - sc.binder).sum()),
                          "median_scorable_a_pairs": float(sc.n_scorable_a.median()),
                          "pass": bool(len(sc) >= MIN_SCORABLE_PAIRS
                                       and sc.binder.sum() >= MIN_PER_CLASS
                                       and (1 - sc.binder).sum() >= MIN_PER_CLASS)}
    log("G2 覆蓋：可計分 %d/%d 對（會結合 %d、不結合 %d），每對可計分 a 位中位 %.0f → %s"
        % (len(sc), len(df), sc.binder.sum(), (1 - sc.binder).sum(),
           sc.n_scorable_a.median(), "過" if out["G2_coverage"]["pass"] else "**不過**"))
    if not out["G2_coverage"]["pass"]:
        out["verdict"] = {"call": "VOID_insufficient_coverage"}
        log("*** 判定：VOID_insufficient_coverage ***")
        return write(1)

    # G3：AUC（分數越負越可能結合 → 用 −分數排序）
    res = {}
    for col in ("score_aa", "score_aa_ge"):
        y, s = sc.binder.values, -sc[col].values
        au = _m307.auc(y, s)
        lo, hi, nb = _m307.auc_ci(y, s, b=BOOT, seed=0)
        res[col] = {"auc": au, "ci95": [lo, hi], "boot_used": nb,
                    "discriminates": bool(np.isfinite(lo) and lo > 0.5),
                    "mean_score_binders": float(sc[sc.binder == 1][col].mean()),
                    "mean_score_nonbinders": float(sc[sc.binder == 0][col].mean())}
        log("G3 %s：AUC = %.3f，95%% 區間 [%.3f, %.3f]（n=%d）→ %s"
            % (col, au, lo, hi, len(sc),
               "**有區辨力**" if res[col]["discriminates"] else "沒有證據"))
        log("    會結合者平均分 %.2f vs 不結合者 %.2f（越負 = 越穩定）"
            % (res[col]["mean_score_binders"], res[col]["mean_score_nonbinders"]))
    out["G3_discrimination"] = res

    # G4：與步驟 307 同一組 40 對的對照
    p40 = f"{RES}/307_pairs.csv"
    if os.path.exists(p40):
        want = set(pd.read_csv(p40)["name"])
        sub = sc[sc.name.isin(want)]
        if len(sub) >= 10:
            y, s = sub.binder.values, -sub.score_aa.values
            au = _m307.auc(y, s)
            lo, hi, _ = _m307.auc_ci(y, s, b=BOOT, seed=0)
            out["G4_same_40_pairs"] = {"n": int(len(sub)), "auc": au,
                                       "ci95": [lo, hi],
                                       "note": "與步驟 307 的結構模型可直接並列"}
            log("G4 在步驟 307 用的同一組 %d 對上：AUC = %.3f [%.3f, %.3f]"
                % (len(sub), au, lo, hi))
        else:
            out["G4_same_40_pairs"] = {"n": int(len(sub)),
                                       "note": "重疊不足，無法並列"}

    best = res["score_aa"]
    out["verdict"] = ({"call": "coupling_energy_discriminates",
                       "auc": best["auc"], "ci95": best["ci95"],
                       "caveat": ("這是「會不會結合」的區辨力，不等於可以排序"
                                  "0.01–0.2 量級的候選；加總不完整，不可當絕對親和力")}
                      if best["discriminates"] else
                      {"call": "no_discrimination",
                       "auc": best["auc"], "ci95": best["ci95"],
                       "note": "也可能是定框或覆蓋限制，G1／G2 已先排除明顯的那兩種"})
    log("\n*** 判定：%s ***" % out["verdict"]["call"])
    return write(0)


if __name__ == "__main__":
    sys.exit(main())
