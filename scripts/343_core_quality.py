#!/usr/bin/env python
"""步驟 343：往核心塞一個 Asn，要付多少核心品質的代價。

規則來自 `results/343_PREREGISTRATION.md`（算任何數字之前提交，commit `7494b4b`）。
**零 GPU**：全部是序列層算術。

這一步**不是**去補步驟 342 的 B4（摺疊）。摺疊要的是溶液裡的螺旋含量
（圓二色／熱熔解），本專案沒有濕實驗。本步驟換的是另一個問得出來的問題：
設計把 Asn 放進 a 層買選擇性，而 a 層本來是疏水核心 —— 那筆帳用一把
**能通過實測已知答案**的尺記下來。

與步驟 341 的差別（重要，不是同一個錯）
--------------------------------------
341 用的 `Pace & Scholtz` 螺旋傾向表，是對「**暴露**在螺旋中段」的殘基量的，
而拉鍊核心 a／d 位是**埋藏**的 —— 341 的註冊把這一條列為已知錯配，所以那一步
只把 HP 對整個視窗取平均、不單獨用在核心位。本步驟改用
`Kyte & Doolittle` 疏水性標度，問的是**埋藏相容性**（疏水的殘基適合埋起來），
不是螺旋傾向，所以不重蹈同一個錯配。**但它也因此不能讀成螺旋含量。**

另外 341 的 HP 項被代數關係消掉（視窗平均 vs 6 個位置的和，不加權相加時
幾乎不可能改變排序）。本步驟的讀數只看核心層、不與耦合項相加，所以沒有那個問題。

一個代數事實（可行性探查，寫在註冊第 1 節）
------------------------------------------
342 的負對照 `CTRLNEG_scram` 是 **`D_1ASN` 的重排**（非 NAT 的重排）。
任何**只看組成**的尺對重排在代數上必然打平 —— 實測：螺旋傾向總和在 2000 次
重排上 sd = 0。所以「摺疊傾向」這一類尺對那個對照零檢定力，不是運氣問題。
本步驟的核心對比**看位置**，所以不打平（重排虛無 sd ≈ 1.19）。

用法：env/protdes/bin/python -I scripts/343_core_quality.py
"""
# preflight-env: env/protdes
import argparse
import importlib.util as _u
import json
import os
import random

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
CRYSTAL = f"{BASE}/data/structures/7x5e.pdb"
GEOM = f"{RES}/342_cofold_geometry.json"

# --- Kyte & Doolittle, J Mol Biol 157:105-132 (1982) ---
# 固定表，不擬合。正值 = 疏水。問的是「這個殘基適不適合埋在核心」。
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}
KD_SOURCE = "Kyte & Doolittle, J Mol Biol 157:105-132 (1982)"

NSHUF = 2000          # 註冊：重排虛無次數
BOOT = 10000          # 註冊：G1 的自助次數
SEED = 0
MIN_PAIRS = 500       # G3
AUC_FLOOR = 0.50      # G1：CI 下界要 > 這個數
V7_FRACTION = 0.10    # 註冊 V7：小於已知可偵測效應的這個比例 → 幅度不足

# 註冊「可行性探查」那一節逐字寫下的四格值。**當成實作自我核對**，不是盲的檢定。
PROBE_SEEN = {"D_1ASN": 5.0976, "NAT_NFE2L2": 4.3310,
              "D_4ASN": 3.1560, "CTRLNEG_scram": -0.8905}
PROBE_TOL = 5e-4

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
       "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
CRYSTAL_CHAINS = {"MAFG": ["A", "E"], "NFE2L2": ["B", "F"]}


def _load(name, path):
    sp = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = name
    sp.loader.exec_module(m)
    return m


M309 = _load("_m309", f"{BASE}/scripts/309_coupling_benchmark.py")
M307 = M309._m307
M306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")


def log(*a):
    print("[343]", *a, flush=True)


# ---------------------------------------------------------------- 讀數

def core_positions(apos, n):
    """核心 = a 層 ∪ (a+3)（即 d 層）。超出長度者捨去。"""
    s = set()
    for p in apos:
        for q in (p, p + 3):
            if 0 <= q < n:
                s.add(q)
    return s


def cq(seq, apos):
    """核心對比：核心位的平均疏水性 − 其餘位的平均疏水性。"""
    core = core_positions(apos, len(seq))
    ci = [KD[c] for i, c in enumerate(seq) if i in core and c in KD]
    oi = [KD[c] for i, c in enumerate(seq) if i not in core and c in KD]
    if not ci or not oi:
        return float("nan")
    return float(np.mean(ci) - np.mean(oi))


def kd_coverage(seq):
    return sum(1 for c in seq if c in KD) / len(seq) if seq else 0.0


def shuffle_null(seq, apos, n=NSHUF, seed=SEED):
    """同一條序列隨機重排 n 次的虛無。組成不變、位置變。"""
    rng = random.Random(seed)
    out = []
    l = list(seq)
    for _ in range(n):
        rng.shuffle(l)
        out.append(cq("".join(l), apos))
    return out


def pct_of(v, nulls):
    return 100.0 * sum(1 for x in nulls if x <= v) / len(nulls)


# ---------------------------------------------------------------- 晶體（G4）

def crystal_seqs():
    """7x5e.pdb 每條鏈的觀測序列（依殘基編號順序）。"""
    seen, out = {}, {}
    with open(CRYSTAL, encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("ATOM") or ln[12:16].strip() != "CA":
                continue
            res = ln[17:20].strip()
            if res not in AA3:
                continue
            ch, num = ln[21], int(ln[22:26])
            seen.setdefault(ch, {})[num] = AA3[res]
    for ch, d in seen.items():
        out[ch] = "".join(d[k] for k in sorted(d))
    return out


MIN_OVERLAP = 30         # 晶體端點截斷時，至少要對到這麼多殘基才算找到


def best_window(chain_seq, ref, min_overlap=MIN_OVERLAP):
    """把 `ref` 無缺口地滑過鏈的觀測序列，取重疊區同一性最高的那個對位。

    **第一版要求重疊剛好 40，結果挑錯視窗。** 7X5E 的 NRF2 鏈含這段拉鍊，
    但 C 端被截掉 2 個殘基（結尾 `KKQLS`，少了 `TL`），所以沒有任何長度 40 的
    視窗對得上；當時最佳的 40-mer 是位移了 6 個殘基的那一個，同一性只有 0.200，
    而 G4 卻判它「過」—— **對照用錯視窗而通過**。現在容許較短的重疊，
    並把實際對到的長度一起回報。
    """
    best = {"seq": None, "offset": -1, "identity": -1.0, "overlap": 0}
    for i in range(-len(ref) + min_overlap, len(chain_seq) - min_overlap + 1):
        lo, hi = max(0, i), min(len(chain_seq), i + len(ref))
        ov = hi - lo
        if ov < min_overlap:
            continue
        sub = chain_seq[lo:hi]
        rsub = ref[lo - i:lo - i + ov]
        idn = sum(1 for a, b in zip(sub, rsub) if a == b) / ov
        if (idn, ov) > (best["identity"], best["overlap"]):
            best = {"seq": sub, "offset": lo, "identity": idn, "overlap": ov,
                    "ref_offset": lo - i}
    return best


# ---------------------------------------------------------------- 主流程

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outstem", default=f"{RES}/343_core_quality")
    a_ = ap.parse_args()

    out = {"prereg": "results/343_PREREGISTRATION.md",
           "prereg_commit": "7494b4b",
           "zero_gpu": True,
           "kd_source": KD_SOURCE,
           "readout": "CQ(s) = mean(KD at a∪d) − mean(KD elsewhere)",
           "not_what_it_measures": ["螺旋含量（342 的 B4）", "ΔG", "Kd", "親和力", "選擇性"],
           "differs_from_341": ("341 的 Pace–Scholtz 表是對暴露殘基量的，故不用在核心位；"
                                "本步驟的 KD 問埋藏相容性，不是螺旋傾向"),
           "seeds": {"shuffle": SEED, "bootstrap": SEED}}

    geom = json.load(open(GEOM, encoding="utf-8"))
    seqs = geom["binder_sequences"]
    apos = geom["scaffold_a_positions_0based"]
    out["a_positions_0based"] = apos
    out["core_positions_0based"] = sorted(core_positions(apos, 40))

    # 註冊已交代：scram 是 D_1ASN 的重排，不是 NAT 的
    out["scram_is_shuffle_of"] = [k for k in seqs
                                  if k != "CTRLNEG_scram"
                                  and sorted(seqs[k]) == sorted(seqs["CTRLNEG_scram"])]

    # ---- 四個設計格（描述性，註冊前已看過）
    cells = {}
    for k, s in seqs.items():
        nulls = shuffle_null(s, apos)
        sh = M306.shape(sorted(nulls))
        cells[k] = {
            "seq": s, "len": len(s), "cq": cq(s, apos),
            "n_asn_total": s.count("N"),
            "n_asn_in_core": sum(1 for i in core_positions(apos, len(s)) if s[i] == "N"),
            "a_layer_residues": "".join(s[i] for i in apos if i < len(s)),
            "kd_coverage": kd_coverage(s),
            "null": {"n": len(nulls), "mean": float(np.mean(nulls)),
                     "sd": float(np.std(nulls, ddof=1)),
                     "p5": float(np.percentile(nulls, 5)),
                     "p95": float(np.percentile(nulls, 95))},
            "percentile_in_own_null": pct_of(cq(s, apos), nulls),
            "null_shape": {"verdict": sh["shape_verdict"], "why": sh["shape_verdict_why"],
                           "max_gap": float(sh["max_gap"]), "main_sd": float(sh["main_sd"])},
        }
    out["design_cells"] = cells
    out["design_cells_are_descriptive_not_a_test"] = (
        "註冊第 1 節已交代：這四格的 CQ 在寫註冊之前的可行性探查裡就看過了")

    # 實作自我核對：要重現探查看到的數字
    cross = {}
    for k, want in PROBE_SEEN.items():
        got = round(cells[k]["cq"], 4)
        cross[k] = {"probe_seen": want, "recomputed": got,
                    "abs_diff": abs(got - want), "match": abs(got - want) <= PROBE_TOL}
    out["probe_value_crosscheck"] = cross
    if not all(v["match"] for v in cross.values()):
        out["verdict"] = "VOID_implementation_does_not_reproduce_probe"
        json.dump(out, open(f"{a_.outstem}.json", "w", encoding="utf-8"),
                  indent=2, ensure_ascii=False)
        log("**實作重現不了探查的數字** → 作廢")
        return 2

    # ---- G2 負對照
    neg = cells["CTRLNEG_scram"]
    out["G2_negative_control"] = {
        "cq": neg["cq"], "own_null_p5": neg["null"]["p5"],
        "rule": "CQ(scram) < 自身重排虛無的第 5 百分位",
        "pass": bool(neg["cq"] < neg["null"]["p5"]),
        "note": "部分已看過（註冊第 1 節）"}

    # ---- G4 晶體正對照（盲）
    cs = crystal_seqs()
    g4 = {"chains": {}, "rule": "CQ 高於自身重排虛無的第 95 百分位，且視窗對 UniProt 視窗的同一性 ≥ 0.95（否則這一臂不算對照）"}
    ok4 = True
    for gene, chains in CRYSTAL_CHAINS.items():
        ref, why = M307.zipper_window(gene)
        if ref is None:
            ok4 = False
            g4["chains"][gene] = {"error": why}
            continue
        for ch in chains:
            if ch not in cs:
                ok4 = False
                g4["chains"]["%s_%s" % (gene, ch)] = {"error": "鏈 %s 不在晶體裡" % ch}
                continue
            b = best_window(cs[ch], ref)
            win = b["seq"]
            # 對照要能用，先得證明它對到的是同一段分子。同一性低就不是「不過」，
            # 是**這一臂不算對照** —— 不可以當成通過，也不可以當成失敗。
            usable = bool(b["identity"] >= 0.95)
            nulls = shuffle_null(win, apos)
            v = cq(win, apos)
            p = pct_of(v, nulls)
            good = bool(usable and v > np.percentile(nulls, 95))
            ok4 = ok4 and good
            g4["chains"]["%s_%s" % (gene, ch)] = {
                "window": win, "offset_in_observed": b["offset"],
                "overlap_len": b["overlap"],
                "identity_to_uniprot_window": round(b["identity"], 4),
                "window_usable_as_control": usable,
                "cq": v, "null_p95": float(np.percentile(nulls, 95)),
                "percentile": p, "pass": good}
    g4["pass"] = ok4
    out["G4_crystal_positive_control"] = g4

    # ---- G1 實測已知答案（盲）
    truth = M307.load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win, drop = {}, {}
    for g in names:
        w, why = M307.zipper_window(g)
        (win if w else drop)[g] = w if w else why
    rows, cov_min = [], 1.0
    for r in truth:
        if r["p1"] not in win or r["p2"] not in win:
            continue
        s1, s2 = win[r["p1"]], win[r["p2"]]
        c1, c2 = kd_coverage(s1), kd_coverage(s2)
        cov_min = min(cov_min, c1, c2)
        rows.append({"p1": r["p1"], "p2": r["p2"], "kd": r["kd"],
                     "binder": int(r["kd"] < M307.KD_CUT),
                     "cq1": cq(s1, apos), "cq2": cq(s2, apos),
                     "cq_pair": cq(s1, apos) + cq(s2, apos)})
    y = np.array([r["binder"] for r in rows])
    s = np.array([r["cq_pair"] for r in rows], float)
    auc_fast = M307.auc(y, s)
    lo, hi, nb = M307.auc_ci(y, s, b=BOOT, seed=SEED)
    out["G3_coverage"] = {"n_pairs_truth": len(truth), "n_scorable": len(rows),
                          "n_binders": int(y.sum()), "n_nonbinders": int((1 - y).sum()),
                          "min_kd_coverage": cov_min, "proteins_dropped": len(drop),
                          "min_required_pairs": MIN_PAIRS,
                          "pass": bool(len(rows) >= MIN_PAIRS and cov_min == 1.0)}
    out["G1_measured_known_answer"] = {
        "statistic": "CQ_pair = CQ(chain1) + CQ(chain2)",
        "auc": auc_fast, "ci95": [lo, hi], "boot_used": nb,
        "rule": "CI 下界 > %.2f" % AUC_FLOOR,
        "pass": bool(lo > AUC_FLOOR),
        "kd_cut_nM": M307.KD_CUT}

    gates = {"G1": out["G1_measured_known_answer"]["pass"],
             "G2": out["G2_negative_control"]["pass"],
             "G3": out["G3_coverage"]["pass"],
             "G4": out["G4_crystal_positive_control"]["pass"]}
    out["gates"] = gates
    if not gates["G1"]:
        out["verdict"] = "VOID_ruler_fails_measured_known_answer"
    elif not all(gates.values()):
        out["verdict"] = "VOID_" + "_".join(k for k, v in gates.items() if not v)
    else:
        out["verdict"] = "gates_pass"

    # ---- V7 尺度與「每個核心 Asn 的代價」
    nat, d1, d4 = cells["NAT_NFE2L2"], cells["D_1ASN"], cells["D_4ASN"]
    known_effect = nat["cq"] - neg["cq"]
    d_asn = d4["n_asn_in_core"] - d1["n_asn_in_core"]
    per_asn = (d1["cq"] - d4["cq"]) / d_asn if d_asn else float("nan")
    out["V7_scale"] = {
        "known_detectable_effect": known_effect,
        "what_it_is": "CQ(NAT) − CQ(scram)：核心被打散時這把尺掉多少",
        "per_core_asn_cost": per_asn,
        "n_core_asn_difference": d_asn,
        "ratio": abs(per_asn) / known_effect if known_effect else float("nan"),
        "min_fraction": V7_FRACTION,
        "magnitude_sufficient": bool(abs(per_asn) > V7_FRACTION * known_effect)}

    # ---- P1–P4
    m0_known = 0.8074340527577938
    sp = None
    try:
        import scipy.stats as st
        fr = {g: M309.best_frame(w)[0] for g, w in win.items()}
        m0 = [M309.score_pair(win[r["p1"]], fr[r["p1"]],
                              win[r["p2"]], fr[r["p2"]], with_ge=False)[0]
              for r in rows]
        if np.isfinite(m0).all():
            sp = float(st.spearmanr(m0, s).statistic)
    except Exception as e:
        out["P4_note"] = "取不到 M0 分數做相關：%s: %s" % (type(e).__name__, e)
    out["predictions"] = {
        "P1": {"said": "G1 過且 AUC 落在 0.55–0.75（低於 341 的 M0 0.8074）",
               "observed_auc": auc_fast,
               "correct": bool(gates["G1"] and 0.55 <= auc_fast <= 0.75)},
        "P2": {"said": "G4 過", "correct": bool(gates["G4"])},
        "P3": {"said": "每個核心 Asn 的代價 > %.3f（非盲）" % (V7_FRACTION * known_effect),
               "observed": per_asn,
               "correct": bool(abs(per_asn) > V7_FRACTION * known_effect)},
        "P4": {"said": "CQ_pair 與 341 的 M0 的 Spearman < 0.5",
               "observed": sp,
               "correct": (None if sp is None else bool(sp < 0.5))}}

    import csv as _csv
    with open(f"{a_.outstem}.csv", "w", encoding="utf-8", newline="") as fh:
        w = _csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    json.dump(out, open(f"{a_.outstem}.json", "w", encoding="utf-8"),
              indent=2, ensure_ascii=False, sort_keys=True)

    log("四格 CQ：" + "、".join("%s %.4f（核心 Asn %d）"
        % (k, cells[k]["cq"], cells[k]["n_asn_in_core"])
        for k in ["NAT_NFE2L2", "D_1ASN", "D_4ASN", "CTRLNEG_scram"]))
    log("亂序對照是 %s 的重排" % (out["scram_is_shuffle_of"] or "（都不是）"))
    log("G1 實測 AUC %.4f（CI %.4f–%.4f，n=%d 對）→ %s"
        % (auc_fast, lo, hi, len(rows), "過" if gates["G1"] else "**不過**"))
    log("G2 %s｜G3 %s｜G4 %s"
        % tuple("過" if gates[k] else "**不過**" for k in ("G2", "G3", "G4")))
    log("每個核心 Asn 的代價 %.4f（已知可偵測效應 %.4f 的 %.1f%%）→ %s"
        % (per_asn, known_effect, 100 * abs(per_asn) / known_effect,
           "幅度足夠" if out["V7_scale"]["magnitude_sufficient"] else "幅度不足"))
    log("判定：%s" % out["verdict"])
    log("寫出 %s.json / .csv" % os.path.relpath(a_.outstem, BASE))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
