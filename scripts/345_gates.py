#!/usr/bin/env python
"""步驟 345 的閘門與判定規則（純函式，給 345_paper_method.py、345_rewiring_arms.py、345_gatetest.py 共用）。

規則全部照 results/345_PREREGISTRATION.md 寫死；這裡只是把它們變成可測的函式。
"""

G1_TARGET = {"gained": 2572, "lost": 3845}
G1_TOL = 0.02
G2_MIN_SPEARMAN = 0.90
G3_MIN_SPEARMAN = 0.999
G3_MAX_SLC7A11_DIFF = 0.001
G4_MAX_MISASSIGN = 0.25
G6_S_MARGIN = 0.2
G6_EXCESS_FRAC = 0.5
V7_NOISE_FRAC = 0.25
FAMILY_KEEP_FRAC = 0.5
ALPHA = 0.05
RESID_STABLE = 0.8
RESID_PARTIAL = 0.5
WINDOW_MAX_EXPECTED = 0.01
WINDOW_MIN_RATIO = 20.0

NAIVE_SIDE_COARSE = {"Naive", "NBC activation", "GC-committed"}


def g1(gained, lost):
    ok = all(abs(v - G1_TARGET[k]) <= G1_TOL * G1_TARGET[k]
             for k, v in (("gained", gained), ("lost", lost)))
    return {"pass": bool(ok), "gained": int(gained), "lost": int(lost),
            "target": G1_TARGET, "tol_frac": G1_TOL}


def g2(spearman):
    return {"pass": bool(spearman >= G2_MIN_SPEARMAN), "spearman": float(spearman),
            "min": G2_MIN_SPEARMAN}


def g3(spearman, slc_diff):
    ok = spearman >= G3_MIN_SPEARMAN and abs(slc_diff) <= G3_MAX_SLC7A11_DIFF
    return {"pass": bool(ok), "spearman": float(spearman), "slc7a11_expected_diff": float(slc_diff)}


def g4(naive_to_memory, memory_to_naive):
    ok = naive_to_memory <= G4_MAX_MISASSIGN and memory_to_naive <= G4_MAX_MISASSIGN
    return {"pass": bool(ok), "naive_to_memory": float(naive_to_memory),
            "memory_to_naive": float(memory_to_naive), "max": G4_MAX_MISASSIGN}


def g5(frac_cells_naive_side_top):
    return {"pass": bool(frac_cells_naive_side_top > 0.5),
            "frac_M102_tumour_cells_in_naive_side_clusters": float(frac_cells_naive_side_top)}


def g6(S_D, S_A9s1, excess_D, excess_A9):
    by_s = S_D <= S_A9s1 - G6_S_MARGIN
    by_e = abs(excess_D - excess_A9) >= G6_EXCESS_FRAC * abs(excess_A9)
    return {"pass": bool(by_s or by_e), "by_S": bool(by_s), "by_excess": bool(by_e),
            "S_D": float(S_D), "S_A9s1": float(S_A9s1),
            "excess_D": float(excess_D), "excess_A9": float(excess_A9)}


def v7(excess_A9s1, excess_A9):
    noise = abs(excess_A9s1 - excess_A9)
    return {"pass": bool(noise < V7_NOISE_FRAC * abs(excess_A9)), "noise": float(noise),
            "limit": float(V7_NOISE_FRAC * abs(excess_A9))}


def family_verdict(excess_X, p_X, excess_A9, powered):
    if excess_X <= 0 or p_X >= ALPHA:
        return "消失"
    if excess_X >= FAMILY_KEEP_FRAC * excess_A9:
        v = "維持"
    else:
        v = "減弱"
    return v if powered else "無檢定力"


def resid_verdict(rho):
    if rho >= RESID_STABLE:
        return "穩"
    if rho >= RESID_PARTIAL:
        return "部分改變"
    return "大幅改變"


def window_verdict(expected, ratio):
    return "維持" if (expected <= WINDOW_MAX_EXPECTED and ratio >= WINDOW_MIN_RATIO) else "不維持"


def placement_verdict(frac_naive_side, frac_memory):
    if frac_naive_side > 0.5:
        return "原文方法把腫瘤放在 naive 側"
    if frac_memory > 0.5:
        return "原文方法也放在記憶"
    return "分散"
