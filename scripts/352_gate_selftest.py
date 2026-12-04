#!/usr/bin/env python
"""步驟 352 的關卡自測：用**合成資料**確認每一個關卡真的會判否。

這是 277_preflight 手動第四條（「這個守門有可能失敗嗎？」）的實作，
也是 352 預先註冊承諾要附的那一支。測的是 352／351 裡真正在用的那幾個函式。

用法：env/tonsilmcl/bin/python -I scripts/352_gate_selftest.py
輸出：results/352_gate_selftest.json
"""
import json
import os
import sys

import numpy as np

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = f"{B}/results"
sys.path.insert(0, f"{B}/scripts")
from importlib import import_module
_p = import_module("351_pseudobulk_glm")
_q = import_module("352_power_and_calibration")

CASES = []


def case(name, guards):
    def deco(fn):
        CASES.append({"name": name, "guards": guards, "fn": fn})
        return fn
    return deco


# ---------------------------------------------------------------- 1. 舊校準關卡
@case("舊的 leave-one-out 校準對任何輸入都回 0.1（恆等式，不可能失敗）",
      "351 修訂 2／349 的 G2")
def c1():
    def loo(v):
        v = np.asarray(v, float)
        return float(np.mean([((p := 100.0 * (np.delete(v, i) < v[i]).mean()) < 5)
                              or (p > 95) for i in range(len(v))]))
    rng = np.random.default_rng(0)
    vals = [loo(rng.normal(size=1000)), loo(rng.exponential(size=1000)),
            loo(np.arange(1000.0)),
            loo(np.r_[rng.normal(-10, .1, 500), rng.normal(10, .1, 500)])]
    # 四種天差地遠的輸入全部回同一個數 → 這個量不帶任何資訊
    return all(abs(v - 0.1) < 1e-12 for v in vals), {"values": vals}


# ---------------------------------------------------------------- 2. 新校準關卡
@case("新的假對比校準：均勻輸入過，失準輸入判否", "352 的 G2'")
def c2():
    rng = np.random.default_rng(1)
    uni = rng.uniform(0, 100, 300)
    ok_u, f_u = _q.calibration_pass(uni)
    bad = np.r_[rng.uniform(0, 5, 90), rng.uniform(5, 100, 210)]      # 30% 落在 <5
    ok_b, f_b = _q.calibration_pass(bad)
    deg = np.full(300, 50.0)                                          # 全部在中間
    ok_d, f_d = _q.calibration_pass(deg)
    return (ok_u and not ok_b and not ok_d), {
        "uniform": [ok_u, f_u], "miscalibrated_30pct": [ok_b, f_b],
        "degenerate_all_50": [ok_d, f_d]}


# ---------------------------------------------------------------- 3. 檢定力
@case("偵測率：零位移 → 幾乎 0；強位移 → 1；而且隨位移單調", "352 的檢定力量法")
def c3():
    rng = np.random.default_rng(2)
    base = rng.normal(0, 0.19, 1000)
    r0, _ = _q.detect_rate(base, np.zeros(1000), 1.0)
    rs, _ = _q.detect_rate(base, np.full(1000, -5.0), 1.0)
    seq = [_q.detect_rate(base, np.full(1000, -x), 1.0)[0]
           for x in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)]
    mono = all(seq[i] <= seq[i + 1] + 1e-12 for i in range(len(seq) - 1))
    return (r0 < 0.02 and rs > 0.99 and mono), {"zero_shift": r0, "strong_shift": rs,
                                                "curve": seq, "monotone": mono}


@case("單一集合當探針量不出檢定力：起點在高百分位時，足夠的位移也判不到",
      "351 的 G3 為什麼作廢")
def c4():
    rng = np.random.default_rng(3)
    base = rng.normal(0, 0.19, 1000)
    i_hi = int(np.argsort(base)[-11])          # 約第 99 百分位
    i_md = int(np.argsort(base)[500])
    sh = -0.40                                  # 約 2.1 個 sd，和 351 的植入同量級
    p_hi = 100.0 * float((np.delete(base, i_hi) < base[i_hi] + sh).mean())
    p_md = 100.0 * float((np.delete(base, i_md) < base[i_md] + sh).mean())
    # 同一個位移，起點不同就給完全不同的結論 → 單一探針不可用
    return (p_hi > 10 and p_md < 10), {"start_high_percentile_result": p_hi,
                                       "start_median_result": p_md, "shift": sh}


# ---------------------------------------------------------------- 4. 不變性定理
@case("尺寸因子不變性：各集合 mean(w) 相同時百分位精確不變", "352 的 R3 定理")
def c5():
    rng = np.random.default_rng(4)
    ng = 2000
    cT = rng.poisson(50, ng).astype(float) + 1
    cN = rng.poisson(50, ng).astype(float) + 1
    w = np.r_[np.ones(38), -np.ones(5)]
    idx = np.vstack([rng.choice(ng, 43, replace=False) for _ in range(201)])
    p1 = _p.pct_in_null(*(lambda e: (e[0], e[1:]))(
        _p.stat_E1(_p.lfc_vec(cT, cN, cT.sum(), cN.sum()), idx, w)))
    p2 = _p.pct_in_null(*(lambda e: (e[0], e[1:]))(
        _p.stat_E1(_p.lfc_vec(cT, cN, 1.0, 7.3), idx, w)))
    return (p1 == p2), {"percentile_with_library": p1, "percentile_with_other_factors": p2}


@case("不變性的前提是必要的：各集合 mean(w) 不同時，百分位會變",
      "352 的 R3 定理的前提")
def c6():
    rng = np.random.default_rng(5)
    ng = 2000
    cT = rng.poisson(50, ng).astype(float) + 1
    cN = rng.poisson(50, ng).astype(float) + 1
    idx = np.vstack([rng.choice(ng, 43, replace=False) for _ in range(201)])
    lf1 = _p.lfc_vec(cT, cN, cT.sum(), cN.sum())
    lf2 = _p.lfc_vec(cT, cN, 1.0, 7.3)
    # 讓每個集合自己的權重平均不同（真集全正、虛無一半正一半負）
    W = np.ones((201, 43))
    W[1:, :21] = -1.0
    s1 = (lf1[idx] * W).mean(axis=1)
    s2 = (lf2[idx] * W).mean(axis=1)
    p1 = _p.pct_in_null(s1[0], s1[1:])
    p2 = _p.pct_in_null(s2[0], s2[1:])
    return (p1 != p2), {"percentile_A": p1, "percentile_B": p2,
                        "note": "不相等才算通過：證明前提不是裝飾"}


# ---------------------------------------------------------------- 5. 偽計數
@case("κ 加在計數上 → 不變性精確；p 加在已除文庫的值上 → 不變性破掉",
      "351 修訂 5")
def c7():
    rng = np.random.default_rng(6)
    ng = 2000
    cT = rng.poisson(5, ng).astype(float)
    cN = rng.poisson(5, ng).astype(float)
    w = np.ones(43)
    idx = np.vstack([rng.choice(ng, 43, replace=False) for _ in range(201)])
    a1 = _p.stat_E1(_p.lfc_vec(cT, cN, cT.sum(), cN.sum()), idx, w)
    a2 = _p.stat_E1(_p.lfc_vec(cT, cN, 1.0, 3.0), idx, w)
    exact = _p.pct_in_null(a1[0], a1[1:]) == _p.pct_in_null(a2[0], a2[1:])

    def old(cT, cN, LT, LN):
        return np.log2((cT / LT + 1e-6) / (cN / LN + 1e-6))
    b1 = _p.stat_E1(old(cT, cN, cT.sum(), cN.sum()), idx, w)
    b2 = _p.stat_E1(old(cT, cN, 1.0, 3.0), idx, w)
    broke = _p.pct_in_null(b1[0], b1[1:]) != _p.pct_in_null(b2[0], b2[1:])
    return (exact and broke), {"kappa_on_counts_invariant": exact,
                               "p_on_fractions_breaks": broke}


# ---------------------------------------------------------------- 6. 重現關卡
@case("G1a 的重現關卡：細胞數或深度中位數被改掉就判否（呼叫真正的關卡函式）",
      "352 的 G1a")
def c8():
    # **第一版寫錯**：拿參考值跟自己比，等於什麼都沒測。
    # 現在呼叫 352 真正在用的 g1a_pass()，餵正確值、錯誤值與邊界值。
    ok_good = _q.g1a_pass(dict(_p.REF_N), dict(_p.REF_MED))
    n_bad = dict(_p.REF_N); n_bad["A_N"] = 30
    m_bad = dict(_p.REF_MED); m_bad["B_T"] = 4000.0
    m_edge = dict(_p.REF_MED); m_edge["A_T"] = _p.REF_MED["A_T"] + 0.9    # 容差內
    m_over = dict(_p.REF_MED); m_over["A_T"] = _p.REF_MED["A_T"] + 1.6    # 容差外
    r = {"correct_passes": ok_good,
         "wrong_cell_count_passes": _q.g1a_pass(n_bad, dict(_p.REF_MED)),
         "wrong_median_passes": _q.g1a_pass(dict(_p.REF_N), m_bad),
         "within_tolerance_passes": _q.g1a_pass(dict(_p.REF_N), m_edge),
         "outside_tolerance_passes": _q.g1a_pass(dict(_p.REF_N), m_over)}
    ok = (r["correct_passes"] and r["within_tolerance_passes"]
          and not r["wrong_cell_count_passes"] and not r["wrong_median_passes"]
          and not r["outside_tolerance_passes"])
    return ok, r


def main():
    res, nfail = [], 0
    for c in CASES:
        try:
            ok, det = c["fn"]()
        except Exception as e:
            ok, det = False, {"exception": repr(e)}
        nfail += 0 if ok else 1
        res.append({"name": c["name"], "guards": c["guards"], "pass": bool(ok),
                    "detail": det})
        print("[%s] %s" % ("過" if ok else "不過", c["name"]), flush=True)
        if not ok:
            print("      ", json.dumps(det, ensure_ascii=False, default=str), flush=True)
    out = {"step": "352-gate-selftest", "n_cases": len(CASES), "n_fail": nfail,
           "verdict": "ALL_PASS" if nfail == 0 else "HAS_FAILURE", "cases": res}
    json.dump(out, open(f"{RES}/352_gate_selftest.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_p._jd)
    print("\n%d 項，%d 項不過 → %s" % (len(CASES), nfail, out["verdict"]), flush=True)
    raise SystemExit(0 if nfail == 0 else 1)


if __name__ == "__main__":
    main()
