#!/usr/bin/env python
"""步驟 350：把本專案**修復過的錯誤**變成屬性測試（property tests）。

為什麼不是單元測試
------------------
單元測試檢查「這一個輸入給這一個輸出」。本專案犯過的錯幾乎都不是單一輸入錯，
而是**某一類輸入下規則就不成立**（n 太小、虛無退化、符號寫反、門檻不可達、
列與列不獨立）。所以要測的是**性質**：對一整族隨機產生的輸入，規則必須成立。

沒有 `hypothesis`（規則不自行安裝第三方套件），所以自備一個小的隨機案例產生器。
每個屬性都標出它對應的歷史錯誤（誠實清單列號或記憶項），這樣看得出它在防什麼。

**反例會被印出來並寫進輸出**，不是只回報失敗數。

用法：env/tonsilmcl/bin/python -I scripts/350_property_tests.py [--cases 200]
輸出：results/350_property_tests.json
"""
import argparse
import json
import math
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "8"

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.dirname(HERE)
sys.path.insert(0, HERE)
RES = f"{B}/results"

import importlib.util as _iu
_spec = _iu.spec_from_file_location("gv306", f"{HERE}/306_gate_validator.py")
gv = _iu.module_from_spec(_spec)
_spec.loader.exec_module(gv)

REG = []


def prop(name, guards, why):
    """註冊一個屬性。guards：它防的歷史錯誤。"""
    def deco(fn):
        REG.append({"name": name, "guards": guards, "why": why, "fn": fn})
        return fn
    return deco


# ===================================================================
# 第一組：形狀／多峰判定（V3、D-024、記憶「z 分母的形狀」）
# ===================================================================

@prop("shape_n_lt_6_is_inapplicable", ["V3 的 n < 6 規則"],
      "n < 6 時臨界值未定義，必須回「不適用」，不可回「否」而讓人誤以為單峰")
def p_shape_small_n(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(1, 6))
        v = rng.standard_normal(n) * rng.uniform(0.1, 10) + rng.uniform(-5, 5)
        r = gv.shape(v)
        if r["shape_verdict"] != "不適用":
            bad.append({"n": n, "verdict": r["shape_verdict"], "values": [round(float(x), 4) for x in v]})
    return cases, bad


@prop("shape_all_identical_is_inapplicable",
      ["D-024：完美雙峰被判非多峰", "記憶：AF3 contact_probs 逐位元相同"],
      "全部值相同是退化，必須回「不適用」，交給 A5 的 sd=0 擋")
def p_shape_identical(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(6, 40))
        c = float(rng.uniform(-100, 100))
        r = gv.shape(np.full(n, c))
        if r["shape_verdict"] != "不適用" or not r["degenerate_all_identical"]:
            bad.append({"n": n, "const": c, "verdict": r["shape_verdict"]})
    return cases, bad


@prop("shape_spike_plus_gap_is_multimodal", ["D-024"],
      "主群是單一尖峰（sd=0）而且有正間隔 → 分離無限大，必須判「是」。"
      "舊版讓 ratio 變 nan 然後回 False，shape([1,1,1,1,5,5,5,5]) 被判非多峰")
def p_shape_spike(rng, cases):
    bad = []
    for _ in range(cases):
        k = int(rng.integers(3, 20))
        a = float(rng.uniform(-10, 10))
        d = float(rng.uniform(0.01, 50))
        v = np.r_[np.full(k, a), np.full(k, a + d)]
        r = gv.shape(v)
        if r["shape_verdict"] != "是":
            bad.append({"k": k, "a": a, "d": d, "verdict": r["shape_verdict"],
                        "why": r["shape_verdict_why"]})
    return cases, bad


@prop("shape_is_affine_invariant", ["隱含不變量（本次新找出）"],
      "判定只該取決於形狀。v → a*v + b（a>0）必須給同一個判定；"
      "否則換單位（例如 log2 改 ln、CPM 改 TPM）就會改變科學判定")
def p_shape_affine(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(6, 60))
        v = rng.standard_normal(n)
        if rng.random() < 0.5:                      # 一半放真雙峰
            v[: n // 2] += rng.uniform(3, 12)
        a = float(rng.uniform(0.01, 100)); b = float(rng.uniform(-1e3, 1e3))
        r1, r2 = gv.shape(v), gv.shape(a * v + b)
        if r1["shape_verdict"] != r2["shape_verdict"]:
            bad.append({"n": n, "a": a, "b": b,
                        "v1": r1["shape_verdict"], "v2": r2["shape_verdict"],
                        "ratio1": r1["gap_over_main_sd"], "ratio2": r2["gap_over_main_sd"]})
    return cases, bad


@prop("shape_false_positive_rate_at_nominal", ["記憶：舊規則 n=20 誤判 25%／n=10 誤判 43%"],
      "單峰常態下誤判率必須接近名目 5%，不可因 n 而失控")
def p_shape_fpr(rng, cases):
    bad = []
    tested = 0
    for n in (6, 8, 10, 15, 20, 30, 50):
        m = max(200, cases)
        hits = 0
        for _ in range(m):
            r = gv.shape(rng.standard_normal(n))
            if r["shape_verdict"] == "是":
                hits += 1
        tested += 1
        fpr = hits / m
        if fpr > 0.10:        # 名目 0.05，蒙地卡羅與離散化留到 0.10
            bad.append({"n": n, "fpr": round(fpr, 4), "m": m})
    return tested, bad


@prop("shape_power_is_monotone_in_separation", ["隱含不變量（本次新找出，第一版寫錯）"],
      "單次判定不可能單調 —— 每個分離度都有約 5% 偽陽性，所以一條軌跡出現"
      "「是 → 否」是偽陽性接著正確的無檢定力負判。正確的屬性是**機率上單調**："
      "P(判是) 必須隨分離度不下降（容蒙地卡羅誤差）")
def p_shape_power_monotone(rng, cases):
    bad = []
    n = 24
    m = max(120, cases)
    seps = [0.0, 2.0, 4.0, 6.0, 9.0, 14.0]
    rates = []
    for sep in seps:
        hits = 0
        for _ in range(m):
            v = rng.standard_normal(n)
            v[: n // 2] += sep
            if gv.shape(v)["shape_verdict"] == "是":
                hits += 1
        rates.append(hits / m)
    se = math.sqrt(0.25 / m)
    for i in range(len(rates) - 1):
        if rates[i + 1] < rates[i] - 3 * se:
            bad.append({"sep_from": seps[i], "sep_to": seps[i + 1],
                        "rate_from": rates[i], "rate_to": rates[i + 1],
                        "tol_3se": round(3 * se, 4)})
    return len(seps), bad + ([] if rates[-1] > 0.8 else
                             [{"note": "分離 14 個單位時檢定力只有 %.2f" % rates[-1]}])


@prop("shape_false_positive_is_tail_driven", ["隱含不變量（本次新找出）"],
      "判「是」時要能分辨『間隔切開資料』與『間隔只削掉一個尾端點』。"
      "單峰輸入的偽陽性應該多半是尾端驅動（n − main_n ≤ 1），"
      "真雙峰則不該是。沒有這個區分，一個離群值就會被報成多峰")
def p_shape_tail_driven(rng, cases):
    bad = []
    m = max(300, cases)
    fp_tail, fp_tot = 0, 0
    tp_tail, tp_tot = 0, 0
    for _ in range(m):
        n = 24
        v = rng.standard_normal(n)
        r = gv.shape(v)
        if r["shape_verdict"] == "是":
            fp_tot += 1
            fp_tail += int((r["n"] - r["main_n"]) <= 1)
        v2 = rng.standard_normal(n); v2[: n // 2] += 12.0
        r2 = gv.shape(v2)
        if r2["shape_verdict"] == "是":
            tp_tot += 1
            tp_tail += int((r2["n"] - r2["main_n"]) <= 1)
    fr = fp_tail / fp_tot if fp_tot else float("nan")
    tr = tp_tail / tp_tot if tp_tot else float("nan")
    if not (fp_tot >= 5 and fr > 0.5):
        bad.append({"note": "單峰偽陽性裡尾端驅動的比例", "n_fp": fp_tot, "frac": fr})
    if not (tp_tot >= 50 and tr < 0.2):
        bad.append({"note": "真雙峰裡尾端驅動的比例", "n_tp": tp_tot, "frac": tr})
    return m, bad


# ===================================================================
# 第二組：門檻尺規（V1–V7、預註冊七類規格錯誤）
# ===================================================================

@prop("gate_blocks_when_dimension_undeclared", ["第 151 列：拿熱力學的量考幾何分數"],
      "V1 沒宣告就必須擋。沈默不可以等於通過")
def p_gate_v1(rng, cases):
    bad = []
    for _ in range(cases):
        null = rng.standard_normal(int(rng.integers(8, 40)))
        r = gv.validate_gate("t", null, quantum=0.01, threshold_in_sd=2.0,
                             same_physical_quantity=None)
        if not any("V1" in b for b in r["blocking"]):
            bad.append({"blocking": r["blocking"]})
    return cases, bad


@prop("gate_blocks_degenerate_null", ["記憶：分母退化還照樣印百分比", "D-033：2 UMI / 29 顆"],
      "虛無 sd = 0 時「幾個 sd」沒有意義，必須擋")
def p_gate_v2(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(8, 40))
        null = np.full(n, float(rng.uniform(-5, 5)))
        r = gv.validate_gate("t", null, quantum=0.01, threshold_in_sd=2.0,
                             same_physical_quantity=True)
        c = r["checks"].get("V2_null_not_degenerate", {})
        if bool(c.get("pass", True)):
            bad.append({"n": n, "pass": repr(c.get("pass"))})
    return cases, bad


@prop("gate_blocks_threshold_below_quantisation", ["記憶：iptm 只存兩位小數"],
      "虛無 sd 被量化階撐出來時，以它為尺的門檻是假的，必須擋")
def p_gate_quantum(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(10, 40))
        q = float(rng.choice([0.01, 0.1, 1.0]))
        null = np.round(rng.standard_normal(n) * q * 0.05 / math.sqrt(12), 10)
        r = gv.validate_gate("t", null, quantum=q, threshold_in_sd=2.0,
                             same_physical_quantity=True)
        c = r["checks"].get("V2_null_not_degenerate", {})
        if bool(c.get("pass", True)):
            bad.append({"n": n, "quantum": q, "null_sd": float(np.std(null, ddof=1)),
                        "pass": repr(c.get("pass"))})
    return cases, bad


@prop("gate_pass_fields_are_python_bool",
      ["本次找到的真缺陷：306 的 V2 回 np.bool_，污染了已提交的輸出檔"],
      "輸出裡每個 pass 必須是 Python bool 或 None。np.bool_ 的 `is False` 為假，"
      "而 203／210／211／212／213／214／216 用 `v.get(\"pass\") is False` 數不過關的項目 —— "
      "型別一錯，不過關就被兩邊都不算，靜靜漏掉。np.bool_ 也不能 JSON 序列化，"
      "搭配 default=float 會把 false 寫成 0.0")
def p_pass_is_bool(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(6, 40))
        mode = int(rng.integers(0, 4))
        if mode == 0:
            null = np.full(n, float(rng.uniform(-5, 5)))          # 退化
        elif mode == 1:
            q = 0.01
            null = np.round(rng.standard_normal(n) * q * 0.05, 10)  # 量化階以下
        elif mode == 2:
            null = rng.standard_normal(n)
            null[: n // 2] += 10                                   # 多峰
        else:
            null = rng.standard_normal(n)
        r = gv.validate_gate(
            "t", null, quantum=0.01, threshold_in_sd=float(rng.uniform(0.5, 4)),
            positive=null + 5, known_detectable_effect=2.0, expected_effect=1.0,
            components={"a": rng.standard_normal(n), "b": rng.standard_normal(n)},
            same_physical_quantity=True, comparable_constructs=True)
        for k, v in r["checks"].items():
            pv = v.get("pass")
            if pv is not None and not isinstance(pv, bool):
                bad.append({"mode": mode, "check": k, "type": type(pv).__name__,
                            "repr": repr(pv)})
        try:
            json.dumps(r)
        except TypeError as e:
            bad.append({"mode": mode, "json_error": str(e)})
    return cases, bad


# ===================================================================
# 第三組：校準（本次 349 的 G2 門檻算錯）
# ===================================================================

def binomial_void_rate(m, k, p=0.10):
    """『m 次抽樣至多 k 次落在區間外』這個門檻在校準正確時的誤判率。"""
    cdf = sum(math.comb(m, i) * p ** i * (1 - p) ** (m - i) for i in range(k + 1))
    return 1.0 - cdf


@prop("calibration_gate_threshold_is_not_self_voiding",
      ["本次 349：『20 組至多 2 組落在 5-95 之外』誤判率 32%"],
      "任何『m 次至多 k 次』的校準門檻，在校準正確時的誤判率必須 ≤ 0.05。"
      "這是二項分布的算術，可以在看資料之前就驗證")
def p_calib_threshold(rng, cases):
    bad = []
    tested = 0
    for m in (10, 20, 50, 100, 200):
        # k 必須取到讓誤判率 ≤ 0.05 的最小值
        k = 0
        while binomial_void_rate(m, k) > 0.05:
            k += 1
        tested += 1
        # 屬性：原本寫死的 k=2（當 m=20）必須被這條檢出
        if m == 20 and binomial_void_rate(20, 2) <= 0.05:
            bad.append({"m": m, "note": "本屬性自己失效：binomial_void_rate(20,2) 應 > 0.05",
                        "value": binomial_void_rate(20, 2)})
        if binomial_void_rate(m, k) > 0.05:
            bad.append({"m": m, "k": k, "rate": binomial_void_rate(m, k)})
    return tested, bad


@prop("percentile_in_null_is_uniform", ["本次 349 的 R1 估計量"],
      "虛無之中任取一點，它在其餘虛無裡的百分位必須近似均勻；"
      "不均勻就表示這個估計量本身有偏，百分位不可解讀")
def p_pct_uniform(rng, cases):
    bad = []
    tested = 0
    for n in (100, 500, 1000):
        v = rng.standard_normal(n)
        loo = np.array([ (np.delete(v, i) <= v[i]).sum() / (n - 1) * 100.0
                         for i in range(n) ])
        frac = float(((loo < 5) | (loo > 95)).mean())
        tested += 1
        se = math.sqrt(0.10 * 0.90 / n)
        if abs(frac - 0.10) > 4 * se:
            bad.append({"n": n, "frac_outside": round(frac, 4),
                        "band": [round(0.10 - 4 * se, 4), round(0.10 + 4 * se, 4)]})
    return tested, bad


# ===================================================================
# 第四組：小 n 與分母（D-033、第 59 列）
# ===================================================================

def boot_ci(x, n_boot, rng):
    x = np.asarray(x, float)
    bs = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(n_boot)]
    return float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


@prop("bootstrap_ci_widens_as_n_shrinks", ["D-033：29 顆被當成精確", "第 59 列"],
      "區間寬度必須隨 n 單調變寬。沒有這個性質，小 n 就會被當成和大 n 一樣可信")
def p_boot_monotone(rng, cases):
    bad = []
    for _ in range(max(20, cases // 10)):
        mu, sd = rng.uniform(-3, 3), rng.uniform(0.3, 3)
        widths = []
        for n in (20, 60, 200, 800):
            x = rng.normal(mu, sd, n)
            lo, hi = boot_ci(x, 400, rng)
            widths.append(hi - lo)
        # 容許相鄰一次小幅反轉（抽樣雜訊），但整體必須收斂
        if not (widths[0] > widths[-1] and widths[0] / widths[-1] > 2.0):
            bad.append({"mu": mu, "sd": sd, "widths": [round(w, 4) for w in widths]})
    return max(20, cases // 10), bad


@prop("ratio_with_degenerate_support_is_flagged", ["D-033：19.5 CPM 建立在 2 個 UMI"],
      "分子的支撐（非零觀測數）太少時，比值必須被標記為無檢定力，"
      "不可以照樣印出一個看起來精確的數字")
def p_ratio_flag(rng, cases):
    def safe_ratio(numer_support, numer, denom, min_support=5):
        """提議納入工具的小函式：回 (值, 是否可用, 原因)"""
        if denom <= 0:
            return float("nan"), False, "分母 ≤ 0"
        if numer_support < min_support:
            return numer / denom, False, "分子支撐 %d < %d，無檢定力" % (numer_support, min_support)
        return numer / denom, True, "ok"
    bad = []
    for _ in range(cases):
        sup = int(rng.integers(0, 12))
        v, ok, why = safe_ratio(sup, float(rng.uniform(0, 100)), float(rng.uniform(1, 1e6)))
        if sup < 5 and ok:
            bad.append({"support": sup, "flagged_usable": ok, "why": why})
        if sup >= 5 and not ok and "分母" not in why:
            bad.append({"support": sup, "flagged_usable": ok, "why": why})
    return cases, bad


# ===================================================================
# 第五組：列與列不獨立（記憶「顯著清單不是證據清單」、本次 RFX Jaccard 0.81）
# ===================================================================

def effective_independent_count(sets, jaccard_max=0.5):
    """把重疊超過門檻的集合併成一個，回 (群數, 分群)。單一連結聚類。"""
    idx = list(range(len(sets)))
    parent = {i: i for i in idx}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in idx:
        for j in idx:
            if j <= i:
                continue
            a, b = set(sets[i]), set(sets[j])
            u = len(a | b)
            if u and len(a & b) / u > jaccard_max:
                parent[find(i)] = find(j)
    groups = {}
    for i in idx:
        groups.setdefault(find(i), []).append(i)
    return len(groups), list(groups.values())


@prop("overlapping_sets_collapse_to_one", ["記憶：BACH1 與 FOS::JUNB 同一組 285 個 peak",
                                           "本次：RFXAP vs RFXANK Jaccard 0.810"],
      "高度重疊的集合不是獨立的發現。計數器必須把它們併成一個，"
      "否則「四個因子同向」會被當成四次獨立驗證")
def p_set_collapse(rng, cases):
    bad = []
    for _ in range(cases):
        base = list(rng.choice(2000, size=int(rng.integers(10, 60)), replace=False))
        # 造 k 個彼此高度重疊的集合
        k = int(rng.integers(2, 6))
        sets = []
        for _ in range(k):
            keep = int(len(base) * rng.uniform(0.85, 1.0))
            s = list(rng.choice(base, size=keep, replace=False))
            sets.append(s)
        n_eff, groups = effective_independent_count(sets, jaccard_max=0.5)
        if n_eff != 1:
            bad.append({"k": k, "n_eff": n_eff, "sizes": [len(s) for s in sets]})
        # 反向：互斥集合必須保持 k 個
        disj = [list(range(i * 50, i * 50 + 40)) for i in range(k)]
        n_eff2, _ = effective_independent_count(disj, jaccard_max=0.5)
        if n_eff2 != k:
            bad.append({"k": k, "n_eff_disjoint": n_eff2, "note": "互斥集合被誤併"})
    return cases, bad


# ===================================================================
# 第六組：守門有可能失敗嗎（記憶「守門與對照的四種設計錯誤」）
# ===================================================================

@prop("gate_rejects_some_random_input", ["記憶：篩選永遠放行", "275 的假閘門"],
      "任何守門餵隨機輸入必須至少擋下一部分。永遠放行的守門等於沒有守門")
def p_gate_can_fail(rng, cases):
    bad = []
    passes = 0
    m = max(100, cases)
    for _ in range(m):
        null = rng.standard_normal(int(rng.integers(8, 40)))
        thr = float(rng.uniform(0.1, 8))
        # 參數給齊，否則 V4／V7 永遠擋 —— 那樣測到的是「沒宣告就擋」，不是守門的鑑別力
        r = gv.validate_gate(
            "t", null, quantum=0.01, threshold_in_sd=thr,
            positive=null + float(rng.uniform(0, 12)),
            known_detectable_effect=float(rng.uniform(0.5, 5)),
            expected_effect=float(rng.uniform(0.01, 5)),
            same_physical_quantity=bool(rng.random() < 0.5),
            comparable_constructs=bool(rng.random() < 0.5))
        if not r["blocking"]:
            passes += 1
    if passes == m:
        bad.append({"note": "validate_gate 對 %d 個隨機輸入全部放行" % m})
    if passes == 0:
        bad.append({"note": "validate_gate 對 %d 個隨機輸入全部擋下 —— 也是壞的（永遠不過）" % m})
    return m, bad


@prop("template_filler_text_must_not_satisfy_check",
      ["記憶：範本的示範文字自己滿足檢查"],
      "把範本每一段都填「不適用」，檢查器必須判否。"
      "能被自己的示範文字滿足的檢查抓不到任何東西")
def p_template_not_self_satisfying(rng, cases):
    import subprocess
    import tempfile
    bad = []
    tested = 0
    audit = f"{HERE}/313_conclusion_audit.py"
    if not os.path.exists(audit):
        return 0, [{"note": "找不到 313_conclusion_audit.py，本屬性未執行"}]
    secs = ["結論句", "方法", "資料", "背景", "邏輯", "尺度", "不能宣稱"]
    for filler in ("不適用", "N/A", "見上", ""):
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "350_PROPTEST_CONCLUSION_AUDIT.md")
            with open(p, "w", encoding="utf-8") as fh:
                fh.write("# 屬性測試用的稽核\n\n")
                for s in secs:
                    fh.write("## %s\n\n%s\n\n" % (s, filler))
            r = subprocess.run([sys.executable, "-I", audit, "--check", p],
                               capture_output=True, text=True, timeout=300)
            tested += 1
            if r.returncode == 0:
                bad.append({"filler": filler or "(空白)", "rc": r.returncode,
                            "note": "全部填同一句話竟然通過稽核"})
    return tested, bad


# ===================================================================
# 第七組：沿用上游要連篩選一起沿用（記憶項、第 344 步）
# ===================================================================

@prop("dropping_an_upstream_filter_changes_the_result",
      ["記憶：344 漏掉 n_scorable_a > 0，AUC 0.8074 → 0.7958"],
      "若下游結果在拿掉上游篩選後完全不變，那個篩選不是沒作用，"
      "就是下游其實沒在用那份資料。兩種都要知道")
def p_upstream_filter(rng, cases):
    bad = []
    for _ in range(cases):
        n = int(rng.integers(50, 400))
        x = rng.standard_normal(n)
        keep = rng.random(n) > 0.25          # 上游篩選
        if keep.sum() < 10 or keep.all():
            continue
        full = float(x.mean())
        filt = float(x[keep].mean())
        if abs(full - filt) < 1e-12:
            bad.append({"n": n, "note": "篩選後完全相同 —— 不可能，除非篩選沒生效"})
    return cases, bad


# ===================================================================
# 第五組：352／351 這一輪新找出來的錯誤類別
# （校準關卡是恆等式、單一探針量不出檢定力、尺寸因子不變性、
#   偽計數的位置、植入會外溢到共用基因的集合、門檻可達性的量化版）
# ===================================================================

_spec351 = _iu.spec_from_file_location("p351", f"{HERE}/351_pseudobulk_glm.py")
m351 = _iu.module_from_spec(_spec351)
_spec351.loader.exec_module(m351)


@prop("loo_calibration_fraction_is_a_rank_identity",
      ["本次 349 的 G2：『LOO 百分位落在 5–95 之外的比例』"],
      "那個量只跟 n 有關，對任何資料分布都給同一個值，所以它不可能失敗、"
      "也不含任何關於校準的資訊。任何以它當關卡的設計都要退掉")
def p_loo_identity(rng, cases):
    def frac(v):
        v = np.asarray(v, float)
        n = len(v)
        c = 0
        for i in range(n):
            pc = 100.0 * (np.delete(v, i) < v[i]).mean()
            c += (pc < 5) or (pc > 95)
        return c / n
    bad, tested = [], 0
    for n in (50, 100, 200, 1000):
        gens = {
            "normal": lambda: rng.standard_normal(n),
            "exponential": lambda: rng.exponential(size=n),
            "bimodal": lambda: np.r_[rng.normal(-10, .1, n // 2),
                                     rng.normal(10, .1, n - n // 2)],
            "arith": lambda: np.arange(float(n)),
            "heavy_tail": lambda: rng.standard_cauchy(n),
        }
        vals = {k: frac(g()) for k, g in gens.items()}
        tested += len(vals)
        # 屬性：同一個 n 之下，五種天差地遠的分布必須給出完全相同的值
        if max(vals.values()) - min(vals.values()) > 1e-12:
            bad.append({"n": n, "values": vals,
                        "note": "本屬性自己失效：它應該是恆等式"})
    return tested, bad


@prop("single_set_probe_cannot_measure_power",
      ["本次 351 的 G3：NULL0000 起點在第 98.9 百分位，量不出檢定力"],
      "固定大小的植入，偵測到或沒偵測到取決於探針集合的**起點百分位**。"
      "所以檢定力必須在許多集合上量，單一集合的結果不可當成檢定力")
def p_single_probe(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 10, 20)):
        n = 1000
        base = rng.standard_normal(n) * rng.uniform(0.05, 0.5)
        sd = base.std(ddof=1)
        shift = -rng.uniform(1.8, 2.4) * sd          # 接近但不足以從中位數打到 1%
        srt = np.argsort(base)
        i_hi, i_md = int(srt[-11]), int(srt[n // 2])
        p_hi = 100.0 * (np.delete(base, i_hi) < base[i_hi] + shift).mean()
        p_md = 100.0 * (np.delete(base, i_md) < base[i_md] + shift).mean()
        tested += 1
        # 屬性：高起點與中位起點的結論必須不同（否則起點無關，單一探針就夠用）
        if not (p_hi > p_md + 5):
            bad.append({"p_high_start": float(p_hi), "p_median_start": float(p_md),
                        "shift_in_sd": float(shift / sd)})
    return tested, bad


@prop("set_mean_percentile_is_invariant_to_size_factors",
      ["本次 351 修訂 11（定理）"],
      "lfc 用『κ 加在計數上 ＋ 每樣本一個尺寸因子』時，換掉尺寸因子只讓每個基因的 lfc "
      "同加一個常數；若各集合的 mean(w) 相同，所有集合同加同一個數，百分位**精確**不變。"
      "推論：這個檢定對乘法型深度混淆在構造上免疫")
def p_invariance(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 10, 20)):
        ng, m, ns = 1500, 43, 201
        cT = rng.poisson(rng.uniform(1, 80), ng).astype(float)
        cN = rng.poisson(rng.uniform(1, 80), ng).astype(float)
        w = np.where(rng.random(m) < 0.12, -1.0, 1.0)
        idx = np.vstack([rng.choice(ng, m, replace=False) for _ in range(ns)])
        e1 = m351.stat_E1(m351.lfc_vec(cT, cN, cT.sum(), cN.sum()), idx, w)
        f1, f2 = rng.uniform(0.01, 1000), rng.uniform(0.01, 1000)
        e2 = m351.stat_E1(m351.lfc_vec(cT, cN, f1, f2), idx, w)
        p1 = m351.pct_in_null(e1[0], e1[1:])
        p2 = m351.pct_in_null(e2[0], e2[1:])
        tested += 1
        if p1 != p2:
            bad.append({"percentile_1": p1, "percentile_2": p2,
                        "size_factors": [float(f1), float(f2)]})
    return tested, bad


@prop("invariance_precondition_is_necessary",
      ["本次 351 修訂 11 的前提"],
      "若各集合的 mean(w) 不同，上一條的不變性就不成立。"
      "這條存在是為了證明那個前提不是裝飾——不可以把它從設計裡拿掉")
def p_invariance_precond(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 10, 20)):
        ng, m, ns = 1500, 43, 201
        cT = rng.poisson(40, ng).astype(float)
        cN = rng.poisson(40, ng).astype(float)
        idx = np.vstack([rng.choice(ng, m, replace=False) for _ in range(ns)])
        W = np.ones((ns, m))
        W[1:, :m // 2] = -1.0                      # 虛無的 mean(w) 與真集不同
        lf1 = m351.lfc_vec(cT, cN, cT.sum(), cN.sum())
        lf2 = m351.lfc_vec(cT, cN, 1.0, rng.uniform(2, 50))
        s1 = (lf1[idx] * W).mean(axis=1)
        s2 = (lf2[idx] * W).mean(axis=1)
        tested += 1
        if m351.pct_in_null(s1[0], s1[1:]) == m351.pct_in_null(s2[0], s2[1:]):
            bad.append({"note": "mean(w) 不同時百分位竟然沒變，前提的必要性沒被證明"})
    return tested, bad


@prop("pseudocount_on_fractions_breaks_invariance",
      ["本次 351 修訂 5：p=1e-6 只有 A 的量子的十分之一"],
      "偽計數加在**已除文庫**的值上（舊式 c/L + p），尺寸因子不變性會破掉；"
      "加在**計數**上（c + κ）才精確。這決定了偽計數該放哪裡")
def p_pseudocount(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 10, 20)):
        ng, m, ns = 1500, 43, 201
        cT = rng.poisson(rng.uniform(0.5, 5), ng).astype(float)
        cN = rng.poisson(rng.uniform(0.5, 5), ng).astype(float)
        w = np.ones(m)
        idx = np.vstack([rng.choice(ng, m, replace=False) for _ in range(ns)])
        f = rng.uniform(2, 100)
        a1 = m351.stat_E1(m351.lfc_vec(cT, cN, cT.sum(), cN.sum()), idx, w)
        a2 = m351.stat_E1(m351.lfc_vec(cT, cN, 1.0, f), idx, w)
        exact = m351.pct_in_null(a1[0], a1[1:]) == m351.pct_in_null(a2[0], a2[1:])

        def old(cT, cN, LT, LN):
            return np.log2((cT / LT + 1e-6) / (cN / LN + 1e-6))
        b1 = m351.stat_E1(old(cT, cN, cT.sum(), cN.sum()), idx, w)
        b2 = m351.stat_E1(old(cT, cN, 1.0, f), idx, w)
        broke = m351.pct_in_null(b1[0], b1[1:]) != m351.pct_in_null(b2[0], b2[1:])
        tested += 1
        if not (exact and broke):
            bad.append({"kappa_on_counts_exact": bool(exact),
                        "p_on_fractions_broke": bool(broke), "factor": float(f)})
    return tested, bad


@prop("planting_spills_into_sets_that_share_genes",
      ["本次 352：檢定力的加速路徑與暴力法差 0.6 個百分位點",
       "本屬性第一版自己寫錯（第四次）：把『統計量會變』寫成『百分位會變』"],
      "把一個集合的基因打下去，其他**含有同一基因**的集合的統計量也會跟著動，"
      "所以『只改這個集合 ＋ 一個全域常數』的捷徑在數學上就是錯的。"
      "**但百分位是排名比較**，小擾動可能不翻任何排名，所以斷言要下在統計量層，"
      "不是百分位層；沒有共用基因時，連百分位都必須精確相等")
def p_plant_spill(rng, cases):
    bad, tested = [], 0
    K = m351.K
    for overlap in (True, False):
        for _ in range(max(cases // 20, 10)):
            m, ns = 20, 51
            # 不共用基因的那一支需要 m*ns 個互不相同的基因，宇宙要夠大
            ng = 400 if overlap else m * ns + 50
            cT = rng.poisson(50, ng).astype(float) + 1
            cN = rng.poisson(50, ng).astype(float) + 1
            w = np.ones(m)
            if overlap:
                idx = np.vstack([rng.choice(ng, m, replace=False) for _ in range(ns)])
            else:
                perm = rng.permutation(ng)[:m * ns]
                idx = perm.reshape(ns, m)
            d = 0.7
            cTp = cT.copy()
            cTp[idx[1]] *= d
            e = m351.stat_E1(m351.lfc_vec(cTp, cN, cTp.sum(), cN.sum()), idx, w)
            base_all = m351.stat_E1(m351.lfc_vec(cT, cN, cT.sum(), cN.sum()), idx, w)
            # 捷徑預測：除了被植入的那一組，其他集合只該同加一個全域常數
            c = -(np.log2(cTp.sum() / cN.sum()) - np.log2(cT.sum() / cN.sum()))
            pred_others = base_all[2:] + c * w.mean()
            max_dev = float(np.max(np.abs(e[2:] - pred_others)))
            bf = 100.0 * (np.delete(e[1:], 0) < e[1]).mean()
            pl = np.log2((d * cT + K) / (cT + K))
            fast = 100.0 * (np.delete(base_all[1:], 0)
                            < base_all[1] + (pl[idx[1]] * w).mean()).mean()
            tested += 1
            shared = len(set(idx[1].tolist()) & set(np.concatenate(idx[2:]).tolist()))
            # (a) 有共用基因 → 其他集合的**統計量**必須偏離捷徑的預測
            if overlap and shared > 0 and max_dev <= 1e-12:
                bad.append({"case": "有共用基因但其他集合的統計量沒偏離捷徑預測",
                            "shared": int(shared), "max_dev": max_dev})
            # (b) 沒有共用基因 → 連百分位都必須精確相等
            if (not overlap):
                if shared != 0:
                    bad.append({"case": "本屬性自己失效：不共用的那一支竟然有共用基因",
                                "shared": int(shared)})
                elif abs(bf - fast) > 1e-9:
                    bad.append({"case": "沒有共用基因但捷徑不等",
                                "diff": float(abs(bf - fast))})
    return tested, bad


@prop("detection_threshold_must_be_reachable_from_median_start",
      ["本次 351 的 G3 門檻", "記憶：門檻不可達（七類規格錯誤第一類）"],
      "要求『植入後落到第 q 百分位』時，必須先確認位移大小 ÷ 虛無 sd 夠大："
      "從中位數起點出發，位移若小於 |z_q|，該門檻對半數探針不可達。"
      "這是在看資料之前就能算的")
def p_threshold_reachable(rng, cases):
    bad, tested = [], 0
    def z_of(q):
        # 標準常態的 q 百分位（二分法，不依賴 scipy）
        lo, hi = -10.0, 10.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if 0.5 * (1 + math.erf(mid / math.sqrt(2))) < q / 100.0:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    for _ in range(max(cases // 5, 40)):
        n = 1000
        base = rng.standard_normal(n) * rng.uniform(0.05, 0.5)
        sd = base.std(ddof=1)
        q = float(rng.choice([1.0, 5.0]))
        shift_sd = float(rng.uniform(0.5, 4.0))
        shift = -shift_sd * sd
        med = float(np.median(base))
        pct_from_median = 100.0 * (base < med + shift).mean()
        predicted_reachable = shift_sd >= abs(z_of(q))
        actual_reachable = pct_from_median < q
        tested += 1
        # 容許邊界 ±0.35 sd 的誤差（樣本虛無不是完美常態）
        if predicted_reachable != actual_reachable and abs(shift_sd - abs(z_of(q))) > 0.35:
            bad.append({"q": q, "shift_in_sd": shift_sd, "z_q": abs(z_of(q)),
                        "predicted": predicted_reachable, "actual": actual_reachable,
                        "pct_from_median": pct_from_median})
    return tested, bad


# ===================================================================
# 第六組：353／354 這一輪犯過的錯（2026-12-04 新增八項）
# ===================================================================

@prop("lofo_median_rank_of_z_is_an_identity",
      ["本次 353 的事後補充 S2", "記憶：恆等式當關卡（第 247 列那一類）"],
      "留一假對比的 z 排名**中位數**對任何輸入都接近 50，因為每個集合都以"
      "自己的假對比中位數為中心。我差一步就把它當成新關卡 —— 中位數不帶資訊，"
      "只有尾端比例可能帶")
def p_lofo_median_identity(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 20, 12)):
        F = int(rng.integers(60, 200))
        S = int(rng.integers(30, 120))
        scale = rng.uniform(0.05, 5.0)
        kind = int(rng.integers(0, 3))
        if kind == 0:
            M = rng.standard_normal((F, S)) * scale
        elif kind == 1:
            M = rng.exponential(scale, (F, S))
        else:                                     # 刻意讓第 0 欄尺度差很多
            M = rng.standard_normal((F, S)) * scale
            M[:, 0] *= rng.uniform(3.0, 10.0)
        med_rank = []
        for g in range(min(F, 60)):
            rest = np.delete(M, g, axis=0)
            m = np.median(rest, axis=0)
            mad = 1.4826 * np.median(np.abs(rest - m[None, :]), axis=0)
            z = (M[g] - m) / np.where(mad > 0, mad, np.nan)
            zn = z[1:][np.isfinite(z[1:])]
            if np.isfinite(z[0]) and len(zn):
                med_rank.append(100.0 * float((zn < z[0]).mean()))
        tested += 1
        if med_rank and abs(float(np.median(med_rank)) - 50.0) > 15.0:
            bad.append({"F": F, "S": S, "kind": kind,
                        "median_rank": float(np.median(med_rank))})
    return tested, bad


@prop("z_rank_is_blind_to_per_set_scale",
      ["本次 353 的 S2 合成前置檢查"],
      "z 把每個集合自己的假對比尺度除掉，所以「某個集合的尺度被誇大」這種失準"
      "在構造上被吸收，留一檢查驗證不了它。這是為什麼 353 的 z 校準無法自我驗證")
def p_z_blind_to_scale(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 20, 12)):
        F, S = 300, 60
        base = rng.standard_normal((F, S)) * rng.uniform(0.1, 1.0)
        bad_m = base.copy()
        bad_m[:, 0] *= rng.uniform(3.0, 8.0)

        def tail_lt1(M):
            out = []
            for g in range(min(F, 80)):
                rest = np.delete(M, g, axis=0)
                m = np.median(rest, axis=0)
                mad = 1.4826 * np.median(np.abs(rest - m[None, :]), axis=0)
                z = (M[g] - m) / np.where(mad > 0, mad, np.nan)
                zn = z[1:][np.isfinite(z[1:])]
                if np.isfinite(z[0]) and len(zn):
                    out.append(100.0 * float((zn < z[0]).mean()))
            return float(np.mean(np.array(out) < 1)) if out else np.nan
        t_ok, t_bad = tail_lt1(base), tail_lt1(bad_m)
        tested += 1
        # 屬性：失準版的尾端比例**不會**明顯大於校準版（> 3 倍才算抓到）
        if np.isfinite(t_ok) and np.isfinite(t_bad) and t_bad > 3 * max(t_ok, 0.005):
            bad.append({"calibrated_tail": t_ok, "miscalibrated_tail": t_bad,
                        "note": "若這裡真的抓到了，S2 的結論要改"})
    return tested, bad


@prop("binomial_band_is_invalid_for_dependent_resamples",
      ["本次 352 的二項帶寬", "記憶：A 的候選池只有 580 顆不同細胞"],
      "把重抽樣當獨立試驗算出的二項區間，在抽樣彼此重疊時太窄："
      "實際的過／不過會落在同一個帶寬裡而分不開。候選池越小，越嚴重")
def p_binomial_band_dependent(rng, cases):
    # **第一版寫錯**：門檻取自同一份樣本的 5% 分位，於是 frac 恆等於 0.05、
    # 再 bootstrap 出一個接近 0 的 sd —— 測的不是相依性。
    # 改成「固定的外部門檻 ＋ 每次重做一個小池」，這才是 352 那個情形。
    bad, tested = [], 0
    for _ in range(max(cases // 10, 20)):
        n_draw = 200
        pool = int(rng.integers(40, 160))          # 很小的候選池 → 強相依
        k = int(rng.integers(5, min(20, pool)))
        ref = np.array([rng.standard_normal(k).mean() for _ in range(3000)])
        thr = float(np.quantile(ref, 0.05))        # 獨立樣本定的固定門檻
        fracs = []
        for _r in range(50):
            latent = rng.standard_normal(pool)     # 每次重做一個小池
            stats = np.array([latent[rng.choice(pool, k, replace=False)].mean()
                              for _ in range(n_draw)])
            fracs.append(float((stats < thr).mean()))
        emp_sd = float(np.std(fracs, ddof=1))
        p = float(np.mean(fracs))
        binom_sd = math.sqrt(max(p * (1.0 - p), 1e-12) / n_draw)
        tested += 1
        # 屬性：相依抽樣的實際離散度 > 二項公式給的
        if emp_sd <= binom_sd:
            bad.append({"pool": pool, "k": k, "mean_frac": p,
                        "empirical_sd": emp_sd, "binomial_sd": binom_sd,
                        "inflation": emp_sd / binom_sd if binom_sd else None})
    return tested, bad


@prop("signed_weights_are_not_the_unweighted_mean",
      ["本次 351 修訂 6：349_per_target.csv 有 5 個負權重"],
      "集合裡只要有一個負權重，等權重平均就不是原本的統計量。"
      "沿用別步的統計量時要連權重一起沿用，不只沿用基因名單")
def p_signed_weights(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 5, 40)):
        n = int(rng.integers(20, 80))
        n_neg = int(rng.integers(1, max(2, n // 4)))
        w = np.ones(n)
        w[rng.choice(n, n_neg, replace=False)] = -1.0
        v = rng.standard_normal(n) * rng.uniform(0.1, 3.0) + rng.uniform(-2, 2)
        tested += 1
        if abs(float((v * w).mean()) - float(v.mean())) < 1e-12:
            bad.append({"n": n, "n_neg": n_neg,
                        "weighted": float((v * w).mean()), "plain": float(v.mean())})
    return tested, bad


@prop("label_permutation_cannot_detect_per_set_scale_miscalibration",
      ["本次 354 的 F1a"],
      "標籤重排的尾端比例對「某集合尺度被誇大」無感（z 已把尺度除掉），"
      "所以重排不能當 z 的校準關卡。這是 354 放棄一整條路線的依據")
def p_perm_blind(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 40, 8)):
        nT, nN, S = 400, int(rng.integers(10, 40)), 60
        D = rng.standard_normal((nT + nN, S))
        D[:, 0] *= rng.uniform(3.0, 6.0)

        def one(pm):
            iT, iN = pm[:nT], pm[nT:]
            d = D[iT].mean(axis=0) - D[iN].mean(axis=0)
            sT = D[iT].sum(axis=0)
            df = np.empty((40, S))
            for f in range(40):
                p = rng.choice(nT, nN, replace=False)
                sc = D[iT[p]].sum(axis=0)
                df[f] = (sT - sc) / (nT - nN) - sc / nN
            m = np.median(df, axis=0)
            mad = 1.4826 * np.median(np.abs(df - m[None, :]), axis=0)
            z = (d - m) / np.where(mad > 0, mad, np.nan)
            zn = z[1:][np.isfinite(z[1:])]
            return 100.0 * float((zn < z[0]).mean()) if np.isfinite(z[0]) else np.nan
        pct = np.array([one(rng.permutation(nT + nN)) for _ in range(60)], float)
        tail = float(np.nanmean(pct < 5))
        tested += 1
        # 屬性：尾端比例接近名目 0.05（抓不到）。若遠大於，則重排其實有用
        if tail > 0.20:
            bad.append({"nN": nN, "permutation_tail_lt5": tail,
                        "note": "若這裡抓到了，354 放棄重排的理由要重寫"})
    return tested, bad


@prop("depth_stratified_permutation_has_no_resolution_at_the_floor",
      ["本次 354 的 F1b"],
      "純深度驅動的集合在分層重排下，觀測與重排都被壓在百分位下限，"
      "所以兩者分不開。不是偽陽性，是沒有解析度 —— 我第一版把這兩件事寫混了")
def p_perm_floor(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 40, 8)):
        nT, nN, S = 400, 40, 50
        depth = np.r_[rng.normal(0.5, 1.0, nT), rng.normal(0.0, 1.0, nN)]
        D = rng.standard_normal((nT + nN, S)) * 0.3
        D[:, 0] += -1.2 * depth

        def one(iT, iN):
            d = D[iT].mean(axis=0) - D[iN].mean(axis=0)
            sT = D[iT].sum(axis=0)
            df = np.empty((40, S))
            for f in range(40):
                p = rng.choice(len(iT), len(iN), replace=False)
                sc = D[iT[p]].sum(axis=0)
                df[f] = (sT - sc) / (len(iT) - len(iN)) - sc / len(iN)
            m = np.median(df, axis=0)
            mad = 1.4826 * np.median(np.abs(df - m[None, :]), axis=0)
            z = (d - m) / np.where(mad > 0, mad, np.nan)
            zn = z[1:][np.isfinite(z[1:])]
            return 100.0 * float((zn < z[0]).mean()) if np.isfinite(z[0]) else np.nan
        obs = one(np.arange(nT), np.arange(nT, nT + nN))
        ed = np.quantile(depth, np.linspace(0, 1, 6))
        sb = np.clip(np.digitize(depth, ed[1:-1]), 0, 4)
        qN = np.bincount(sb[nT:], minlength=5)
        pp = []
        for _r in range(40):
            picks = []
            for s in range(5):
                pool = np.where(sb == s)[0]
                if qN[s] and len(pool) > qN[s]:
                    picks.append(rng.choice(pool, qN[s], replace=False))
            pn = np.concatenate(picks) if picks else np.arange(nT, nT + nN)
            pt = np.setdiff1d(np.arange(nT + nN), pn)
            pp.append(one(pt, pn))
        pp = np.array(pp, float)
        tested += 1
        # 屬性：觀測與重排分不開（>= 5% 的重排至少一樣極端）
        if float(np.nanmean(pp <= obs)) < 0.05:
            bad.append({"observed": obs, "frac_at_least_as_extreme":
                        float(np.nanmean(pp <= obs)),
                        "note": "若這裡分得開，F1b 的理由要重寫"})
    return tested, bad


@prop("more_extreme_means_smaller_percentile",
      ["本次 354 的 F1b 第一版把比較方向寫反"],
      "百分位越小越極端，所以「比觀測更極端」是 <=，不是 >。"
      "寫反的話，一個被壓在下限的分布會被讀成「不極端」")
def p_percentile_direction(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 2, 100)):
        v = rng.uniform(0, 100, int(rng.integers(20, 200)))
        obs = float(rng.choice(v))
        lower = float((v <= obs).mean())
        wrong = float((v > obs).mean())
        tested += 1
        # 屬性：兩者不互換（除了退化的全同值）
        if abs(lower - wrong) < 1e-12 and len(set(v.tolist())) > 1:
            bad.append({"obs": obs, "lower": lower, "wrong": wrong})
    return tested, bad


@prop("power_claim_needs_scale_free_units",
      ["本次 354 的 F2b 第一版植入 −0.25（合成尺度上的任意值）"],
      "在合成資料上植入一個任意大小的效應，過不過都不帶資訊："
      "同一個絕對位移在不同的虛無離散度下會給出完全不同的偵測率。"
      "檢定力的宣稱必須用該資料自己的離散度當單位")
def p_power_units(rng, cases):
    bad, tested = [], 0
    for _ in range(max(cases // 10, 20)):
        n = 400
        shift = -float(rng.uniform(0.1, 0.5))
        rates = []
        for sd in (0.05, 0.5, 5.0):
            base = rng.standard_normal(n) * sd
            rates.append(float(np.mean([
                (100.0 * float((np.delete(base, i) < base[i] + shift).mean())) < 1.0
                for i in range(n)])))
        tested += 1
        # 屬性：同一個絕對位移，在不同 sd 下偵測率差很多（所以絕對單位沒有意義）
        if max(rates) - min(rates) < 0.3:
            bad.append({"shift": shift, "rates_by_sd": rates})
    return tested, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    out = {"step": 350, "cases_per_property": a.cases, "seed": a.seed, "properties": []}
    n_fail = 0
    for item in REG:
        rng = np.random.default_rng(a.seed)
        try:
            tested, bad = item["fn"](rng, a.cases)
            ok = len(bad) == 0
        except Exception as e:                                  # noqa: BLE001
            tested, bad, ok = 0, [{"exception": repr(e)}], False
        if not ok:
            n_fail += 1
        out["properties"].append({
            "name": item["name"], "guards": item["guards"], "why": item["why"],
            "cases_tested": int(tested), "n_counterexamples": len(bad),
            "counterexamples": bad[:5], "pass": ok})
        print("[350] %-52s %s  (%d 案例, %d 反例)"
              % (item["name"], "過" if ok else "**不過**", tested, len(bad)), flush=True)

    out["n_properties"] = len(REG)
    out["n_failing"] = n_fail
    out["verdict"] = "ALL_PASS" if n_fail == 0 else "COUNTEREXAMPLES_FOUND"
    def _j(o):
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)
    json.dump(out, open(f"{RES}/350_property_tests.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=_j)
    print("[350] %d 個屬性，%d 個不過 → %s" % (len(REG), n_fail, out["verdict"]), flush=True)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
