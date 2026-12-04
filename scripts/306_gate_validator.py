#!/usr/bin/env python
"""步驟 306：閘門的「尺規驗證」—— 在門檻寫進預先註冊之前先驗證它成立。

負責人 2026-11-30 指示：設計一套系統性方法，避免同一類錯誤再犯第五次。

**這一類錯誤已經犯過五次**（誠實清單第 134、144、149、150、151 列），
而它們表面上長得不一樣，其實是同一件事：
**器材量的那個量、我拿來當真值的那個量、以及我寫下的門檻，三者並不互相成立。**

| 列 | 當時的錯 | 哪一關會抓到 |
|---|---|---|
| 134 | `ranking_score` 的雜訊尺度有 85% 來自失序項，不是界面 | V6 複合分數變異來源 |
| 144 | 融合體多了 71 個殘基，ipTM 不可比 | V5 可比性（需宣告） |
| 149 | ipSAE 對打亂序列恰好是 0、變異也是 0 → 「1 個虛無 sd」未定義 | V2 虛無非退化 |
| 150 | Chai-1 的虛無在 10/11 個標的上是多峰，sd 不是有意義的尺度 | V3 虛無形狀 |
| 151 | 用熱力學的相對耦合能去考一個幾何信心分數 | V1 量綱（需宣告） |

**V1 與 V5 只能靠書面回答**，程式抓不到 —— 所以這套系統的做法是
**強制提問**（由 `277_preflight.py` 的 C10 檢查預先註冊有沒有回答），
其餘四關（V2／V3／V4／V6）**用對照組的真實資料自動驗證**。

用法（當成函式庫用）：
    from importlib import util
    v = validate_gate(null=..., threshold_in_sd=1.0, quantum=0.01, ...)
自我檢定（用五次歷史錯誤的真實資料證明它抓得到）：
    env/protdes/bin/python -I scripts/306_gate_validator.py --selftest
"""
# preflight-env: env/protdes
import argparse
import glob
import json
import os
import sys

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"

# V2：虛無的 sd 至少要是量化階的這麼多倍，否則「幾個 sd」是在量進位
MIN_SD_OVER_QUANTUM = 3.0
# V3：排序後最大相鄰間隔 > **按 n 校正的臨界值** 才視為疑似多峰。
# 原本寫的是「> sd」，但那沒有按樣本數校正：2026-11-30 以 10 萬次模擬實測，
# **單峰常態**在 n=20 時就有 **25%** 的樣本滿足「最大間隔 > sd」，n=10 是 43%、
# n=100 是 11%。所以舊規則是一條會誤殺的規則（步驟 314 的 9 格全被它判成多峰，
# 而那些格的 sd 只有 0.0004）。改用模擬出來的 95 百分位當臨界值。
V3_Q = 0.95
# V4：門檻必須被資料裡的某個已知陽性達到
# V6：複合分數裡，與假說無關的成分佔虛無變異的上限
MAX_IRRELEVANT_VAR_SHARE = 0.50
# V7（新增，來自第 151 列的教訓）：預期效應相對於「已知可偵測效應」的下限
MIN_EFFECT_FRACTION = 0.10


_GAP_CRIT_CACHE = {}


def _gap_over_main_sd(v):
    """最大相鄰間隔 ÷ 較大那一半（以最大間隔切開）的 sd。"""
    v = np.sort(np.asarray(v, float))
    d = np.diff(v)
    if not len(d):
        return float("nan")
    i = int(np.argmax(d))
    lo, hi = v[:i + 1], v[i + 1:]
    main = lo if len(lo) >= len(hi) else hi
    if len(main) < 3:
        return float("nan")
    m = float(main.std(ddof=1))
    return float(d[i]) / m if m > 0 else float("inf")


def gap_crit(n, q=V3_Q, iters=20000, seed=0):
    """單峰常態下 **最大間隔 ÷ 主群 sd** 的第 q 百分位（模擬，可重現）。

    **為什麼不是「最大間隔 ÷ 整體 sd」**：兩群分離本身會把整體 sd 撐大，
    所以那個統計量天生沒有檢定力。2026-11-30 實測（n=20、兩群各 10 個、
    相距 6 個單位）：
      · 間隔/整體 sd：誤判 4.8%，檢定力 **0.2%**（等於沒用）
      · 間隔/主群 sd：誤判 4.8%，檢定力 **80.6%**（相距 10 時 100%）
    所以 V3 改用主群 sd。**已知的檢定力界限**：兩群相距 3 個單位時，
    n=20 下任何這類統計量都沒有檢定力（約 5%，與誤判率同級），
    這是要明說的限制，不是可以忽略的。

    臨界值隨 n 變化（n=10 約 2.2、n=20 約 2.0、n=40 約 1.8），所以**不可寫成常數**。
    """
    if n < 6:
        return float("nan")
    key = (int(n), round(float(q), 4), int(iters), int(seed))
    if key in _GAP_CRIT_CACHE:
        return _GAP_CRIT_CACHE[key]
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(int(iters)):
        r = _gap_over_main_sd(rng.standard_normal(int(n)))
        if np.isfinite(r):
            vals.append(r)
    out = float(np.quantile(vals, q)) if vals else float("nan")
    _GAP_CRIT_CACHE[key] = out
    return out


def shape(v):
    v = np.sort(np.asarray(v, float))
    sd = float(v.std(ddof=1)) if len(v) > 2 else float("nan")
    d = np.diff(v)
    i = int(np.argmax(d)) if len(d) else 0
    gap = float(d[i]) if len(d) else float("nan")
    lo, hi = v[:i + 1], v[i + 1:]
    main = lo if len(lo) >= len(hi) else hi
    msd = float(main.std(ddof=1)) if len(main) > 2 else float("nan")
    crit = gap_crit(len(v))
    ratio = (gap / msd) if (np.isfinite(gap) and np.isfinite(msd) and msd > 0) \
        else float("nan")

    # **主群變異為 0 的兩種情形必須分開**（D-024，負責人 2026-12-02 核准修）。
    # 舊版兩種都讓 ratio 變 nan、`suspected_multimodal` 回 False，
    # 於是 `shape([1,1,1,1,5,5,5,5])` 這種**完美雙峰**被判成非多峰。
    # 這不是純理論：同 seed 的 AF3 `contact_probs` 逐位元相同，
    # 而被量化很粗的指標（`iptm` 只存兩位小數）會讓多數值落在同一點上。
    #   ① 主群是一個尖峰（msd == 0）**而且** gap > 0
    #      → 分離在 sd 單位上是無限大 → **確定多峰**。
    #   ② 全部值相同（gap == 0）→ 退化，**形狀判定不適用**，
    #      交給稽核 A5 的「sd = 0」那一關擋。
    #   ③ 主群點數 ≤ 2（msd 是 nan）→ 估不出 sd → **不適用**。
    spike_with_gap = bool(np.isfinite(gap) and gap > 0
                          and np.isfinite(msd) and msd == 0)
    all_identical = bool(np.isfinite(gap) and gap == 0)
    too_few_in_main = bool(not np.isfinite(msd)) and not all_identical
    multimodal = bool((np.isfinite(ratio) and np.isfinite(crit) and ratio > crit)
                      or spike_with_gap)
    if all_identical:
        verdict, why = "不適用", "全部值相同（退化），形狀判定不適用；由 A5 的 sd = 0 擋"
    elif spike_with_gap:
        verdict, why = "是", "主群是單一尖峰（主群 sd = 0）而且有正的間隔 → 分離無限大"
    elif not np.isfinite(crit):
        # n < 6 先判，順序與公用版 postflight 一致 —— n 太小時「沒有檢定力」
        # 才是該告訴讀者的理由，「主群估不出 sd」只是它的後果。
        verdict, why = "不適用", "n < 6，臨界值未定義"
    elif too_few_in_main:
        # n ≥ 6 時主群 ≥ ⌈n/2⌉ ≥ 3，所以這一支走不到；留著只是萬一
        # 將來把 n < 6 的規則放寬，不要靜靜地算出 NaN。
        verdict, why = "不適用", "主群點數 ≤ 2，估不出 sd"
    else:
        verdict = "是" if multimodal else "否"
        why = "間隔／主群 sd = %.4f，臨界值 %.4f" % (ratio, crit)
    return {"n": int(len(v)), "sd": sd, "max_gap": gap,
            "gap_over_sd": ((gap / sd) if (np.isfinite(gap) and sd > 0)
                            else float("nan")),
            "gap_over_main_sd": ratio, "gap_crit_95": crit,
            "main_n": int(len(main)), "main_sd": msd,
            "power_note": ("相距 < 約 4 個主群 sd 的兩群，在 n ≤ 20 時"
                           "本檢定沒有檢定力"),
            # 三態判定（新增）：舊的布林欄位保留，但尖峰＋間隔的情形現在回 True
            "shape_verdict": verdict, "shape_verdict_why": why,
            "degenerate_all_identical": all_identical,
            "spike_main_cluster": spike_with_gap,
            "suspected_multimodal": multimodal}


def validate_gate(name, null, quantum=None, threshold_in_sd=None,
                  positive=None, known_detectable_effect=None,
                  expected_effect=None, components=None,
                  same_physical_quantity=None, comparable_constructs=None):
    """對一個「以虛無 sd 為尺」的門檻做尺規驗證。

    null                   虛無／陰性對照的逐樣本值（必填）
    quantum                指標的量化階（例如小數兩位 → 0.01），沒有就傳 None
    threshold_in_sd        門檻寫成「幾個虛無 sd」
    positive               已知應該通過的陽性對照的逐樣本值
    known_detectable_effect 同一批資料裡「模型確定分得出」的效應大小（例如真實 vs 打亂）
    expected_effect        本次預期要偵測的效應大小
    components             dict：複合分數的各成分逐樣本值（例如 {'界面項':…,'失序項':…}）
    same_physical_quantity bool：器材量的量與真值的量是否同一種物理量（**書面宣告**）
    comparable_constructs  bool：被比較的兩個構築在長度／鏈數／組成上是否可比（**書面宣告**）
    """
    out = {"gate": name, "checks": {}, "blocking": []}
    nl = np.asarray(null, float)
    s = shape(nl)
    out["null"] = s

    # V1 量綱（書面宣告）
    out["checks"]["V1_same_physical_quantity"] = {
        "declared": same_physical_quantity,
        "pass": bool(same_physical_quantity) if same_physical_quantity is not None
        else None,
        "why": ("器材聲稱量的量與真值的量必須是同一種物理量。"
                "第 151 列：拿熱力學耦合能考幾何信心分數。")}
    if same_physical_quantity is False:
        out["blocking"].append("V1：量綱不同 —— 這不能當門檻，只能當相關性問題")
    if same_physical_quantity is None:
        out["blocking"].append("V1：**未宣告** —— 預先註冊必須寫明這一條")

    # V2 虛無非退化
    ok2 = bool(np.isfinite(s["sd"]) and s["sd"] > 0)
    q = None
    if quantum:
        q = float(quantum) / np.sqrt(12.0)
        # **必須包 bool()**：`s["sd"] > MIN_SD_OVER_QUANTUM * q` 回 np.bool_，
        # 而 np.False_ `is False` 為假 —— 用 `v.get("pass") is False` 數不過關的
        # 消費端（203／210／211／212／213／214／216）會把它**兩邊都不算**，
        # 不過關的項目就被靜靜漏掉。而且 np.bool_ 不能 JSON 序列化，
        # 搭配 `default=float` 會把 false 寫成 0.0。
        # 2026-12-04 由 scripts/350_property_tests.py 的
        # `gate_pass_fields_are_python_bool` 找到，當時已污染
        # results/306_gate_validator_selftest.json 的兩處 V2。
        ok2 = bool(ok2 and s["sd"] > MIN_SD_OVER_QUANTUM * q)
    out["checks"]["V2_null_not_degenerate"] = {
        "null_sd": s["sd"], "quantisation_sd": q,
        "min_required": (MIN_SD_OVER_QUANTUM * q) if q else 0.0, "pass": ok2,
        "why": "虛無 sd 為零或只有進位大小時，「幾個 sd」未定義或在量進位（第 149 列）"}
    if not ok2:
        out["blocking"].append("V2：虛無分布退化 —— 換一個不以虛無 sd 為分母的尺")

    # V3 虛無形狀
    ok3 = not s["suspected_multimodal"]
    out["checks"]["V3_null_unimodal"] = {
        "max_gap": s["max_gap"], "sd": s["sd"], "main_sd": s["main_sd"],
        "sd_inflation": (s["sd"] / s["main_sd"]
                         if s["main_sd"] and np.isfinite(s["main_sd"])
                         else float("nan")),
        "pass": ok3,
        "why": "多峰的虛無讓 sd 不是有意義的尺度（第 150 列）；不一定要擋，但偏誤方向要寫明"}
    if not ok3:
        out["blocking"].append(
            "V3：虛無疑似多峰（sd 膨脹 %.1f 倍）—— 門檻偏寬鬆，"
            "結論方向要據此說明" % out["checks"]["V3_null_unimodal"]["sd_inflation"])

    # V4 可達性
    if positive is not None and threshold_in_sd is not None and s["sd"] > 0:
        pv = np.asarray(positive, float)
        reach = float(abs(pv.mean() - nl.mean()) / s["sd"])
        ok4 = reach >= threshold_in_sd
        out["checks"]["V4_reachable"] = {
            "positive_control_in_sd": reach, "threshold_in_sd": threshold_in_sd,
            "pass": ok4,
            "why": ("門檻必須被資料裡某個已知陽性達到，否則不可達。"
                    "**這個陽性對照不能是被閘門判定的那個量本身** —— "
                    "否則就是用結果證明門檻可達，循環論證。"
                    "要用另一個已知為真的對比（例如真實序列 vs 打亂序列）。")}
        if not ok4:
            out["blocking"].append("V4：已知陽性對照只有 %.2f 個 sd，達不到門檻 %.2f"
                                   % (reach, threshold_in_sd))
    else:
        out["checks"]["V4_reachable"] = {"pass": None,
                                         "why": "沒有提供陽性對照，無法驗證可達性"}
        out["blocking"].append("V4：**沒有陽性對照** —— 無法證明門檻可達")

    # V5 可比性（書面宣告）
    out["checks"]["V5_comparable_constructs"] = {
        "declared": comparable_constructs,
        "pass": bool(comparable_constructs) if comparable_constructs is not None
        else None,
        "why": "長度／鏈數／組成改變時，許多指標會機械性移動（第 144 列）"}
    if comparable_constructs is False:
        out["blocking"].append("V5：構築不可比 —— 要換長度不變的指標")
    if comparable_constructs is None:
        out["blocking"].append("V5：**未宣告** —— 預先註冊必須寫明這一條")

    # V6 複合分數的變異來源
    if components:
        tot = float(nl.var(ddof=1))
        shares = {}
        for k, v in components.items():
            shares[k] = (float(np.asarray(v, float).var(ddof=1)) / tot
                         if tot > 0 else float("nan"))
        worst = max(shares.items(), key=lambda kv: kv[1]) if shares else (None, 0)
        ok6 = bool(worst[1] <= MAX_IRRELEVANT_VAR_SHARE)
        out["checks"]["V6_composite_variance"] = {
            "share_of_null_variance": shares, "dominant": worst[0],
            "max_allowed": MAX_IRRELEVANT_VAR_SHARE, "pass": ok6,
            "why": "複合分數在對照組裡可能主要在量另一件事（第 134 列）"}
        if not ok6:
            out["blocking"].append(
                "V6：成分「%s」佔虛無變異 %.0f%% —— 這個分數在對照組裡主要在量它"
                % (worst[0], 100 * worst[1]))
    else:
        out["checks"]["V6_composite_variance"] = {
            "pass": None, "why": "不是複合分數，或沒有提供成分"}

    # V7 尺度對比
    if known_detectable_effect and expected_effect:
        frac = float(abs(expected_effect) / abs(known_detectable_effect))
        ok7 = frac >= MIN_EFFECT_FRACTION
        out["checks"]["V7_effect_scale"] = {
            "expected_effect": expected_effect,
            "known_detectable_effect": known_detectable_effect,
            "fraction": frac, "min_fraction": MIN_EFFECT_FRACTION, "pass": ok7,
            "why": ("預期效應相對於同批資料「已知可偵測效應」太小時，"
                    "閘門從設計上就沒有檢定力（第 151 列）")}
        if not ok7:
            out["blocking"].append(
                "V7：預期效應只有已知可偵測效應的 %.1f%% —— 閘門先天無檢定力" % (100 * frac))
    else:
        out["checks"]["V7_effect_scale"] = {"pass": None,
                                            "why": "沒有提供尺度對比的兩個數字"}
        out["blocking"].append("V7：**沒有提供尺度對比** —— 無法判斷閘門有沒有檢定力")

    out["verdict"] = "GATE_OK" if not out["blocking"] else "GATE_NOT_VALIDATED"
    return out


# --------------------------------------------------------------------------
# 自我檢定：用五次歷史錯誤的**真實資料**證明這套驗證抓得到
# --------------------------------------------------------------------------
def af3_vals(root, t, b, key):
    ds = [d for d in glob.glob(f"{root}/{t}__{b}/*") if os.path.isdir(d)]
    ds = sorted(ds, key=os.path.getmtime, reverse=True)
    for d in ds:
        fs = sorted(glob.glob(f"{d}/seed-*_sample-*/*_summary_confidences.json"))
        if len(fs) >= 20:
            out = []
            for f in fs:
                try:
                    out.append(float(json.load(open(f))[key]))
                except (OSError, ValueError, KeyError):
                    pass
            return np.array(out)
    return np.array([])


def chai_vals(root, t, b):
    out = []
    for f in glob.glob(f"{root}/{t}__{b}/scores.model_idx_*.npz"):
        try:
            out.append(float(np.asarray(np.load(f)["iptm"]).ravel()[0]))
        except (OSError, ValueError, KeyError):
            pass
    return np.array(out)


# D-024 的常駐檢定：主群變異為 0 的三種情形（負責人 2026-12-02 核准修）。
# 舊版把前兩種都判成「非多峰」，於是 `[1,1,1,1,5,5,5,5]` 這種完美雙峰被漏掉。
SHAPE_CASES = [
    ("完美雙峰：主群尖峰＋間隔", [1, 1, 1, 1, 5, 5, 5, 5], "是"),
    ("全部值相同（退化）", [3] * 8, "不適用"),
    ("主群尖峰＋微小間隔（量化資料的形狀）", [1] * 7 + [1.0001], "是"),
    ("乾淨單峰", [0.1, 0.2, 0.25, 0.3, 0.31, 0.35, 0.4, 0.42, 0.5, 0.55], "否"),
    ("n < 6", [1, 2, 3], "不適用"),
]


def selftest_shape():
    """回傳 (失敗數, 總數)。三態判定的正反對照。"""
    bad = 0
    print("--- shape() 的零變異情形（D-024）---")
    for title, v, want in SHAPE_CASES:
        r = shape(v)
        ok = (r["shape_verdict"] == want)
        if not ok:
            bad += 1
        print("%s %-38s 判「%s」（預期「%s」）｜主群sd %s｜間隔 %s"
              % ("  ok " if ok else "FAIL", title, r["shape_verdict"], want,
                 r["main_sd"], r["max_gap"]))
    # **量化資料會被判「是」，而那是刻意的**：粗量化的指標本來就不該用 sd 當尺度，
    # 讓守門逼作者寫出這件事是對的（步驟 323 當初是靠人工察覺的）。
    print("     註：第 3 列示範量化資料會判「是」—— 刻意如此，"
          "因為粗量化的 sd 本來就不是可用的尺度（V2 也會獨立擋）")
    return bad, len(SHAPE_CASES)


def selftest():
    AF3 = "/var/tmp/af3_290/out"
    rows = []
    n_shape_bad, n_shape_tot = selftest_shape()

    # 第 134 列：ranking_score 的雜訊尺度（複合分數）
    rs = af3_vals(AF3, "MAFG", "CTRLNEG_scram", "ranking_score")
    ip = af3_vals(AF3, "MAFG", "CTRLNEG_scram", "iptm")
    pt = af3_vals(AF3, "MAFG", "CTRLNEG_scram", "ptm")
    fd = af3_vals(AF3, "MAFG", "CTRLNEG_scram", "fraction_disordered")
    nat = af3_vals(AF3, "MAFG", "CTRLPOS_NRF2", "ranking_score")
    d1 = af3_vals(AF3, "MAFG", "D1_best", "ranking_score")
    if len(rs) and len(fd):
        # **陽性對照刻意不用 `nat`**（那是 A1 要判的量，用它驗可達性是循環論證）。
        # 改用 `D1_best` vs 打亂 —— 那是「已知有界面」的獨立對比。
        v = validate_gate(
            "第134列：AF3 的 A1 用 ranking_score 當尺", null=rs, quantum=0.01,
            threshold_in_sd=2.0, positive=(d1 if len(d1) else None),
            components={"界面項(0.8ipTM+0.2pTM)": 0.8 * ip + 0.2 * pt,
                        "失序項(0.5fd)": 0.5 * fd},
            same_physical_quantity=True, comparable_constructs=True,
            known_detectable_effect=(float(d1.mean() - rs.mean())
                                     if len(d1) else None),
            expected_effect=float(nat.mean() - rs.mean()))
        rows.append(v)

    # 第 149 列：ipSAE 的虛無恰好是 0
    try:
        ipsae = None
        import pandas as pd
        p = f"{RES}/304_ipsae.csv"
        if os.path.exists(p):
            d = pd.read_csv(p)
            r = d[(d.target == "MAFG") & (d.binder == "CTRLNEG_scram")]
            if len(r):
                m, sd = float(r.ipsae_c10_mean.iloc[0]), float(r.ipsae_c10_sd.iloc[0])
                ipsae = np.full(20, m) + (np.random.default_rng(0).normal(0, sd, 20)
                                          if sd > 0 else 0.0)
        if ipsae is not None:
            a = d[(d.target == "MAFG") & (d.binder == "D1_best")]
            pos = np.full(20, float(a.ipsae_c10_mean.iloc[0]))
            rows.append(validate_gate(
                "第149列：ipSAE 用「1 個虛無 sd」當門檻", null=ipsae, quantum=None,
                threshold_in_sd=1.0, positive=pos,
                same_physical_quantity=True, comparable_constructs=True,
                known_detectable_effect=float(pos.mean() - ipsae.mean()),
                expected_effect=0.0059))
    except ImportError:
        pass

    # 第 150 列：Chai-1 的虛無多峰
    cv = chai_vals(f"{RES}/150_chai_mut", "MAFG", "CTRLNEG_scram")
    cp = chai_vals(f"{RES}/150_chai_mut", "MAFG", "CTRLPOS_NRF2")
    # 保留端的 z≥2 判的是候選，所以用天然 NRF2 當陽性對照不循環
    if len(cv) and len(cp):
        rows.append(validate_gate(
            "第150列：Chai-1 的保留端 z ≥ 2 門檻", null=cv, quantum=None,
            threshold_in_sd=2.0, positive=cp,
            same_physical_quantity=True, comparable_constructs=True,
            known_detectable_effect=float(cp.mean() - cv.mean()),
            expected_effect=float(cp.mean() - cv.mean())))

    # 第 151 列：拿熱力學考幾何信心（量綱不同 ＋ 尺度過小）
    ipn = af3_vals(AF3, "MAFG", "CTRLNEG_scram", "iptm")
    ipd = af3_vals(AF3, "MAFG", "D1_best", "iptm")
    if len(ipn) and len(ipd):
        rows.append(validate_gate(
            "第151列：用 iptm 判「4.6 kcal/mol 的破壞」", null=ipn, quantum=0.01,
            threshold_in_sd=1.0, positive=ipd,
            same_physical_quantity=False,     # ← 這就是當時沒問的那一句
            comparable_constructs=True,
            known_detectable_effect=float(ipd.mean() - ipn.mean()),
            expected_effect=0.0030))

    print("=" * 78)
    print("尺規驗證的自我檢定：拿歷史上真的犯過的錯，看這套檢查抓不抓得到")
    print("=" * 78)
    caught = 0
    for v in rows:
        print("\n### %s" % v["gate"])
        print("    判定：%s" % v["verdict"])
        for b in v["blocking"]:
            print("    擋下：%s" % b)
        if v["verdict"] == "GATE_NOT_VALIDATED":
            caught += 1
    print("\n%d/%d 個歷史錯誤被擋下。" % (caught, len(rows)))
    def _json_default(o):
        """bool 必須寫成 bool。舊版用 `default=float` 會把 np.False_ 寫成 0.0。"""
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return float(o)

    json.dump(rows, open(f"{RES}/306_gate_validator_selftest.json", "w", encoding="utf-8"),
              indent=2, ensure_ascii=False, default=_json_default)
    print("寫出 results/306_gate_validator_selftest.json")
    return 0 if caught == len(rows) else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    print(__doc__)
    return 0


if __name__ == "__main__":
    sys.exit(main())
