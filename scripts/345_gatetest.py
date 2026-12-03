#!/usr/bin/env python
"""步驟 345 的 G7：用合成資料把 G1–G6 與 V7 各打下來一次，並確認富集函式抓得到植入的效應。

預先註冊：results/345_PREREGISTRATION.md。沒有全部打下來 ＝ 閘門是裝飾品，結果不得採用。
用法：env/tonsilmcl/bin/python -I scripts/345_gatetest.py   （退出碼 0 ＝ 全部如預期）
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


G = _load("g345", "345_gates.py")
results = []


def expect(name, got, want):
    ok = got == want
    results.append((name, ok))
    print(("  過  " if ok else "  **錯** ") + f"{name}: 得到 {got}，預期 {want}")


# ---- 每道閘門：一個該過、一個該擋
expect("G1 原值過", G.g1(2572, 3845)["pass"], True)
expect("G1 新生偏 3% 擋", G.g1(int(2572 * 1.03), 3845)["pass"], False)
expect("G1 斷裂偏 −3% 擋", G.g1(2572, int(3845 * 0.97))["pass"], False)
expect("G2 0.95 過", G.g2(0.95)["pass"], True)
expect("G2 0.5 擋", G.g2(0.5)["pass"], False)
expect("G3 完全重現過", G.g3(0.9999, 0.0)["pass"], True)
expect("G3 Spearman 0.99 擋", G.g3(0.99, 0.0)["pass"], False)
expect("G3 SLC7A11 差 0.01 擋", G.g3(0.9999, 0.01)["pass"], False)
expect("G4 誤判 0.1／0.1 過", G.g4(0.1, 0.1)["pass"], True)
expect("G4 naive→記憶 0.4 擋", G.g4(0.4, 0.1)["pass"], False)
expect("G4 記憶→naive 0.4 擋", G.g4(0.1, 0.4)["pass"], False)
expect("G5 0.8 過", G.g5(0.8)["pass"], True)
expect("G5 0.3 擋", G.g5(0.3)["pass"], False)
expect("G6 D 臂完全沒動 擋", G.g6(0.95, 0.95, 0.30, 0.30)["pass"], False)
expect("G6 D 臂 S 掉很多 過", G.g6(0.5, 0.95, 0.30, 0.30)["pass"], True)
expect("G6 D 臂超額變一倍 過", G.g6(0.95, 0.95, 0.60, 0.30)["pass"], True)
expect("V7 雜訊小 過", G.v7(0.31, 0.30)["pass"], True)
expect("V7 雜訊大 擋", G.v7(0.10, 0.30)["pass"], False)
expect("判定：無檢定力時不得說維持", G.family_verdict(0.3, 0.001, 0.3, False), "無檢定力")
expect("判定：有檢定力時維持", G.family_verdict(0.3, 0.001, 0.3, True), "維持")
expect("判定：不顯著就是消失", G.family_verdict(0.3, 0.2, 0.3, True), "消失")
expect("判定：減弱", G.family_verdict(0.1, 0.001, 0.3, True), "減弱")
expect("殘差判定 0.3 → 大幅改變", G.resid_verdict(0.3), "大幅改變")
expect("窗口判定：期望 0.05 不維持", G.window_verdict(0.05, 4.0), "不維持")

# ---- 富集函式：植入效應抓得到、純雜訊抓不到（GC 混淆要被校正掉）
R = _load("r345", "345_rewiring_arms.py")
rng = np.random.default_rng(1)
n = 6000
pids = np.arange(n)
gc = pd.Series(rng.uniform(0.3, 0.7, n), index=pids)
# 新生機率隨 GC 上升（混淆）；motif X 偏好高 GC 但本身無效應；motif Y 有真效應
p_g = 0.2 + 0.6 * (gc.values - 0.3) / 0.4
X = rng.random(n) < (0.1 + 0.6 * (gc.values - 0.3) / 0.4)
Y = rng.random(n) < 0.15
p_g = np.where(Y, np.minimum(0.95, p_g * 1.6), p_g)
y = rng.random(n) < p_g
H = pd.DataFrame({"X_GC_ONLY": X, "Y_REAL": Y, "Z_NULL": rng.random(n) < 0.15}, index=pids)
T, _, _ = R.enrich(set(pids[y]), set(pids[~y]), H, gc, list(H.columns))
T = T.set_index("tf")
print(T[["n", "obs", "exp", "enr", "padj_up"]].round(4).to_string())
expect("富集：植入的 Y 判顯著", bool(T.loc["Y_REAL", "padj_up"] < 0.05), True)
expect("富集：只跟 GC 走的 X 不顯著（GC 校正有效）", bool(T.loc["X_GC_ONLY", "padj_up"] < 0.05), False)
expect("富集：純雜訊 Z 不顯著", bool(T.loc["Z_NULL", "padj_up"] < 0.05), False)

bad = [n for n, ok in results if not ok]
print(f"\n{len(results) - len(bad)}/{len(results)} 如預期")
sys.exit(1 if bad else 0)
