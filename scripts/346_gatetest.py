#!/usr/bin/env python
"""步驟 346 的 H5：用合成資料把 H1–H4 各打下來一次，並確認分數在植入的樣本上給出對的位置。

預先註冊：results/346_PREREGISTRATION.md。退出碼 0 ＝ 全部如預期。
"""
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m346", os.path.join(HERE, "346_modality_position.py"))
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
results = []


def expect(name, got, want):
    ok = got == want
    results.append(ok)
    print(("  過  " if ok else "  **錯** ") + f"{name}: 得到 {got}，預期 {want}")


rng = np.random.default_rng(0)
P = 3000
base = rng.gamma(2.0, 50.0, P)
eff = np.zeros(P)
eff[:300] = 1.0          # 記憶上調
eff[300:600] = -1.0      # naive 上調


def sample(pos, depth=2e6, noise=0.05):
    """pos=0 像 naive、1 像記憶；在 log 尺上內插。"""
    mu = base * np.exp(np.log(2) * eff * (pos - 0.5)) * np.exp(rng.normal(0, noise, P))
    return rng.poisson(mu / mu.sum() * depth).astype(float)


allowed = np.ones(P, bool)
tr_n = [sample(0) for _ in range(5)]
tr_m = [sample(1) for _ in range(5)]
up, dn = M.select_features(tr_n, tr_m, 300, allowed)
expect("特徵：記憶上調多數落在植入區", bool(np.mean(up < 300) > 0.9), True)
expect("特徵：naive 上調多數落在植入區", bool(np.mean((dn >= 300) & (dn < 600)) > 0.9), True)
rn, rm = sum(tr_n), sum(tr_m)
t_mem = M.t_of(sample(1), rn, rm, up, dn)
t_nai = M.t_of(sample(0), rn, rm, up, dn)
t_mid = M.t_of(sample(0.5), rn, rm, up, dn)
print(f"  t：記憶樣 {t_mem:.3f}、naive 樣 {t_nai:.3f}、中間 {t_mid:.3f}")
expect("植入的記憶樣 t ≥ 0.7", M.category(t_mem), "記憶側")
expect("植入的 naive 樣 t ≤ 0.3", M.category(t_nai), "naive 側")
expect("植入的中間樣判中間", M.category(t_mid), "中間")
# 虛無：兩類其實沒有差 → 選出的特徵是雜訊，保留者分不開 → H1 必須擋
null_n = [sample(0.5) for _ in range(5)]
null_m = [sample(0.5) for _ in range(5)]
u0, d0 = M.select_features(null_n, null_m, 300, allowed)
gaps = []
for _ in range(6):
    if len(u0) == 0 or len(d0) == 0:
        gaps.append(np.nan)
        continue
    gaps.append(M.t_of(sample(0.5), sum(null_n), sum(null_m), u0, d0) - M.t_of(sample(0.5), sum(null_n), sum(null_m), u0, d0))
expect("H1：虛無資料擋下", M.h1(gaps)["pass"], False)
expect("H1：真訊號放行", M.h1([t_mem - t_nai] * 6)["pass"], True)
expect("H1：一折太低擋下", M.h1([0.9, 0.9, 0.9, 0.9, 0.9, 0.3])["pass"], False)
expect("H2：活化像記憶擋下", M.h2([0.8, 0.7, 0.9])["pass"], False)
expect("H2：活化像 naive 放行", M.h2([0.1, 0.2, 0.0])["pass"], True)
expect("H3：檢體內記憶組 0.2 擋下", M.h3(0.2)["pass"], False)
expect("H3：檢體內記憶組 0.9 放行", M.h3(0.9)["pass"], True)
expect("H4：留一染色體跨類別擋下", M.h4([0.75, 0.72, 0.65])["pass"], False)
expect("H4：同一類別放行", M.h4([0.75, 0.8, 0.9])["pass"], True)
print(f"\n{sum(results)}/{len(results)} 如預期")
sys.exit(0 if all(results) else 1)
