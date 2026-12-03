#!/usr/bin/env python
"""步驟 347 的 L5：用合成資料讓判定與 L1、L3 各打下來一次，並核對座標轉換、重疊與分箱的實作。

預先註冊：results/347_PREREGISTRATION.md。退出碼 0 ＝ 全部如預期。
"""
import gzip
import importlib.util
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m347", os.path.join(HERE, "347_activation_control.py"))
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
results = []


def expect(name, got, want):
    ok = got == want
    results.append(ok)
    print(("  過  " if ok else "  **錯** ") + f"{name}: 得到 {got}，預期 {want}")


rng = np.random.default_rng(0)


def synth(plant, n=8000):
    """條目：GC 影響基準新生率；AP-1 超額植在指定層。"""
    g = rng.uniform(0.3, 0.7, n)
    strat = rng.choice(["UP", "NOTUP", "AMBIG"], n, p=[0.2, 0.45, 0.35])
    ap1 = rng.random(n) < 0.25
    p = 0.25 + 0.4 * (g - 0.3)
    if plant == "UP":
        p = np.where(ap1 & (strat == "UP"), p + 0.40, p)
    elif plant == "ALL":
        p = np.where(ap1, p + 0.15, p)
    y = (rng.random(n) < np.clip(p, 0, 1)).astype(float)
    return y, g, ap1, strat


for plant, want in (("UP", "活化可解釋"), ("ALL", "超出活化")):
    y, g, ap1, st = synth(plant)
    allr = M.family_enr(y, g, ap1)
    nt = M.family_enr(y[st == "NOTUP"], g[st == "NOTUP"], ap1[st == "NOTUP"])
    up = M.family_enr(y[st == "UP"], g[st == "UP"], ap1[st == "UP"])
    nr = M.null_rk(y, g, ap1, st == "NOTUP", allr["excess"], rng, 100)
    v = M.verdict(allr["excess"], nt, up, float(np.percentile(nr, 2.5)))
    print(f"  植在 {plant}：全部超額 {allr['excess']:.3f}、NOTUP {nt['excess']:.3f}、UP {up['excess']:.3f}、"
          f"虛無 Rk 中位數 {np.median(nr):.2f}")
    expect(f"判定（植在 {plant}）", v, want)
    expect(f"虛無 Rk 在 1 附近（植在 {plant}）", bool(0.6 < np.median(nr) < 1.4), True)
y, g, ap1, st = synth("ALL", n=1500)
small = M.family_enr(y[st == "NOTUP"][:200], g[st == "NOTUP"][:200], ap1[st == "NOTUP"][:200])
expect("NOTUP 條目太少 → 無檢定力", M.verdict(0.2, small, small, 0.5), "無檢定力")

expect("L1：重疊率低擋下", M.l1(0.3, 0.01)["pass"], False)
expect("L1：平移對照一樣高擋下", M.l1(0.7, 0.3)["pass"], False)
expect("L1：正常放行", M.l1(0.7, 0.05)["pass"], True)
expect("L3：AP-1 比例沒差擋下", M.l3(1.0, 4.0)["pass"], False)
expect("L3：刺激無效擋下", M.l3(2.0, 1.0)["pass"], False)
expect("L3：正常放行", M.l3(1.6, 4.0)["pass"], True)

# chain：t 鏈 chr1:1000-1100 → q chr1:5000-5100（+），以及 chr2 負股
chain = ("chain 100 chr1 10000 + 1000 1100 chr1 20000 + 5000 5100 1\n50 10 10\n40\n\n"
         "chain 50 chr2 10000 + 0 100 chr2 1000 - 0 100 2\n100\n\n")
with tempfile.NamedTemporaryFile("wb", suffix=".gz", delete=False) as f:
    f.write(gzip.compress(chain.encode()))
ch = M.parse_chain(f.name)
os.unlink(f.name)
c, p = M.lift_points(ch, np.array(["chr1", "chr1", "chr1", "chr2", "chr3"]), np.array([1010, 1055, 1070, 10, 5]))
expect("chain：第一塊內", (c[0], int(p[0])), ("chr1", 5010))
expect("chain：缺口內轉不過", int(p[1]), -1)
expect("chain：第二塊內（兩邊都跳 10）", (c[2], int(p[2])), ("chr1", 5070))
expect("chain：負股", (c[3], int(p[3])), ("chr2", 989))
expect("chain：沒有鏈轉不過", int(p[4]), -1)

atlas = pd.DataFrame({"chrom": ["chr1", "chr1", "chr1"], "start": [100, 1000, 2000], "end": [200, 1100, 2100],
                      "pid": [0, 1, 2]})
cc, aa = M.overlap_map(atlas, np.array(["chr1"] * 4), np.array([340, 450, 1349, 1800]), win=250)
expect("重疊：±250 邊界（半開區間）", sorted(zip(cc.tolist(), aa.tolist())), [(0, 0), (2, 1), (3, 2)])
expect("分箱邊界", M.dose_bin([-1, -0.5, 0, 0.5, 1, 1.5, 2]).tolist(), [0, 1, 1, 2, 3, 3, 4])
s = M.stratum(np.array([1.5, 1.5, -0.1, 0.5, 2.0]), np.array([True, False, False, True, True]),
              np.array([True, True, True, True, False]))
expect("分層", s.tolist(), ["UP", "AMBIG", "NOTUP", "AMBIG", "NOCOV"])

# ---- 347b：互相重疊、標籤精確度、L1／L1b
spec_b = importlib.util.spec_from_file_location("m347b", os.path.join(HERE, "347b_activation_control.py"))
MB = importlib.util.module_from_spec(spec_b)
spec_b.loader.exec_module(MB)
atl = pd.DataFrame({"chrom": ["chr1"] * 3, "start": [1000, 3000, 5000], "end": [1400, 3400, 5100], "pid": [0, 1, 2]})
cc, aa = MB.recip_pairs(atl, np.array(["chr1"] * 4), np.array([1100, 3350, 4000, 4990]), np.array([1500, 3800, 5200, 5110]))
# 1100-1500 與 1000-1400：重疊 300 ≥ 200 且 ≥ 200 → 對；3350-3800 與 3000-3400：重疊 50 → 不對；
# 4000-5200 與 5000-5100：重疊 100 ≥ 50 但 < 600 → 不對；4990-5110 與 5000-5100：重疊 100 ≥ 50 且 ≥ 60 → 對
expect("互相重疊 ≥ 50%", sorted(zip(cc.tolist(), aa.tolist())), [(0, 0), (3, 2)])
cc2, _ = MB.recip_pairs(atl, np.array(["chr1"] * 4), np.array([1100, 3350, 4000, 4990]), np.array([1500, 3800, 5200, 5110]),
                        shift=50000)
expect("互相重疊：平移後沒有對應", len(cc2), 0)
expect("精確度：沒有偶然覆蓋 → 1", round(MB.precision(0.4, 0.0), 6), 1.0)
expect("精確度：偶然覆蓋與實際一樣 → 低", bool(MB.precision(0.4, 0.4) < 0.5), True)
expect("L1b：0.383／0.125 的算式", round(MB.precision(0.383, 0.125), 3), round((0.383 - 0.125 * 0.617) / 0.383, 3))
expect("L1b：偶然覆蓋高擋下（精確度 0.55）", MB.l1b(0.4, 0.3)["pass"], False)
expect("L1b：中點 ±250 規則的實測閘門量（0.724）會過", MB.l1b(0.615, 0.441)["pass"], True)
expect("L1（347b）：比例 3 倍以下擋下", MB.l1(0.6, 0.25)["pass"], False)
expect("L1（347b）：正常放行", MB.l1(0.7, 0.15)["pass"], True)
print(f"\n{sum(results)}/{len(results)} 如預期")
sys.exit(0 if all(results) else 1)
