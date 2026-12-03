#!/usr/bin/env python
"""步驟 343 的閘門可失敗性實測（預先註冊的 G5）。**零 GPU、不碰真資料的結論。**

為什麼要有：閘門沒有被實際打下來過，就無法區分「它守住了」與「它根本不會響」。
本專案已經有過「篩選永遠放行」與「對照用錯視窗而通過」的實例，後者就發生在
本步驟的 G4（第一版要求重疊剛好 40 殘基，而晶體的 NRF2 鏈 C 端少 2 個殘基，
於是挑了位移 6 個殘基的視窗、同一性 0.200，卻判「過」）。

六個情境：
  1  G1 打下來：把標籤打亂 → AUC 的 CI 含 0.50
  2  G1 放行：植入完美可分的分數 → CI 下界 > 0.50（證明它不是永遠失敗）
  3  G2 的規則本身不可達：隨機重排是自身虛無的**典型**抽樣，
     要求它落在第 5 百分位以下，長期只會過約 5% —— 用 200 次獨立重排量出來
  4  G3 打下來：配對數不足、以及 KD 表覆蓋率 < 1.0（植入非標準殘基）
  5  G4 打下來：把晶體鏈換成重排序列 → 低於自身虛無第 95 百分位
  6  G4 因為「視窗對不上」而不算對照：餵一條不含該視窗的鏈 → usable = False

用法：env/protdes/bin/python -I scripts/343_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
import random
import sys

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"


def _load(name, path):
    sp = _u.spec_from_file_location(name, path)
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = name
    sys.argv = [name]
    sp.loader.exec_module(m)
    return m


M = _load("_m343", f"{BASE}/scripts/343_core_quality.py")
APOS = [1, 8, 15, 22, 29, 36]
NAT = "NIVELEQDLDHLKDEKEKLLKEKGENDKSLHLLKKQLSTL"
rows = []


def rec(name, want, got, detail):
    ok = (want == got)
    rows.append((ok, name, want, got, detail))
    print("  %s %-44s 期望 %-6s 實得 %-6s %s"
          % ("ok  " if ok else "FAIL", name, want, got, detail))


def main():
    print("=== 步驟 343 閘門可失敗性實測 ===")
    rng = np.random.default_rng(0)

    # 1／2 G1：標籤打亂 vs 完美可分
    y = np.array([1] * 180 + [0] * 420)
    perfect = np.concatenate([rng.normal(3, 0.5, 180), rng.normal(0, 0.5, 420)])
    lo, hi, _ = M.M307.auc_ci(y, perfect, b=2000, seed=0)
    rec("G1 植入完美可分的分數", "過", "過" if lo > 0.50 else "不過",
        "AUC CI %.4f–%.4f" % (lo, hi))
    shuf = perfect.copy()
    rng.shuffle(shuf)
    lo2, hi2, _ = M.M307.auc_ci(y, shuf, b=2000, seed=0)
    rec("G1 標籤與分數打亂", "不過", "過" if lo2 > 0.50 else "不過",
        "AUC CI %.4f–%.4f" % (lo2, hi2))

    # 3 G2 的規則不可達：隨機重排落在自身虛無哪裡
    hits, pcts = 0, []
    for s in range(200):
        r = random.Random(1000 + s)
        l = list(NAT)
        r.shuffle(l)
        sc = "".join(l)
        nulls = M.shuffle_null(sc, APOS, n=400, seed=0)
        v = M.cq(sc, APOS)
        pcts.append(M.pct_of(v, nulls))
        if v < np.percentile(nulls, 5):
            hits += 1
    rate = 100.0 * hits / 200
    rec("G2 的規則對隨機重排是不可達門檻", "是",
        "是" if rate <= 12.0 else "否",
        "200 次獨立重排只有 %.1f%% 落在第 5 百分位以下（中位百分位 %.0f%%）"
        % (rate, np.median(pcts)))

    # 4 G3：配對數與覆蓋率
    rec("G3 配對數不足", "不過", "過" if 120 >= M.MIN_PAIRS else "不過",
        "n = 120 < %d" % M.MIN_PAIRS)
    bad = NAT[:-1] + "X"
    rec("G3 覆蓋率 < 1.0（植入非標準殘基）", "不過",
        "過" if M.kd_coverage(bad) == 1.0 else "不過",
        "覆蓋率 %.4f" % M.kd_coverage(bad))

    # 5 G4：晶體鏈換成重排
    r = random.Random(7)
    l = list(NAT)
    r.shuffle(l)
    sc = "".join(l)
    nulls = M.shuffle_null(sc, APOS, n=400, seed=0)
    good = M.cq(sc, APOS) > np.percentile(nulls, 95)
    rec("G4 晶體鏈換成重排序列", "不過", "過" if good else "不過",
        "CQ %.3f vs p95 %.3f" % (M.cq(sc, APOS), np.percentile(nulls, 95)))

    # 6 G4：視窗對不上就不算對照
    unrelated = "MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRGSEFELRRQACGRSPADAWEIPFKQIYT"
    b = M.best_window(unrelated, NAT)
    rec("G4 餵不含該視窗的鏈 → 不算對照", "不算對照",
        "不算對照" if b["identity"] < 0.95 else "當成對照",
        "最佳對位同一性 %.3f（對到 %d 殘基）" % (b["identity"], b["overlap"]))
    # 同一支函式對真的鏈要找得到（否則門檻就是「永遠不算對照」）
    bok = M.best_window(
        "HLTRDELRAKALHIPFPVEKIINLPVVDFNEMMSKEQFNEAQLALIRDIRRRGKNKVAAQ"
        "NCRKRKLENIVELEQDLDHLKDEKEKLLKEKGENDKSLHLLKKQLS", NAT)
    rec("G4 對真的晶體鏈要找得到視窗", "算對照",
        "算對照" if bok["identity"] >= 0.95 else "不算對照",
        "同一性 %.3f（對到 %d 殘基，C 端截斷 %d）"
        % (bok["identity"], bok["overlap"], len(NAT) - bok["overlap"]))

    nbad = sum(1 for ok, *_ in rows if not ok)
    print("\n%d／%d 個情境符合預期。%s"
          % (len(rows) - nbad, len(rows),
             "閘門都會響。" if not nbad else "**有情境不如預期，閘門不可信。**"))
    return 1 if nbad else 0


if __name__ == "__main__":
    raise SystemExit(main())
