#!/usr/bin/env python
"""步驟 344 的閘門可失敗性實測（預先註冊的 G5）。**零 GPU。**

本步驟的主結論是「**沒有**增量」。所以最重要的一個情境不是「閘門會不會擋」，
而是**增量檢定抓不抓得到真的增量** —— 如果它永遠說「沒有」，那個結論就毫無內容。

六個情境：
  1  G1 打下來：漏掉 309／341 的可計分篩選（`n_scorable_a > 0`）→ AUC 0.7958 ≠ 0.8074
     （這不是假想的失敗模式，本步驟第一次跑就是這樣被擋下來的）
  2  G1 放行：補上篩選 → 差值 0
  3  增量檢定抓得到真的增量：加一個「標籤加雜訊」的特徵 → ΔAUC 的 CI 全在 0 以上
  4  增量檢定不會亂報：加一個純雜訊特徵 → CI 不在 0 以上
  5  G2 打下來：核心與非核心餵同一個向量 → ΔAUC 的 CI 含 0
  6  G4 打下來：把核心計數換成 M0 本身 → |Spearman| ≥ 0.9

用法：env/protdes/bin/python -I scripts/344_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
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


M = _load("_m344", f"{BASE}/scripts/344_asn_count.py")
rows_out = []


def rec(name, want, got, detail):
    ok = (want == got)
    rows_out.append(ok)
    print("  %s %-46s 期望 %-8s 實得 %-8s %s"
          % ("ok  " if ok else "FAIL", name, want, got, detail))


def build():
    """重建 344 的逐對特徵（含與不含可計分篩選兩版）。"""
    truth = M.M307.load_truth()
    names = sorted({r["p1"] for r in truth} | {r["p2"] for r in truth})
    win, fr = {}, {}
    for g in names:
        w, _ = M.M307.zipper_window(g)
        if w:
            win[g] = w
            fr[g] = M.M309.best_frame(w)[0]
    per = {g: M.counts(w, fr[g]) for g, w in win.items()}
    all_rows = []
    for r in truth:
        if r["p1"] not in win or r["p2"] not in win:
            continue
        c1, c2 = per[r["p1"]], per[r["p2"]]
        m0, k = M.M309.score_pair(win[r["p1"]], fr[r["p1"]],
                                 win[r["p2"]], fr[r["p2"]], with_ge=False)
        all_rows.append({"y": int(r["kd"] < M.M307.KD_CUT), "m0": m0, "k": k,
                         "core": c1["a_asn"] + c1["d_asn"] + c2["a_asn"] + c2["d_asn"],
                         "nc": c1["nc_asn"] + c2["nc_asn"]})
    return all_rows


def main():
    print("=== 步驟 344 閘門可失敗性實測 ===")
    allr = build()
    kept = [r for r in allr if r["k"] > 0]
    for tag, rs, want in (("漏掉可計分篩選", allr, "不過"), ("補上可計分篩選", kept, "過")):
        y = np.array([r["y"] for r in rs])
        m0 = np.array([r["m0"] for r in rs], float)
        a = float(M.M307.auc(y, -m0))
        ok = abs(a - M.KNOWN_M0_AUC) <= M.KNOWN_TOL
        rec("G1 %s（n = %d 對）" % (tag, len(rs)), want, "過" if ok else "不過",
            "AUC %.6f，與已知差 %.6f" % (a, abs(a - M.KNOWN_M0_AUC)))

    y = np.array([r["y"] for r in kept])
    m0 = np.array([r["m0"] for r in kept], float)
    core = np.array([r["core"] for r in kept], float)
    nc = np.array([r["nc"] for r in kept], float)
    base, _, _ = M.cv_scores(m0.reshape(-1, 1), y)
    rng = np.random.default_rng(0)

    leak = y + rng.normal(0, 1.2, len(y))          # 標籤加雜訊 = 真的有增量
    oof, _, _ = M.cv_scores(np.column_stack([m0, leak]), y)
    pt, lo, hi, _ = M.boot_delta(y, oof, base, n=2000)
    rec("增量檢定抓得到真的增量", "抓到", "抓到" if lo > 0 else "沒抓到",
        "ΔAUC %+.4f（CI %+.4f–%+.4f）" % (pt, lo, hi))

    noise = rng.normal(0, 1, len(y))               # 純雜訊 = 不該有增量
    oof2, _, _ = M.cv_scores(np.column_stack([m0, noise]), y)
    pt2, lo2, hi2, _ = M.boot_delta(y, oof2, base, n=2000)
    rec("增量檢定不會把雜訊報成增量", "沒抓到", "抓到" if lo2 > 0 else "沒抓到",
        "ΔAUC %+.4f（CI %+.4f–%+.4f）" % (pt2, lo2, hi2))

    pt3, lo3, hi3, _ = M.boot_delta(y, -core, -core, n=2000)
    rec("G2 核心與非核心餵同一個向量", "不過", "過" if lo3 > 0 else "不過",
        "ΔAUC %+.4f（CI %+.4f–%+.4f）" % (pt3, lo3, hi3))

    import scipy.stats as st
    rho_bad = float(st.spearmanr(m0, m0).statistic)
    rec("G4 把核心計數換成 M0 本身", "不過",
        "過" if abs(rho_bad) < M.MAX_COLLINEAR else "不過", "Spearman %.4f" % rho_bad)
    rho_ok = float(st.spearmanr(core, m0).statistic)
    rec("G4 真實的核心計數不該被誤判成共線", "過",
        "過" if abs(rho_ok) < M.MAX_COLLINEAR else "不過", "Spearman %.4f" % rho_ok)

    nbad = sum(1 for ok in rows_out if not ok)
    print("\n%d／%d 個情境符合預期。%s"
          % (len(rows_out) - nbad, len(rows_out),
             "閘門都會響，而且增量檢定有檢定力。" if not nbad
             else "**有情境不如預期，結果不可採用。**"))
    return 1 if nbad else 0


if __name__ == "__main__":
    raise SystemExit(main())
