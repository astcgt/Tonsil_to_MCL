#!/usr/bin/env python3
"""「對照組就是實驗」圖（一般性面）。三個面板。

  a  已發表資料的**名目** vs **有效**捐贈者數（對照組 = `normal` 群組）
  b  有效捐贈者數的分布，標出「實際上等於一位捐贈者」的比例
  c  校準曲線：ECN → 結果被單一捐贈者重現的程度（步驟 253 的基準真值）

資料：`results/250_ecn_benchmark.csv.gz`（步驟 250）與
      `results/253_ecn_calibration.csv`（步驟 253）
風格沿用 scripts/122_fig_trajectory.py。

跑法：env/tonsilmcl/bin/python -I scripts/254_fig_benchmark.py
輸出 results/figs/benchmark.svg 與 benchmark.{light,dark}.svg
"""
import csv
import gzip
import json
import math
import os
import re

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
FIGS = os.path.join(RES, "figs")
os.makedirs(FIGS, exist_ok=True)

C1 = "var(--series-1, #0072b2)"
C2 = "var(--series-2, #e69f00)"
C3 = "var(--series-3, #009e73)"
C4 = "var(--series-4, #cc79a7)"
CN = "var(--neutral, #8c8c88)"
TXT = "var(--text-primary, #111111)"
TXT2 = "var(--text-secondary, #4a4a48)"
LINE = "var(--line, #d6d6d2)"
THEME = {
    "light": {"--series-1": "#0072b2", "--series-2": "#e69f00", "--series-3": "#009e73",
              "--series-4": "#cc79a7", "--neutral": "#8c8c88", "--surface-2": "#ffffff",
              "--text-primary": "#111111", "--text-secondary": "#4a4a48",
              "--line": "#d6d6d2"},
    "dark": {"--series-1": "#2787c9", "--series-2": "#c08400", "--series-3": "#099c72",
             "--series-4": "#c3729f", "--neutral": "#8a8a84", "--surface-2": "#171716",
             "--text-primary": "#ededea", "--text-secondary": "#bcbcb6",
             "--line": "#343431"},
}
OUR_ECN, OUR_D = 1.073, 2


def resolve(svg, mode="light"):
    th = THEME[mode]
    return re.sub(r"var\((--[\w-]+), (#\w+)\)",
                  lambda m: th.get(m.group(1), m.group(2)), svg)


def t(x, y, s, size=8.6, fill=None, anchor="start", weight="400"):
    return ('<text x="%.1f" y="%.1f" font-size="%s" font-weight="%s" fill="%s" '
            'text-anchor="%s" font-family="Helvetica,Arial,sans-serif">%s</text>'
            % (x, y, size, weight, fill or TXT2, anchor, s))


def ln(x0, y0, x1, y1, col=None, w=1.0, dash=""):
    return ('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" '
            'stroke-width="%s"%s stroke-linecap="round"/>'
            % (x0, y0, x1, y1, col or LINE, w,
               (' stroke-dasharray="%s"' % dash) if dash else ""))


def dot(x, y, r=2.0, col=None, op=1.0):
    return ('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s" fill-opacity="%.2f"/>'
            % (x, y, r, col or C1, op))


def rect(x, y, w, h, col, op=1.0):
    return ('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" '
            'fill-opacity="%.2f"/>' % (x, y, max(w, 0), max(h, 0), col, op))


def load_bench():
    rows = []
    with gzip.open(os.path.join(RES, "250_ecn_benchmark.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            if r["is_normal"] not in ("True", "true", "1"):
                continue
            try:
                rows.append({"n_cells": int(r["n_cells"]),
                             "n_donors": int(r["n_donors"]),
                             "ECN": float(r["ECN"])})
            except Exception:
                continue
    return rows


def load_calib():
    agg = {}
    with open(os.path.join(RES, "253_ecn_calibration.csv")) as fh:
        for r in csv.DictReader(fh):
            k = r["setting"]
            agg.setdefault(k, []).append((float(r["ECN"]),
                                          float(r["rho_pooled_vs_largest"])))
    out = [(sum(e for e, _ in v) / len(v), sum(p for _, p in v) / len(v))
           for v in agg.values()]
    return sorted(out)


def panel_a(B, W=300, H=304):
    L, R, T, Bo = 48, W - 14, 46, H - 42
    lo, hi = 1.0, max(max(r["n_donors"] for r in B), 2) * 1.15

    def fx(v):
        return L + (math.log10(max(v, 1)) / math.log10(hi)) * (R - L)

    def fy(v):
        return Bo - (math.log10(max(v, 1)) / math.log10(hi)) * (Bo - T)
    o = [t(0, 10, "論文報的捐贈者數，和實際有效的", 9.4, TXT, weight="700"),
         t(0, 22, "%d 個公開人類資料集的對照組（`normal` 群組）" % len(B), 7.8),
         t(0, 33, "對角線 ＝ 完全均衡；落在線下方 ＝ 有效數低於名目", 7.4)]
    o.append(ln(L, Bo, R, Bo, LINE, 1.0))
    o.append(ln(L, Bo, L, T, LINE, 1.0))
    o.append(ln(fx(1), fy(1), fx(hi), fy(hi), CN, 1.2, "3,2"))
    for v in (1, 2, 5, 10, 30, 100):
        if v <= hi:
            o.append(t(fx(v), Bo + 14, str(v), 7.4, TXT2, "middle"))
            o.append(t(L - 6, fy(v) + 2.6, str(v), 7.4, TXT2, "end"))
    o.append(t((L + R) / 2, Bo + 27, "名目捐贈者數（論文會報的）", 7.8, TXT2, "middle"))
    o.append('<text transform="translate(%.1f,%.1f) rotate(-90)" font-size="7.8" '
             'fill="%s" text-anchor="middle" font-family="Helvetica,Arial,sans-serif">'
             '有效捐贈者數 ECN</text>' % (14, (T + Bo) / 2, TXT2))
    for r in B:
        o.append(dot(fx(r["n_donors"]), fy(r["ECN"]), 1.9, C1, 0.40))
    o.append(dot(fx(OUR_D), fy(OUR_ECN), 3.6, C2))
    o.append(t(fx(OUR_D) + 7, fy(OUR_ECN) + 3, "本專案 1.07", 7.4, C2, "start", "700"))
    below = sum(1 for r in B if r["ECN"] < r["n_donors"] * 0.8)
    o.append(t(R, T - 6, "%.0f%% 的對照組有效數 < 名目的八成"
               % (100.0 * below / max(len(B), 1)), 7.4, TXT2, "end"))
    return "".join(o), W, H


def panel_b(B, W=296, H=304):
    L, R, T, Bo = 44, W - 14, 46, H - 42
    nb, xmax = 24, 8.0
    edges = [1 + i * (xmax - 1) / nb for i in range(nb + 1)]
    cnt = [0] * nb
    for r in B:
        v = min(r["ECN"], xmax - 1e-9)
        j = min(int((v - 1) / ((xmax - 1) / nb)), nb - 1)
        if j >= 0:
            cnt[j] += 1
    ymax = max(max(cnt), 1) * 1.15

    def fx(v):
        return L + (v - 1) / (xmax - 1) * (R - L)

    def fy(v):
        return Bo - v / ymax * (Bo - T)
    o = [t(0, 10, "有效捐贈者數的分布", 9.4, TXT, weight="700"),
         t(0, 22, "同一批對照組；> %.0f 的併入最後一格" % xmax, 7.8)]
    o.append(ln(L, Bo, R, Bo, LINE, 1.0))
    o.append(ln(L, Bo, L, T, LINE, 1.0))
    for i in range(nb):
        if cnt[i]:
            x0, x1 = fx(edges[i]), fx(edges[i + 1])
            o.append(rect(x0 + 0.4, fy(cnt[i]), x1 - x0 - 0.8, Bo - fy(cnt[i]),
                          C1, 0.80))
    for v in (1, 2, 4, 6, 8):
        o.append(t(fx(v), Bo + 14, str(v), 7.4, TXT2, "middle"))
    o.append(t((L + R) / 2, Bo + 27, "有效捐贈者數 ECN", 7.8, TXT2, "middle"))
    for v in range(0, int(ymax), max(1, int(ymax // 4))):
        if v:
            o.append(t(L - 5, fy(v) + 2.6, str(v), 7.4, TXT2, "end"))
    for thr, col, lab in ((1.5, C2, "1.5"), (2.0, C4, "2.0")):
        o.append(ln(fx(thr), T - 4, fx(thr), Bo, col, 1.4, "3,2"))
        frac = 100.0 * sum(1 for r in B if r["ECN"] < thr) / max(len(B), 1)
        o.append(t(fx(thr) + 3, T + 4, "< %s：%.0f%%" % (lab, frac), 7.4, col,
                   "start", "700"))
    o.append(ln(fx(OUR_ECN), Bo, fx(OUR_ECN), Bo - 14, C2, 2.0))
    o.append(t(fx(OUR_ECN) + 3, Bo - 18, "本專案", 7.2, C2))
    return "".join(o), W, H


def panel_c(cal, B, W=300, H=304):
    L, R, T, Bo = 48, W - 16, 46, H - 42
    xmax = 6.3

    def fx(v):
        return L + (min(v, xmax) - 1) / (xmax - 1) * (R - L)

    def fy(v):
        return Bo - (v - 0.55) / (1.02 - 0.55) * (Bo - T)
    o = [t(0, 10, "把 ECN 翻譯成「結論有多少是一個人」", 9.4, TXT, weight="700"),
         t(0, 22, "基準真值：丟掉次要捐贈者後，結果的 Spearman ρ", 7.8),
         t(0, 33, "扁桃腺圖譜 6 位捐贈者的合成不均衡梯度（步驟 253）", 7.4)]
    o.append(ln(L, Bo, R, Bo, LINE, 1.0))
    o.append(ln(L, Bo, L, T, LINE, 1.0))
    for v in (1, 2, 3, 4, 5, 6):
        o.append(t(fx(v), Bo + 14, str(v), 7.4, TXT2, "middle"))
    o.append(t((L + R) / 2, Bo + 27, "有效捐贈者數 ECN", 7.8, TXT2, "middle"))
    for v in (0.6, 0.7, 0.8, 0.9, 1.0):
        o.append(ln(L - 3, fy(v), L, fy(v), LINE, 1.0))
        o.append(t(L - 6, fy(v) + 2.6, "%.1f" % v, 7.4, TXT2, "end"))
    pts = " ".join("%.1f,%.1f" % (fx(e), fy(p)) for e, p in cal)
    o.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2.2"/>'
             % (pts, C3))
    for e, p in cal:
        o.append(dot(fx(e), fy(p), 2.4, C3))
    o.append(dot(fx(OUR_ECN), fy(0.9944), 3.6, C2))
    o.append(t(fx(OUR_ECN) + 6, fy(0.9944) + 3, "本專案：ρ = 0.994", 7.4, C2,
               "start", "700"))
    if B:
        med = sorted(r["ECN"] for r in B)[len(B) // 2]
        o.append(ln(fx(med), Bo, fx(med), T - 4, C1, 1.4, "3,2"))
        o.append(t(fx(med) + 3, T + 2, "基準中位 ECN = %.2f" % med, 7.4, C1,
                   "start", "700"))
    o.append(t(L, Bo - 6, "Spearman(ECN, ρ) = −0.980；名目捐贈者數只有 −0.667",
               7.4, TXT2))
    return "".join(o), W, H


def main():
    B = load_bench()
    cal = load_calib()
    print("對照組群組 %d 個｜校準點 %d 個" % (len(B), len(cal)))
    gap, head = 16, 18
    items = [panel_a(B), panel_b(B), panel_c(cal, B)]
    W = sum(w for _, w, _ in items) + gap * (len(items) - 1)
    H = max(h for _, _, h in items) + head
    out, x = [], 0
    for i, (inner, w, h) in enumerate(items):
        out.append('<text x="%.0f" y="12" font-size="12.5" font-weight="700" fill="%s" '
                   'font-family="Helvetica,Arial,sans-serif">%s</text>'
                   % (x, TXT, chr(97 + i)))
        out.append('<g transform="translate(%.1f,%d)">%s</g>' % (x, head, inner))
        x += w + gap
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" '
           'height="%d" role="img">%s</svg>' % (W, H, W, H, "".join(out)))
    open(os.path.join(FIGS, "benchmark.svg"), "w").write(svg)
    print("benchmark.svg  %d x %d  %.1f kB" % (W, H, len(svg) / 1024))
    for mode in ("light", "dark"):
        flat = resolve(svg, mode).replace(
            "<svg ", '<svg style="background:%s" ' % THEME[mode]["--surface-2"], 1)
        open(os.path.join(FIGS, "benchmark.%s.svg" % mode), "w").write(flat)
        print("benchmark.%s.svg  %.1f kB" % (mode, len(flat) / 1024))


if __name__ == "__main__":
    main()
