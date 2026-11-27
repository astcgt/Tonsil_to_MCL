#!/usr/bin/env python3
"""「對照組就是實驗」圖（機制面）。三個面板，全部畫自 results/24*。

  a  十個**應該不變**的參考基因，在「惡性 vs 嚴格非惡性」對比下的 delta，
     與「同一組惡性細胞隨機半切」的虛無對照並排（步驟 247）
  b  全基因組按表現量十分位的 delta：真實對比單調上升 14.7 倍，虛無平坦（步驟 248）
  c  三種正規化都修不掉：CP10K、降抽樣到共同 800 UMI、逐細胞錨點（步驟 242／243）

風格沿用 scripts/122_fig_trajectory.py：帶 CSS 變數的向量 SVG，再按配色各壓平一次。

跑法：env/tonsilmcl/bin/python -I scripts/251_fig_control.py
輸出 results/figs/control.svg 與 control.{light,dark}.svg
"""
import csv
import json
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
REF = ["TMSB4X", "RPL13A", "ACTB", "RPS6", "EEF1A1", "RPLP0", "PPIA", "GAPDH",
       "YWHAZ", "HPRT1"]
COMMON5 = ["TMSB4X", "RPL13A", "ACTB", "RPS6", "GAPDH"]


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


def dot(x, y, r=2.6, col=None, op=1.0):
    return ('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s" fill-opacity="%.2f"/>'
            % (x, y, r, col or C1, op))


def legend(x, y, items, size=8.0, pitch=10.5):
    o = []
    for i, (lab, col) in enumerate(items):
        yy = y + i * pitch
        o.append(dot(x + 3, yy - 2.6, 2.4, col))
        o.append(t(x + 10, yy, lab, size))
    return "".join(o)


def panel_a(W=300, H=300):
    """十個參考基因的 delta：真實對比 vs 隨機半切虛無。"""
    d = json.load(open(os.path.join(RES, "247_comparator_diagnostics.json")))
    real = d["diagnostic_2_RD"]["real_contrast"]["per_gene"]
    null = d["diagnostic_2_RD"]["null_random_split"]["per_gene"]
    L, R, T, B = 62, W - 10, 30, H - 36
    xmin, xmax = -0.1, 0.62

    def fx(v):
        return L + (v - xmin) / (xmax - xmin) * (R - L)
    o = [t(0, 10, "應該不變的基因，變了多少", 9.4, TXT, weight="700"),
         t(0, 22, "惡性 − 嚴格非惡性（log1p CP10K），19 個外部樣本的中位數", 7.8)]
    o.append(ln(fx(0), T - 4, fx(0), B + 4, LINE, 1.0, "2,2"))
    for v in (0.0, 0.2, 0.4, 0.6):
        o.append(t(fx(v), B + 14, "%.1f" % v, 7.6, TXT2, "middle"))
    o.append(ln(L, B, R, B, LINE, 1.0))
    pitch = (B - T) / len(REF)
    for i, g in enumerate(REF):
        y = T + pitch * (i + 0.5)
        o.append(t(L - 6, y + 2.8, g, 7.8, TXT2, "end"))
        rv, nv = real.get(g), null.get(g)
        if nv is not None:
            o.append(ln(fx(0), y, fx(nv), y, CN, 1.6))
            o.append(dot(fx(nv), y, 2.2, CN))
        if rv is not None:
            o.append(ln(fx(0), y, fx(rv), y, C2, 2.0))
            o.append(dot(fx(rv), y, 2.8, C2))
    o.append(legend(L + 4, T - 12, [("真實對比", C2), ("隨機半切（虛無）", CN)], 7.8))
    o.append(t(R, B + 26, "最大絕對值 0.555 vs 0.023 → 24.5 倍", 7.6, TXT2, "end"))
    return "".join(o), W, H


def panel_b(W=300, H=300):
    """全基因組按表現量十分位：真實單調，虛無平坦。"""
    d = json.load(open(os.path.join(RES, "248_abundance_tilt.json")))
    dec = d["T3_by_decile"]
    L, R, T, B = 48, W - 12, 34, H - 36
    ymax = max(max(r["real"] for r in dec), 0.09) * 1.12

    def fx(i):
        return L + i / 9.0 * (R - L)

    def fy(v):
        return B - v / ymax * (B - T)
    o = [t(0, 10, "偏移隨表現量單調放大", 9.4, TXT, weight="700"),
         t(0, 22, "10,466 個基因按平均表現量分十分位；delta 中位數", 7.8)]
    o.append(ln(L, B, R, B, LINE, 1.0))
    o.append(ln(L, B, L, T, LINE, 1.0))
    for v in (0.0, 0.02, 0.04, 0.06, 0.08):
        o.append(ln(L - 3, fy(v), L, fy(v), LINE, 1.0))
        o.append(t(L - 6, fy(v) + 2.6, "%.02f" % v, 7.4, TXT2, "end"))
    for lab, i in (("低", 0), ("高", 9)):
        o.append(t(fx(i), B + 14, lab, 7.6, TXT2, "middle"))
    o.append(t((L + R) / 2, B + 26, "基因平均表現量（十分位）", 7.8, TXT2, "middle"))
    pr = " ".join("%.1f,%.1f" % (fx(i), fy(r["real"])) for i, r in enumerate(dec))
    pn = " ".join("%.1f,%.1f" % (fx(i), fy(r["null"])) for i, r in enumerate(dec))
    o.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2.0"/>' % (pn, CN))
    o.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2.4"/>' % (pr, C2))
    for i, r in enumerate(dec):
        o.append(dot(fx(i), fy(r["null"]), 2.0, CN))
        o.append(dot(fx(i), fy(r["real"]), 2.6, C2))
    o.append(legend(L + 8, T + 4, [("真實對比", C2), ("隨機半切（虛無）", CN)], 7.8))
    o.append(t(R, fy(dec[-1]["real"]) - 8, "+0.0851", 7.6, C2, "end", "700"))
    o.append(t(L + 6, fy(dec[0]["real"]) - 7, "+0.0058", 7.6, C2))
    o.append(t(R, B - 6, "最高/最低 = 14.7 倍；虛無 r = +0.010 (p = 0.32)",
               7.4, TXT2, "end"))
    return "".join(o), W, H


def panel_c(W=304, H=300):
    """三種正規化都修不掉。"""
    d247 = json.load(open(os.path.join(RES, "247_comparator_diagnostics.json")))
    cp = d247["diagnostic_2_RD"]["real_contrast"]["per_gene"]

    def read_csv_map(path):
        m = {}
        with open(path) as fh:
            for r in csv.DictReader(fh):
                m[r["gene"]] = float(r["median_delta"])
        return m
    dp = read_csv_map(os.path.join(RES, "242_gene_stats.csv"))
    an = read_csv_map(os.path.join(RES, "243_gene_stats.csv"))
    series = [("CP10K（原始做法）", C2, cp),
              ("降抽樣至共同 800 UMI", C1, dp),
              ("逐細胞錨點正規化", C4, an)]
    L, R, T, B = 52, W - 12, 34, H - 44
    ymin, ymax = -0.22, 0.62

    def fy(v):
        return B - (v - ymin) / (ymax - ymin) * (B - T)

    def fx(i, k):
        step = (R - L) / len(COMMON5)
        return L + step * (i + 0.5) + (k - 1) * step * 0.26
    o = [t(0, 10, "三種正規化都修不掉", 9.4, TXT, weight="700"),
         t(0, 22, "同五個參考基因，理想值為 0", 7.8)]
    o.append(ln(L, fy(0), R, fy(0), LINE, 1.2, "3,2"))
    o.append(ln(L, B, L, T, LINE, 1.0))
    for v in (-0.2, 0.0, 0.2, 0.4, 0.6):
        o.append(ln(L - 3, fy(v), L, fy(v), LINE, 1.0))
        o.append(t(L - 6, fy(v) + 2.6, "%+.1f" % v, 7.4, TXT2, "end"))
    for i, g in enumerate(COMMON5):
        o.append(t(fx(i, 1), B + 14, g, 7.2, TXT2, "middle"))
        for k, (_, col, m) in enumerate(series):
            if g not in m:
                continue
            x = fx(i, k)
            o.append(ln(x, fy(0), x, fy(m[g]), col, 2.6))
            o.append(dot(x, fy(m[g]), 2.3, col))
    o.append(legend(L + 4, T + 2, [(s[0], s[1]) for s in series], 7.8))
    o.append(t(L, B + 32, "沒有一組回到 0；錨點法把中等表現基因推成負值", 7.6, TXT2))
    return "".join(o), W, H


def main():
    gap, head = 16, 18
    items = [panel_a(), panel_b(), panel_c()]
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
    with open(os.path.join(FIGS, "control.svg"), "w") as fh:
        fh.write(svg)
    print("control.svg  %d x %d  %.1f kB" % (W, H, len(svg) / 1024))
    for mode in ("light", "dark"):
        flat = resolve(svg, mode)
        flat = flat.replace("<svg ", '<svg style="background:%s" '
                            % THEME[mode]["--surface-2"], 1)
        with open(os.path.join(FIGS, "control.%s.svg" % mode), "w") as fh:
            fh.write(flat)
        print("control.%s.svg  %.1f kB" % (mode, len(flat) / 1024))


if __name__ == "__main__":
    main()
