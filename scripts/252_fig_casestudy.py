#!/usr/bin/env python3
"""「對照組就是實驗」圖（案例面）。三個面板，全部畫自 results/220_method_decomposition.json
的**保留集**（種子 5–10，在看任何數字之前就宣告為保留）。

  a  每個方法的「腫瘤特有」分數，來自腫瘤還是來自對照組？
     （與自己腫瘤項的 ρ，對上與「負的對照組」的 ρ）
  b  對照組在輸出變異中的佔比；1.0 的參考線＝對照組貢獻與輸出同量的變異
  c  `SLC7A11` 在六個保留種子上、以各方法自己的雜訊底為單位的值

風格沿用 scripts/122_fig_trajectory.py。
跑法：env/tonsilmcl/bin/python -I scripts/252_fig_casestudy.py
輸出 results/figs/casestudy.svg 與 casestudy.{light,dark}.svg
"""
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
M = [("A_gene_space", "A 基因空間", C1),
     ("B_scvi_counterfactual", "B scVI 反事實", C3),
     ("C_contrastivevi", "C ContrastiveVI", C4),
     ("D_latent_arithmetic", "D 潛在算術", C2)]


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


def rect(x, y, w, h, col, op=1.0):
    return ('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" '
            'fill-opacity="%.2f"/>' % (x, y, max(w, 0), max(h, 0), col, op))


D = json.load(open(os.path.join(RES, "220_method_decomposition.json")))
HO = D["heldout"]
DEC = HO["layer0"]["decomposition"]
FOC = HO["layer2"]["focus"]["y_by_method_by_seed"]
SEEDS = [str(s) for s in HO["seeds"]]
FLOOR = D["noise_floor_by_method_seed"]


def panel_a(W=306, H=300):
    L, R, T, B = 104, W - 14, 42, H - 40
    xmin, xmax = -0.15, 1.05

    def fx(v):
        return L + (v - xmin) / (xmax - xmin) * (R - L)
    o = [t(0, 10, "訊號來自腫瘤，還是來自對照組？", 9.4, TXT, weight="700"),
         t(0, 22, "保留集種子 5–10；Spearman ρ 對「腫瘤特有」分數", 7.8),
         t(0, 33, "● 與自己的腫瘤項　　○ 與「負的對照組」", 7.6)]
    o.append(ln(fx(0), T - 6, fx(0), B + 4, LINE, 1.0, "2,2"))
    o.append(ln(L, B, R, B, LINE, 1.0))
    for v in (0.0, 0.5, 1.0):
        o.append(t(fx(v), B + 14, "%.1f" % v, 7.6, TXT2, "middle"))
    o.append(t((L + R) / 2, B + 27, "Spearman ρ", 7.8, TXT2, "middle"))
    pitch = (B - T) / len(M)
    for i, (k, lab, col) in enumerate(M):
        y = T + pitch * (i + 0.5)
        d = DEC[k]
        o.append(t(L - 8, y + 2.8, lab, 7.8, TXT2, "end"))
        a, b = d["rho_ts_vs_tumour"], d["rho_ts_vs_neg_nontumour"]
        o.append(ln(fx(min(a, b)), y, fx(max(a, b)), y, col, 1.2))
        o.append(dot(fx(a), y, 3.0, col))
        o.append('<circle cx="%.1f" cy="%.1f" r="3.0" fill="none" stroke="%s" '
                 'stroke-width="1.6"/>' % (fx(b), y, col))
    yC = T + pitch * 2.5
    o.append(t(fx(0.97), yC + 2.8, "0.97", 7.4, C4, "end", "700"))
    o.append(t(L - 8, B + 27, "C 的分數與自己的腫瘤項 ρ = −0.02", 7.4, C4, "end"))
    return "".join(o), W, H


def panel_b(W=292, H=300):
    L, R, T, B = 104, W - 20, 50, H - 40
    xmax = 1.80

    def fx(v):
        return L + v / xmax * (R - L)
    o = [t(0, 10, "對照組在輸出變異中的佔比", 9.4, TXT, weight="700"),
         t(0, 22, "1.0 ＝ 對照組貢獻與輸出同量的變異", 7.8),
         t(0, 33, "> 1.0 ＝ 輸出主要是對照組的結構", 7.6, C4)]
    o.append(ln(L, B, R, B, LINE, 1.0))
    o.append(ln(fx(1.0), T - 8, fx(1.0), B + 4, LINE, 1.4, "3,2"))
    o.append(t(fx(1.0), T - 12, "1.0", 7.4, TXT2, "middle"))
    for v in (0.0, 0.5, 1.0, 1.5):
        o.append(t(fx(v), B + 14, "%.1f" % v, 7.6, TXT2, "middle"))
    pitch = (B - T) / len(M)
    for i, (k, lab, col) in enumerate(M):
        y = T + pitch * (i + 0.5)
        v = DEC[k]["nontumour_var_share"]
        o.append(t(L - 8, y + 2.8, lab, 7.8, TXT2, "end"))
        o.append(rect(L, y - 6.5, fx(v) - L, 13, col, 0.85))
        o.append(t(fx(v) + 4, y + 2.8, "%.2f" % v, 7.6, col, "start", "700"))
    return "".join(o), W, H


def panel_c(W=298, H=300):
    L, R, T, B = 48, W - 60, 44, H - 40
    ymin, ymax = -1.2, 9.6

    def fy(v):
        return B - (v - ymin) / (ymax - ymin) * (B - T)

    def fx(i):
        return L + (i + 0.5) / len(SEEDS) * (R - L)
    o = [t(0, 10, "同一個基因，四個方法，六個保留種子", 9.4, TXT, weight="700"),
         t(0, 22, "SLC7A11，單位＝各方法**自己的**雜訊底", 7.8),
         t(0, 33, "A 的雜訊底 0.049、C 的 0.139（2.8 倍）", 7.4)]
    o.append(ln(L, B, R, B, LINE, 1.0))
    o.append(ln(L, B, L, T, LINE, 1.0))
    o.append(ln(L, fy(0), R, fy(0), LINE, 1.0, "2,2"))
    for v in (0, 2, 4, 6, 8):
        o.append(ln(L - 3, fy(v), L, fy(v), LINE, 1.0))
        o.append(t(L - 6, fy(v) + 2.6, str(v), 7.4, TXT2, "end"))
    for i, s in enumerate(SEEDS):
        o.append(t(fx(i), B + 14, s, 7.4, TXT2, "middle"))
    o.append(t((L + R) / 2, B + 27, "保留集種子", 7.8, TXT2, "middle"))
    for k, lab, col in M:
        pts, last = [], None
        for i, s in enumerate(SEEDS):
            v = FOC[k].get(s)
            if v is None:
                continue
            pts.append("%.1f,%.1f" % (fx(i), fy(v)))
            last = v
        if pts:
            o.append('<polyline points="%s" fill="none" stroke="%s" '
                     'stroke-width="2.0"/>' % (" ".join(pts), col))
            for p in pts:
                x, y = p.split(",")
                o.append(dot(float(x), float(y), 2.3, col))
            o.append(t(R + 5, fy(last) + 2.6, "%s" % lab.split()[0], 7.6, col,
                       "start", "700"))
    o.append(t(R + 5, fy(0.6) + 12, "C 貼在自己的", 7.0, C4))
    o.append(t(R + 5, fy(0.6) + 20, "雜訊底上", 7.0, C4))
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
    open(os.path.join(FIGS, "casestudy.svg"), "w").write(svg)
    print("casestudy.svg  %d x %d  %.1f kB" % (W, H, len(svg) / 1024))
    for mode in ("light", "dark"):
        flat = resolve(svg, mode).replace(
            "<svg ", '<svg style="background:%s" ' % THEME[mode]["--surface-2"], 1)
        open(os.path.join(FIGS, "casestudy.%s.svg" % mode), "w").write(flat)
        print("casestudy.%s.svg  %.1f kB" % (mode, len(flat) / 1024))


if __name__ == "__main__":
    main()
