#!/usr/bin/env python3
"""表現量傾斜圖。三個面板，畫自 results/255_tilt_per_dataset{,_heldout}.csv。

  a  幅度比 R 的分布：宣告集 20 個 + 保留集 20 個資料集，門檻 R = 5
  b  **傾斜的方向與大小，由一個全域純量預測**：log(每細胞總表現比值) vs 傾斜方向
  c  最自然會想用的統計量（單調性）分不出真實與虛無；幅度可以

跑法：env/tonsilmcl/bin/python -I scripts/257_fig_tilt.py
輸出 results/figs/tilt.svg 與 tilt.{light,dark}.svg
"""
import csv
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


def dot(x, y, r=2.4, col=None, op=1.0):
    return ('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s" fill-opacity="%.2f"/>'
            % (x, y, r, col or C1, op))


def legend(x, y, items, size=7.8, pitch=10.2):
    o = []
    for i, (lab, col) in enumerate(items):
        yy = y + i * pitch
        o.append(dot(x + 3, yy - 2.6, 2.3, col))
        o.append(t(x + 10, yy, lab, size))
    return "".join(o)


def load(path, tag):
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            try:
                rr, rn = abs(float(r["range_real"])), abs(float(r["range_null"]))
                out.append({"set": tag, "disease": r["disease"],
                            "ar": abs(float(r["spearman_real"])),
                            "an": abs(float(r["spearman_null"])),
                            "rr": rr, "rn": rn,
                            "R": (rr / rn) if rn > 0 else float("inf"),
                            "sr": float(r["spearman_real"]),
                            "tot": (float(r["mean_total_disease"])
                                    / float(r["mean_total_normal"]))})
            except Exception:
                continue
    return out


D = load(os.path.join(RES, "255_tilt_per_dataset.csv"), "declare")
H = load(os.path.join(RES, "255_tilt_per_dataset_heldout.csv"), "heldout")
ALL = D + H


def panel_a(W=300, H_=304):
    L, R, T, B = 50, W - 14, 46, H_ - 42
    lo, hi = 0.2, 300.0

    def fx(v):
        v = min(max(v, lo), hi)
        return L + (math.log10(v / lo) / math.log10(hi / lo)) * (R - L)
    o = [t(0, 10, "幅度比 R：真實傾斜 ÷ 隨機半切虛無", 9.4, TXT, weight="700"),
         t(0, 22, "每個點一個公開資料集；R 為對數軸", 7.8),
         t(0, 33, "門檻 R = 5 事先訂於宣告集，在保留集檢定", 7.4)]
    o.append(ln(L, B, R, B, LINE, 1.0))
    for v in (0.3, 1, 3, 10, 30, 100, 300):
        o.append(t(fx(v), B + 14, ("%g" % v), 7.4, TXT2, "middle"))
    o.append(t((L + R) / 2, B + 27, "幅度比 R", 7.8, TXT2, "middle"))
    o.append(ln(fx(1), T - 6, fx(1), B, CN, 1.2, "2,2"))
    o.append(t(fx(1), T - 10, "R=1", 7.0, TXT2, "middle"))
    o.append(ln(fx(5), T - 6, fx(5), B, C2, 1.6, "3,2"))
    o.append(t(fx(5) + 3, T - 10, "門檻 5", 7.2, C2, "start", "700"))
    for k, (rows, col, lab, yy) in enumerate([
            (D, CN, "宣告集（只用來訂門檻）", T + 16),
            (H, C1, "保留集（檢定）", T + 90)]):
        o.append(t(L, yy - 10, lab, 7.8, col, "start", "700"))
        for i, r in enumerate(sorted(rows, key=lambda x: x["R"])):
            o.append(dot(fx(r["R"]), yy + (i % 10) * 6.4, 2.3, col, 0.85))
    med_h = sorted(r["R"] for r in H)[len(H) // 2]
    n_hi = sum(1 for r in H if r["R"] > 5)
    o.append(t(R, B - 16, "保留集：R>5 者 **%d/%d**" % (n_hi, len(H)), 7.6, C1, "end"))
    o.append(t(R, B - 6, "R 中位 %.1f（宣告集 9.6）" % med_h, 7.6, C1, "end"))
    return "".join(o), W, H_


def panel_b(W=300, H_=304):
    L, R, T, B = 52, W - 14, 46, H_ - 42
    xs = [math.log(r["tot"]) for r in ALL]
    xlo, xhi = min(xs) * 1.15, max(xs) * 1.15

    def fx(v):
        return L + (v - xlo) / (xhi - xlo) * (R - L)

    def fy(v):
        return B - (v + 1.05) / 2.1 * (B - T)
    o = [t(0, 10, "一個全域純量就能預測整個基因組的傾斜", 9.4, TXT, weight="700"),
         t(0, 22, "x：log(疾病組 ÷ 對照組的每細胞平均總表現)", 7.8),
         t(0, 33, "y：傾斜方向（十分位趨勢的 Spearman）", 7.4)]
    o.append(ln(L, fy(0), R, fy(0), LINE, 1.0, "2,2"))
    o.append(ln(fx(0), T - 4, fx(0), B + 4, LINE, 1.0, "2,2"))
    o.append(ln(L, B, R, B, LINE, 1.0))
    o.append(ln(L, B, L, T, LINE, 1.0))
    for v in (-1.0, -0.5, 0.0, 0.5, 1.0):
        o.append(t(L - 6, fy(v) + 2.6, "%+.1f" % v, 7.4, TXT2, "end"))
    for v in (0.8, 0.9, 1.0, 1.1, 1.2, 1.3):
        o.append(t(fx(math.log(v)), B + 14, "%.1f" % v, 7.4, TXT2, "middle"))
    o.append(t((L + R) / 2, B + 27, "總表現比值（疾病／對照）", 7.8, TXT2, "middle"))
    # 象限底色提示：一致 = 右上與左下
    o.append(t(fx(0) + 5, T + 6, "一致", 7.0, C3))
    o.append(t(fx(0) - 5, B - 8, "一致", 7.0, C3, "end"))
    for r in ALL:
        agree = (r["tot"] > 1) == (r["sr"] > 0)
        col = C3 if agree else C4
        o.append(dot(fx(math.log(r["tot"])), fy(r["sr"]), 2.5, col, 0.85))
    o.append(legend(L + 4, T + 18, [("方向一致（37/40）", C3), ("不一致（3/40）", C4)]))
    o.append(t(R, B - 6, "Spearman = **+0.865**（p < 10⁻¹⁰）", 7.6, TXT2, "end"))
    o.append(t(R, B - 16, "一致率 92%，二項檢定 p = 1×10⁻⁵", 7.4, TXT2, "end"))
    return "".join(o), W, H_


def panel_c(W=300, H_=304):
    L, R, T, B = 56, W - 16, 48, H_ - 42
    o = [t(0, 10, "自然會用的統計量分不出；幅度可以", 9.4, TXT, weight="700"),
         t(0, 22, "40 個資料集的中位數，真實對上虛無", 7.8)]
    groups = [("十分位\\n單調性 |r|", [r["ar"] for r in ALL], [r["an"] for r in ALL],
               0.0, 1.05, "%.3f"),
              ("十分位\\n幅度", [r["rr"] for r in ALL], [r["rn"] for r in ALL],
               0.0, 0.055, "%.4f")]
    bw = (R - L) / 2
    for gi, (lab, real, null, ymin, ymax, fmt) in enumerate(groups):
        x0 = L + gi * bw
        cx = x0 + bw * 0.5

        def fy(v, ymin=ymin, ymax=ymax):
            return B - (v - ymin) / (ymax - ymin) * (B - T)
        med_r = sorted(real)[len(real) // 2]
        med_n = sorted(null)[len(null) // 2]
        o.append(ln(x0 + 10, B, x0 + bw - 10, B, LINE, 1.0))
        for k, (v, col, nm) in enumerate([(med_r, C2, "真實"), (med_n, CN, "虛無")]):
            bx = cx + (k - 0.5) * 26
            o.append('<rect x="%.1f" y="%.1f" width="20" height="%.1f" fill="%s" '
                     'fill-opacity="0.85"/>' % (bx - 10, fy(v), B - fy(v), col))
            o.append(t(bx, fy(v) - 4, fmt % v, 7.2, col, "middle", "700"))
            o.append(t(bx, B + 13, nm, 7.4, TXT2, "middle"))
        for li, line in enumerate(lab.split("\\n")):
            o.append(t(cx, B + 26 + li * 10, line, 7.8, TXT, "middle", "700"))
        ratio = med_r / med_n if med_n else float("inf")
        o.append(t(cx, T - 8, "真實／虛無 = %.1f×" % ratio, 7.6,
                   C2 if ratio > 2 else TXT2, "middle", "700"))
    o.append(t(L, B + 50, "單調性：1.1 倍（分不出）　幅度：15.8 倍（分得出）",
               7.6, TXT2))
    o.append(t(L, B + 61, "→ 偵測這個偏移必須對照隨機半切的**幅度**，不是趨勢形狀",
               7.4, TXT2))
    return "".join(o), W, H_


def main():
    gap, head = 16, 18
    items = [panel_a(), panel_b(), panel_c()]
    W = sum(w for _, w, _ in items) + gap * (len(items) - 1)
    H = max(h for _, _, h in items) + head + 26
    out, x = [], 0
    for i, (inner, w, h) in enumerate(items):
        out.append('<text x="%.0f" y="12" font-size="12.5" font-weight="700" fill="%s" '
                   'font-family="Helvetica,Arial,sans-serif">%s</text>'
                   % (x, TXT, chr(97 + i)))
        out.append('<g transform="translate(%.1f,%d)">%s</g>' % (x, head, inner))
        x += w + gap
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" '
           'height="%d" role="img">%s</svg>' % (W, H, W, H, "".join(out)))
    open(os.path.join(FIGS, "tilt.svg"), "w").write(svg)
    print("tilt.svg  %d x %d  %.1f kB" % (W, H, len(svg) / 1024))
    for mode in ("light", "dark"):
        flat = resolve(svg, mode).replace(
            "<svg ", '<svg style="background:%s" ' % THEME[mode]["--surface-2"], 1)
        open(os.path.join(FIGS, "tilt.%s.svg" % mode), "w").write(flat)
        print("tilt.%s.svg  %.1f kB" % (mode, len(flat) / 1024))


if __name__ == "__main__":
    main()
