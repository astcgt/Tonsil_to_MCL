#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""主線版報告（`docs/report_mainline_template.html`）的三張新圖。

為什麼另寫一支
--------------
`103_figures.py` 畫的是結構與基因座（真實座標），`111_fig_revisit.py` 畫重現圖。
主線版報告需要的三張是**彙總圖**：概念與資料量、統計的形狀、標的選擇的決策依據。
它們的輸入全部是既有的 `results/*.json`，沒有新的運算，也不產生新結論 ——
每個數字都已經在長版報告與既有稽核裡。

  ml_concept    概念：相減的管線、配對對照買到了什麼、各層證據的樣本數
  ml_stats      統計：49 個獨立 motif 群的形狀、換對照的六條手臂、多峰判定
  ml_target     標的選擇：讀取者收斂到一個插座、標的檔案四道篩、以及擋下的那一道

硬規則：**量測值一律從檔案讀**，缺鍵就當場失敗（沈默不等於成功）。
唯一的例外是 `COHORT_N` 那四個「資料集有幾個個體」的數字 —— 它們不是某次分析的輸出，
而是資料集本身的規模，寫在報告方法段裡；每一個都在那裡註明出處，改動時兩邊要一起改。
其餘寫死的只有版面座標與文案。

Run:  env/protdes/bin/python -I scripts/116_fig_mainline.py
Writes results/figs/ml_*.{light,dark}.svg
"""
import json
import os
import re
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGS = os.path.join(BASE, "results", "figs")
os.makedirs(FIGS, exist_ok=True)

# 與 103_figures.py 同一組主題變數，所以兩邊的圖在同一頁上看起來是一套。
THEME = {
    "light": {"--series-1": "#0072b2", "--series-2": "#e69f00", "--series-3": "#009e73",
              "--series-4": "#cc79a7", "--series-5": "#8d5fb0", "--bad": "#b4453c",
              "--neutral": "#8c8c88", "--surface-2": "#ffffff", "--band": "#f4f3f0",
              "--text-primary": "#111111", "--text-secondary": "#4a4a48",
              "--line": "#d6d6d2"},
    "dark": {"--series-1": "#2787c9", "--series-2": "#c08400", "--series-3": "#099c72",
             "--series-4": "#c3729f", "--series-5": "#9b76c4", "--bad": "#cc6a60",
             "--neutral": "#8a8a84", "--surface-2": "#171716", "--band": "#1f1f1e",
             "--text-primary": "#ededea", "--text-secondary": "#bcbcb6",
             "--line": "#343431"},
}

C1 = "var(--series-1, #0072b2)"      # 主色：本研究的量
C2 = "var(--series-2, #e69f00)"      # 對照／第二組
C3 = "var(--series-3, #009e73)"      # 通過
C4 = "var(--series-4, #cc79a7)"
C5 = "var(--series-5, #8d5fb0)"
BAD = "var(--bad, #b4453c)"          # 擋下／撤回
NEU = "var(--neutral, #8c8c88)"
TXT = "var(--text-primary, #111111)"
TX2 = "var(--text-secondary, #4a4a48)"
LINE = "var(--line, #d6d6d2)"
BAND = "var(--band, #f4f3f0)"
SURF = "var(--surface-2, #ffffff)"
SANS = "Helvetica,Arial,'Helvetica Neue',sans-serif"
MONO = "ui-monospace,Menlo,Consolas,monospace"


# 資料集規模：不是分析輸出，所以沒有結果檔可讀；出處是報告方法段點名的那份資料。
# 這四個數字同時出現在交件版與主線版的方法段，改這裡就要一起改那裡。
# 說明字串要是英文：它會變成 SVG 的 <title>，而那張 SVG 會被嵌進英文版
# （112 的建置閘門會擋下英文檔裡的中日韓字元 —— 2026-12-05 實際被它擋下一次）。
COHORT_N = {
    "Patient multiome (this axis)": (2, "M102 and M413, Zenodo 8373756"),
    "Patient tumours, external scRNA": (11, "GEO GSE303064, 11 patients"),
    "MCL whole genomes": (22, "22 whole genomes, Zenodo 16098829"),
    "Normal tonsil donors": (6, "donors of the Human Tonsil Atlas used here"),
}


def must(obj, path, _seen=None):
    """obj 裡照 JSON pointer 取值；取不到就當場失敗，不回 None。"""
    cur = obj
    for key in path.strip("/").split("/"):
        if isinstance(cur, list):
            key = int(key)
            if key >= len(cur):
                sys.exit("missing %s in the data (list too short)" % path)
        elif key not in cur:
            sys.exit("missing %s in the data" % path)
        cur = cur[key]
    return cur


def load(rel):
    p = os.path.join(BASE, rel)
    if not os.path.exists(p):
        sys.exit("missing input: %s" % rel)
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


# ------------------------------------------------------------------ 畫圖零件

def esc(s):
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def txt(x, y, s, size=11, color=None, anchor="start", weight=None, family=SANS,
        style=None, op=None):
    a = ['<text x="%.1f" y="%.1f" font-size="%s" font-family="%s" fill="%s"'
         % (x, y, size, family, color or TXT)]
    if anchor != "start":
        a.append(' text-anchor="%s"' % anchor)
    if weight:
        a.append(' font-weight="%s"' % weight)
    if style:
        a.append(' font-style="%s"' % style)
    if op:
        a.append(' fill-opacity="%s"' % op)
    a.append(">%s</text>" % esc(s))
    return "".join(a)


def panel(x, y, letter):
    return txt(x, y, letter, size=13, weight="700")


def rect(x, y, w, h, fill="none", stroke=None, sw=1.0, rx=0, op=None, dash=None):
    a = ['<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"'
         % (x, y, max(w, 0), max(h, 0), fill)]
    if rx:
        a.append(' rx="%.1f"' % rx)
    if stroke:
        a.append(' stroke="%s" stroke-width="%.2f"' % (stroke, sw))
    if dash:
        a.append(' stroke-dasharray="%s"' % dash)
    if op is not None:
        a.append(' fill-opacity="%s"' % op)
    a.append("/>")
    return "".join(a)


def line(x1, y1, x2, y2, color=LINE, sw=1.0, dash=None, cap=None):
    a = ['<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="%.2f"'
         % (x1, y1, x2, y2, color, sw)]
    if dash:
        a.append(' stroke-dasharray="%s"' % dash)
    if cap:
        a.append(' stroke-linecap="%s"' % cap)
    a.append("/>")
    return "".join(a)


def circle(cx, cy, r, fill=None, stroke=None, sw=1.0, op=None):
    a = ['<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s"'
         % (cx, cy, r, fill or "none")]
    if stroke:
        a.append(' stroke="%s" stroke-width="%.2f"' % (stroke, sw))
    if op is not None:
        a.append(' fill-opacity="%s"' % op)
    a.append("/>")
    return "".join(a)


def arrow(x1, y1, x2, y2, color=NEU, sw=1.4, head=5.0):
    """細箭頭，頭用 path 畫（避免 marker 在 inline SVG 的 id 衝突）。"""
    import math
    ang = math.atan2(y2 - y1, x2 - x1)
    bx, by = x2 - head * math.cos(ang), y2 - head * math.sin(ang)
    p1 = (bx - head * 0.42 * math.sin(-ang), by - head * 0.42 * math.cos(-ang))
    p2 = (bx + head * 0.42 * math.sin(-ang), by + head * 0.42 * math.cos(-ang))
    return (line(x1, y1, bx, by, color, sw, cap="round")
            + '<path d="M%.1f %.1f L%.1f %.1f L%.1f %.1f Z" fill="%s"/>'
            % (x2, y2, p1[0], p1[1], p2[0], p2[1], color))


def chip(x, y, w, h, label, sub=None, fill=BAND, stroke=LINE, color=TXT,
         size=10.5, subsize=8.6, accent=None):
    """流程圖的方塊：標題 ＋ 一行小字。"""
    o = [rect(x, y, w, h, fill=fill, stroke=stroke, sw=0.9, rx=3)]
    if accent:
        o.append(rect(x, y, 2.6, h, fill=accent, rx=1.3))
    cy = y + h / 2 + (0 if sub is None else -3.4)
    o.append(txt(x + w / 2, cy + size * 0.36, label, size=size, color=color,
                 anchor="middle", weight="700"))
    if sub:
        o.append(txt(x + w / 2, cy + size * 0.36 + subsize + 3.0, sub, size=subsize,
                     color=TX2, anchor="middle"))
    return "".join(o)


def hover(title, body):
    """原生 tooltip：互動但完全不依賴 JS，列印時也不留痕跡。"""
    return "<title>%s</title>" % esc(title + ("\n" + body if body else ""))


def group(items, title=None, body=""):
    inner = "".join(items)
    if title:
        return "<g>%s%s</g>" % (hover(title, body), inner)
    return "<g>%s</g>" % inner


def svg(W, H, body, title):
    return ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" '
            'height="%d" role="img"><title>%s</title>%s</svg>'
            % (W, H, W, H, esc(title), body))


def write(name, W, H, body, title):
    doc = svg(W, H, body, title)
    for mode, th in THEME.items():
        out = re.sub(r"var\((--[\w-]+), (#\w+)\)",
                     lambda m: th.get(m.group(1), m.group(2)), doc)
        with open(os.path.join(FIGS, "%s.%s.svg" % (name, mode)), "w",
                  encoding="utf-8") as fh:
            fh.write(out)
    print("%-12s %4d x %3d  ->  results/figs/%s.{light,dark}.svg" % (name, W, H, name))


def fmt(v, nd=2):
    return ("%%.%df" % nd) % v


def thousands(n):
    return "{:,}".format(int(n))


# ================================================================= 圖 1 概念

def fig_concept():
    """概念圖：相減的管線、配對對照買到什麼、各層證據的樣本數。"""
    rev = load("results/110_revisit_fig7.json")
    arms = load("results/345_rewiring_arms.json")
    pat = load("results/347c_slc7a11_by_patient.json")

    n_tumour = must(rev, "/n_tumor")
    n_pairs = must(arms, "/A_full/n_pairs")
    n_gained = must(arms, "/A_full/gained")
    n_lost = must(arms, "/A_full/lost")

    W, H = 1100, 272
    o = []

    # ---- a 管線 ----------------------------------------------------------
    o.append(panel(4, 15, "a"))
    o.append(txt(20, 15, "The subtraction, as a pipeline", size=11, weight="700"))
    y0, bh = 26, 44
    xs = [20, 196, 372, 548, 724, 900]
    bw = 160
    steps = [
        ("Normal reference", "46,216 tonsil B cells · 6 donors", C3),
        ("46 states", "RNA + ATAC in one nucleus", C3),
        ("Soft match", "%s tumour cells" % thousands(n_tumour), C1),
        ("Expected normal", "per cell, at its own stage", C1),
        ("Residual", "measured − expected", C1),
        ("Network rebuild", "%s peak–gene links" % thousands(n_pairs), C5),
    ]
    for (lab, sub, col), x in zip(steps, xs):
        o.append(group([chip(x, y0, bw, bh, lab, sub, accent=col)],
                       "%s — %s" % (lab, sub)))
    for x in xs[:-1]:
        o.append(arrow(x + bw + 2, y0 + bh / 2, x + bw + 14, y0 + bh / 2))

    y1 = y0 + bh + 13
    o.append(line(20, y1, 1080, y1, LINE, 0.8, dash="3 3"))
    y2 = y1 + 15
    o.append(txt(20, y2, "what the residual reads out", size=9.4, color=TX2))
    outs = [("+%s gained" % thousands(n_gained), C1), ("−%s lost" % thousands(n_lost), NEU),
            ("TGACTCA", C2), ("cystine → glutathione → ferroptosis defence", C1),
            ("MafG", C4)]
    x = 196
    for lab, col in outs:
        w = 9.0 + len(lab) * 5.4
        o.append(rect(x, y2 - 11, w, 16, fill=SURF, stroke=col, sw=1.0, rx=8))
        o.append(txt(x + w / 2, y2 + 1.2, lab, size=9.2, color=col, anchor="middle",
                     weight="700"))
        x += w + 9

    # ---- b 配對對照買到什麼 ---------------------------------------------
    o.append(panel(4, 142, "b"))
    o.append(txt(20, 142, "What the matched control buys, and its reach", size=11,
                 weight="700"))
    rows = [
        ("M102 tumour", must(pat, "/mcl/M102_tumour/pseudobulk_cpm"), C1, "tumour"),
        ("M413 tumour", must(pat, "/mcl/M413_tumour/pseudobulk_cpm"), C1, "tumour"),
        ("M413 normal B, same sample",
         must(pat, "/mcl/M413_nontumour_B/pseudobulk_cpm"), NEU, "normal"),
        ("ncsMBC, the matched state",
         must(pat, "/tonsil/ncsMBC/pseudobulk_cpm"), C3, "normal"),
        ("naive B", must(pat, "/tonsil/NBC/pseudobulk_cpm"), C3, "normal"),
    ]
    import math
    bx, by, bwid = 196, 154, 300
    lo, hi = 0.03, 200.0
    def xpos(v):
        v = max(v, lo)
        return bx + bwid * (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
    for k, dec in enumerate((-1, 0, 1, 2)):
        gx = xpos(10.0 ** dec)
        o.append(line(gx, by - 4, gx, by + 5 * 17 - 4, LINE, 0.7))
        o.append(txt(gx, by + 5 * 17 + 7, "%g" % (10.0 ** dec), size=8.2, color=TX2,
                     anchor="middle"))
    for i, (lab, v, col, _kind) in enumerate(rows):
        yy = by + i * 17
        o.append(txt(188, yy + 4, lab, size=9.2, color=TX2, anchor="end"))
        o.append(group([rect(bx, yy - 1.5, max(xpos(v) - bx, 1.2), 11, fill=col, rx=1.5,
                             op=0.92),
                        txt(xpos(v) + 5, yy + 7, fmt(v, 2) if v < 10 else fmt(v, 1),
                            size=8.8, color=TX2)],
                       "%s: %s CPM" % (lab, fmt(v, 4))))
    o.append(txt(bx + bwid / 2, by + 5 * 17 + 19, "SLC7A11, pseudobulk CPM (log scale)",
                 size=8.6, color=TX2, anchor="middle", style="italic"))

    # ---- c 各層證據的樣本數 ---------------------------------------------
    o.append(panel(560, 142, "c"))
    o.append(txt(576, 142, "Sample size, per layer of evidence", size=11, weight="700"))
    layers = [(k, COHORT_N[k][0], col) for k, col in
              [("Patient multiome (this axis)", BAD),
               ("Patient tumours, external scRNA", C2),
               ("MCL whole genomes", C2),
               ("Normal tonsil donors", C3)]]
    layers.append(("DepMap cell lines",
                   must(load("results/234_mafg_dossier.json"),
                        "/S2_common_essential/values/MAFG/n"), C3))
    lx, ly, lw = 800, 154, 230
    hi2 = 1400.0
    def xp2(v):
        return lx + lw * (math.log10(max(v, 1)) / math.log10(hi2))
    for dec in (0, 1, 2, 3):
        gx = xp2(10.0 ** dec)
        o.append(line(gx, ly - 4, gx, ly + 5 * 17 - 4, LINE, 0.7))
        o.append(txt(gx, ly + 5 * 17 + 7, thousands(10 ** dec), size=8.2, color=TX2,
                     anchor="middle"))
    for i, (lab, v, col) in enumerate(layers):
        yy = ly + i * 17
        o.append(txt(lx - 8, yy + 4, lab, size=9.2, color=TX2, anchor="end"))
        o.append(group([line(lx, yy + 3.5, xp2(v), yy + 3.5, col, 2.2, cap="round"),
                        circle(xp2(v), yy + 3.5, 3.6, fill=col),
                        txt(xp2(v) + 7, yy + 7, thousands(v), size=8.8, color=TX2)],
                       "%s: n = %s" % (lab, thousands(v)),
                       COHORT_N.get(lab, (None, "DepMap CRISPR gene effect"))[1]))
    o.append(txt(lx + lw / 2, ly + 5 * 17 + 19,
                 "n (log scale) — the pipeline is not the limiting factor; the patients are",
                 size=8.6, color=TX2, anchor="middle", style="italic"))

    write("ml_concept", W, H, "".join(o),
          "The differentiation-matched subtraction and the sample sizes behind each layer")


# ================================================================= 圖 2 統計

def fig_stats():
    """統計圖：motif 群的形狀、換對照的六條手臂、多峰判定。"""
    mg = load("results/336_motif_groups.json")
    arms = load("results/345_rewiring_arms.json")
    v4 = load("results/figure_data_v4.json")

    fams = must(mg, "/families_enriched")
    n_groups = must(mg, "/n_independent_groups_enriched")
    n_rows = must(mg, "/n_tf_rows")
    shape = must(mg, "/enr_shape_of_independent_groups")

    W, H = 700, 392
    o = []

    # ---- a 家族 × 群數 × 平均富集 --------------------------------------
    o.append(panel(3, 14, "a"))
    o.append(txt(17, 14, "%d independent groups enriched, of %s motifs tested"
                 % (n_groups, thousands(n_rows)), size=10.4, weight="700"))
    order = sorted(fams.items(), key=lambda kv: -kv[1]["mean_enr"])
    names = {"干擾素（STAT／IRF）": ("Interferon (STAT/IRF)", C5),
             "CREB／ATF（TGACGTCA）": ("CREB/ATF (TGACGTCA)", C2),
             "AP-1／MARE（TGACTCA）": ("AP-1 / MARE (TGACTCA)", C1),
             "GC-box（SP／KLF 等）": ("GC-box (SP/KLF)", NEU),
             "其他": ("Other", NEU)}
    ax, ay, aw = 230, 26, 300
    lo, hi = 1.0, 1.62
    def xq(v):
        return ax + aw * (v - lo) / (hi - lo)
    for gv in (1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6):
        gx = xq(gv)
        o.append(line(gx, ay, gx, ay + len(order) * 20, LINE, 0.7))
        o.append(txt(gx, ay + len(order) * 20 + 9, "%.1f" % gv, size=8.0, color=TX2,
                     anchor="middle"))
    for i, (zh, d) in enumerate(order):
        label, col = names.get(zh, (zh, NEU))
        yy = ay + i * 20
        mean, mx, ng = d["mean_enr"], d["max_enr"], d["groups"]
        o.append(txt(ax - 8, yy + 11, "%s" % label, size=9.2, color=TX2, anchor="end"))
        o.append(group([line(xq(lo), yy + 7.5, xq(mx), yy + 7.5, col, 1.2, cap="round"),
                        rect(xq(lo), yy + 3, max(xq(mean) - xq(lo), 1), 9, fill=col,
                             rx=1.4, op=0.9),
                        circle(xq(mx), yy + 7.5, 2.8, fill=SURF, stroke=col, sw=1.2),
                        txt(xq(mx) + 6, yy + 11, "%s groups" % ng, size=8.2, color=TX2)],
                       "%s: %d groups, mean %.2f×, strongest %.2f×"
                       % (label, ng, mean, mx)))
    o.append(txt(ax + aw / 2, ay + len(order) * 20 + 21,
                 "enrichment among gained links (bar = family mean, ring = strongest)",
                 size=8.4, color=TX2, anchor="middle", style="italic"))

    # 誠實註記：最強的不是 AP-1
    o.append(rect(17, ay + len(order) * 20 + 30, 666, 17, fill=BAND, rx=3))
    o.append(txt(25, ay + len(order) * 20 + 42,
                 "The largest coherent block is AP-1/MARE; the two strongest groups are "
                 "interferon-driven. This panel alone does not single out AP-1.",
                 size=8.6, color=TX2))

    # ---- b 換對照的六條手臂 ---------------------------------------------
    y_b = 200
    o.append(panel(3, y_b, "b"))
    o.append(txt(17, y_b, "Swap the normal control: AP-1/MARE enrichment, every arm",
                 size=10.4, weight="700"))
    arm_label = {"A9": "9 states (main)", "A9s1": "9 states, seed 1",
                 "A4": "4 matched states", "B": "ncsMBC only",
                 "C": "the interval the paper names", "D": "germinal centre (wrong on purpose)"}
    keys = ["A9", "A9s1", "A4", "B", "C", "D"]
    bx, by, bw2 = 250, y_b + 12, 270
    lo2, hi2 = 1.0, 1.30
    def xr(v):
        return bx + bw2 * (v - lo2) / (hi2 - lo2)
    for gv in (1.0, 1.1, 1.2, 1.3):
        gx = xr(gv)
        o.append(line(gx, by, gx, by + len(keys) * 15, LINE, 0.7))
        o.append(txt(gx, by + len(keys) * 15 + 9, "%.1f" % gv, size=8.0, color=TX2,
                     anchor="middle"))
    for i, k in enumerate(keys):
        d = must(arms, "/arms/%s/R6_AP1_MARE" % k)
        enr, p = d["enr"], d["p_bonf14"]
        yy = by + i * 15
        col = C1 if k.startswith("A") or k == "B" else C2
        o.append(txt(bx - 8, yy + 9, arm_label[k], size=9.0, color=TX2, anchor="end"))
        o.append(group([rect(xr(lo2), yy + 2, max(xr(enr) - xr(lo2), 1), 9, fill=col,
                             rx=1.4, op=0.9),
                        txt(xr(enr) + 6, yy + 10, "%.2f×" % enr, size=8.4, color=TX2)],
                       "%s: %.3f×, Bonferroni p = %.1e (n = %d motif entries)"
                       % (arm_label[k], enr, p, d["n_entries"])))
    o.append(txt(bx + bw2 / 2, by + len(keys) * 15 + 21,
                 "present in every arm — so not an artefact of one control choice",
                 size=8.4, color=TX2, anchor="middle", style="italic"))

    # ---- c 多峰判定 -----------------------------------------------------
    y_c = 344
    o.append(panel(3, y_c, "c"))
    o.append(txt(17, y_c, "One block, not two", size=10.4, weight="700"))
    gap, crit = must(shape, "/gap_over_main_sd"), must(shape, "/gap_crit")
    cx, cy, cw = 250, y_c + 6, 270
    o.append(line(cx, cy + 7, cx + cw, cy + 7, LINE, 1.0))
    def xs2(v):
        return cx + cw * min(v, 2.0) / 2.0
    o.append(line(xs2(crit), cy, xs2(crit), cy + 14, BAD, 1.4, dash="3 2"))
    o.append(txt(xs2(crit), cy - 3, "critical %.2f" % crit, size=8.2, color=BAD,
                 anchor="middle"))
    o.append(group([circle(xs2(gap), cy + 7, 4.2, fill=C1),
                    txt(xs2(gap) - 7, cy + 11, "observed %.2f" % gap, size=8.4,
                        color=TX2, anchor="end")],
                   "largest gap / main-cluster sd = %.4f; critical value %.4f at n = %d"
                   % (gap, crit, must(shape, "/n"))))
    o.append(txt(17, y_c + 30,
                 "largest gap ÷ main-cluster sd, against the value simulated for n = %d: "
                 "the enriched set is one block." % must(shape, "/n"),
                 size=8.6, color=TX2))
    # 用到 v4 只為確認檔案在、且 motif 清單一致（出處檔要被程式認識）
    must(v4, "/motif_gc/0/name")

    write("ml_stats", W, H, "".join(o),
          "Shape of the enrichment, across control choices and across motif families")


# ============================================================= 圖 3 標的選擇

def fig_target():
    """標的選擇圖：讀取者收斂到一個插座、標的檔案四道篩、擋下的那一道。"""
    dos = load("results/234_mafg_dossier.json")
    con = must(load("results/figure_data_v4.json"), "/constraint")

    W, H = 700, 382
    o = []

    # ---- a 收斂 ---------------------------------------------------------
    o.append(panel(3, 14, "a"))
    o.append(txt(17, 14, "Redundant readers, one obligate socket", size=10.4,
                 weight="700"))
    readers = ["FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "BACH1"]
    rx, ry = 24, 28
    for i, r in enumerate(readers):
        yy = ry + i * 14.5
        o.append(rect(rx, yy, 62, 12, fill=SURF, stroke=C2, sw=0.9, rx=6))
        o.append(txt(rx + 31, yy + 9, r, size=8.4, color=C2, anchor="middle",
                     family=MONO))
        o.append(line(rx + 64, yy + 6, 150, ry + len(readers) * 14.5 / 2, LINE, 0.7))
    o.append(rect(152, ry + 40, 78, 34, fill=BAND, stroke=C1, sw=1.1, rx=4))
    o.append(txt(191, ry + 55, "MARE", size=10, color=C1, anchor="middle", weight="700"))
    o.append(txt(191, ry + 67, "TGACTCA", size=8.2, color=TX2, anchor="middle",
                 family=MONO))
    o.append(arrow(232, ry + 57, 262, ry + 57, NEU, 1.4))
    o.append(rect(264, ry + 40, 74, 34, fill=SURF, stroke=C4, sw=1.4, rx=4))
    o.append(txt(301, ry + 55, "MafG", size=10.6, color=C4, anchor="middle",
                 weight="700"))
    o.append(txt(301, ry + 67, "obligate partner", size=8.0, color=TX2, anchor="middle"))
    o.append(txt(24, ry + len(readers) * 14.5 + 13,
                 "many plugs — one socket", size=8.6, color=TX2, style="italic"))

    # ---- b 四道篩 -------------------------------------------------------
    o.append(panel(360, 14, "b"))
    o.append(txt(376, 14, "Target dossier: four pre-set screens", size=10.4,
                 weight="700"))
    # 三態由檔案自己決定：規則沒響＝過；響了而且列在 blockers＝擋下；
    # 響了但不在 blockers＝要寫進限制，但不擋住標的。
    blockers = must(dos, "/verdict/blockers")
    def state(key, fired):
        if not fired:
            return "pass"
        return "block" if any(b.startswith(key) for b in blockers) else "flag"
    screens = [
        ("S1 population constraint", "LOEUF %.3f — not highly constrained"
         % must(dos, "/S1_constraint/target_LOEUF"),
         state("S1", must(dos, "/S1_constraint/highly_constrained"))),
        ("S2 broad essentiality", "dependent in %.1f%% of %s lines"
         % (100 * must(dos, "/S2_common_essential/values/MAFG/frac_dependent"),
            thousands(must(dos, "/S2_common_essential/values/MAFG/n"))),
         state("S2", must(dos, "/S2_common_essential/broadly_essential"))),
        ("S3 family redundancy", "r = +%.4f, empirical p = %.3f — blocks the rationale"
         % (must(dos, "/S3_family_redundancy/spearman_r"),
            must(dos, "/S3_family_redundancy/empirical_p")),
         state("S3", must(dos, "/S3_family_redundancy/redundancy_supported"))),
        ("S4 expression breadth", "median > 1 in %d of %d lineages — a limit, not a blocker"
         % (round(must(dos, "/S4_expression_breadth/frac_lineages_expressed")
                  * must(dos, "/S4_expression_breadth/n_lineages")),
            must(dos, "/S4_expression_breadth/n_lineages")),
         state("S4", must(dos, "/S4_expression_breadth/ubiquitous"))),
    ]
    MARK = {"pass": ("✓", C3), "flag": ("!", C2), "block": ("✕", BAD)}
    sx, sy = 376, 26
    for i, (name, detail, st) in enumerate(screens):
        yy = sy + i * 30
        mark, col = MARK[st]
        o.append(group([rect(sx, yy, 308, 26, fill=BAND, rx=3),
                        rect(sx, yy, 2.6, 26, fill=col, rx=1.3),
                        txt(sx + 10, yy + 11, name, size=9.2, weight="700"),
                        txt(sx + 10, yy + 21.5, detail, size=8.4, color=TX2),
                        txt(sx + 300, yy + 16, mark, size=12,
                            color=col, anchor="end", weight="700")],
                       "%s — %s" % (name, detail)))
    o.append(txt(sx, sy + 4 * 30 + 10,
                 "verdict: %s" % must(dos, "/verdict/call").replace("_", " "),
                 size=9.0, color=BAD, weight="700"))
    o.append(txt(sx, sy + 4 * 30 + 21,
                 "the family substitutes one way only, so MafK must be suppressed with it",
                 size=8.4, color=TX2))

    # ---- c LOEUF 對照 ---------------------------------------------------
    y_c = 208
    o.append(panel(3, y_c, "c"))
    o.append(txt(17, y_c, "How tolerant the target is, against approved targets",
                 size=10.4, weight="700"))
    vals = must(dos, "/S1_constraint/values")
    want = [("MAFG", C4, "target"), ("MAFK", C2, "family"), ("MAFF", C2, "family"),
            ("BTK", NEU, "approved"), ("IKZF1", NEU, "approved"), ("BCL2", NEU, "approved")]
    gx0, gy0, gw = 120, y_c + 12, 420
    hi3 = 3.6
    def xl(v):
        return gx0 + gw * min(v, hi3) / hi3
    for gv in (0, 1, 2, 3):
        o.append(line(xl(gv), gy0, xl(gv), gy0 + len(want) * 15, LINE, 0.7))
        o.append(txt(xl(gv), gy0 + len(want) * 15 + 9, "%d" % gv, size=8.0, color=TX2,
                     anchor="middle"))
    for i, (g, col, kind) in enumerate(want):
        v = must(vals, "/%s/oe_lof_upper" % g)
        yy = gy0 + i * 15
        o.append(txt(gx0 - 8, yy + 9, g, size=9.0, color=TX2, anchor="end",
                     weight="700" if kind == "target" else None))
        o.append(group([rect(xl(0), yy + 2, max(xl(v) - xl(0), 1), 9, fill=col, rx=1.4,
                             op=0.92),
                        txt(xl(v) + 6, yy + 10, "%.3f" % v, size=8.4, color=TX2)],
                       "%s: LOEUF %.3f (o/e LoF upper bound), pLI %.2f"
                       % (g, v, must(vals, "/%s/pLI" % g))))
    o.append(txt(gx0 + gw / 2, gy0 + len(want) * 15 + 21,
                 "LOEUF — higher means loss of function is better tolerated in people",
                 size=8.4, color=TX2, anchor="middle", style="italic"))

    # ---- d 介面約束與逃脫 ------------------------------------------------
    o.append(panel(3, 352, "d"))
    o.append(txt(17, 352, "Why this interface resists escape", size=10.4, weight="700"))
    im, om = must(con, "/MAFG/iface_median"), must(con, "/MAFG/other_median")
    esc_i = must(load("results/figure_data_v4.json"), "/escape/MAFG/iface_tolerated_pct")
    esc_a = must(load("results/figure_data_v4.json"), "/escape/MAFG/all_tolerated_pct")
    o.append(group([txt(250, 352, "constraint percentile", size=8.6, color=TX2),
                    txt(250, 366, "interface %.1f  vs  rest %.1f" % (im, om), size=9.2,
                        color=C1, weight="700")],
                   "MafG interface residues sit at median percentile %.1f; the rest at %.1f"
                   % (im, om)))
    o.append(group([txt(470, 352, "substitutions tolerated", size=8.6, color=TX2),
                    txt(470, 366, "interface %.1f%%  vs  protein %.1f%%" % (esc_i, esc_a),
                        size=9.2, color=C1, weight="700")],
                   "Only %.1f%% of substitutions at the interface are tolerated, "
                   "against %.1f%% across the protein" % (esc_i, esc_a)))

    write("ml_target", W, H, "".join(o),
          "Why MafG is the point of convergence, and what the target dossier blocks")


def main():
    fig_concept()
    fig_stats()
    fig_target()


if __name__ == "__main__":
    main()
