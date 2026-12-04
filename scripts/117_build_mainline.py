#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把主線版報告建成兩個單語言、可獨立開啟的 HTML。

和 `112_build_report.py` 的關係
-------------------------------
**規則一份，不複製。** 本支把 112 當成函式庫用（語言切除、圖檔內嵌、痕跡掃描、
結論稽核配對、出處閘門、第六節判定計數），只換三樣東西：

    樣板   docs/report_mainline_template.html   （112 用 docs/report_template.html）
    圖     六張（多了 ml_concept／ml_stats／ml_target）
    輸出   FINAL_REPORT.html / FINAL_REPORT.zh.html（繳交用；英文那份是交出去的）

所以兩份交件產物共用同一套閘門：任何一個數字指不到未被推翻的出處，兩邊都建不出來。
112 的既有行為完全不變（本支不寫回它的檔案，只在記憶體裡換掉三個模組變數）。

多出來的一步：`{{GIF_MAFG}}` 會換成內嵌 base64 的旋轉動畫（只在螢幕上顯示，
列印時由 CSS 隱藏），讓 HTML 版不必依賴任何外部檔案。

Run:  env/tonsilmcl/bin/python -I scripts/117_build_mainline.py
"""
import base64
import importlib.util
import os
import re
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HERE = os.path.join(BASE, "scripts")
TPL = os.path.join(BASE, "docs", "report_mainline_template.html")
GIF = os.path.join(BASE, "results", "figs", "mafg_rotation.gif")

FIG = {
    "FIG_CONCEPT": "ml_concept.light.svg",
    "FIG_REVISIT": "revisit.light.svg",
    "FIG_STATS": "ml_stats.light.svg",
    "FIG_LOCUS": "locus_slc7a11.light.svg",
    "FIG_TARGET": "ml_target.light.svg",
    "FIG_STRUCTURES": "structures.light.svg",
}

BUILDS = {
    "en": ("FINAL_REPORT.html", "en", "en",
           "A differentiation-matched pipeline for mantle cell lymphoma"),
    "zh-Hant": ("FINAL_REPORT.zh.html", "zh", "zh-Hant",
                "套細胞淋巴瘤的分化配對分析管線"),
}


def load_112():
    path = os.path.join(HERE, "112_build_report.py")
    if not os.path.exists(path):
        sys.exit("missing scripts/112_build_report.py, which this script reuses")
    spec = importlib.util.spec_from_file_location("build112", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def gif_tag():
    """旋轉動畫內嵌成 data URI：單檔、離線、不依賴 results/ 還在不在。"""
    if not os.path.exists(GIF):
        sys.exit("missing %s; run scripts/103_figures.py" % GIF)
    with open(GIF, "rb") as fh:
        b64 = base64.b64encode(fh.read()).decode("ascii")
    return ('<img src="data:image/gif;base64,%s" alt="One turn of the MafG-NRF2-DNA '
            'complex from the 7X5E coordinates">' % b64)


def main():
    m = load_112()

    # 讓 112 呼叫出去的子程序（115 出處閘門）也看同一份樣板
    os.environ["REPORT_TEMPLATE"] = TPL
    m.TPL, m.FIG, m.BUILDS = TPL, FIG, BUILDS

    if not os.path.exists(TPL):
        sys.exit("missing %s" % TPL)
    tpl = open(TPL, encoding="utf-8").read()

    # 以下順序與 112.main() 相同；規則本身都在 112／115／313 裡，這裡只照順序呼叫。
    m.check_no_traces()
    m.check_conclusion_audits()
    m.check_claim_provenance()
    total, tally = m.count_verdicts()
    m.check_quoted(total, tally)
    m.check_story_count()

    subs = [("N_ENTRIES_WORD", m.spell(total)), ("N_ENTRIES", str(total))]
    subs += [(m.CLASS_TOKEN[k], str(tally[k])) for k in m.CLASSES]
    for token, value in subs:
        tpl, k = re.subn(r"\{\{%s\}\}" % token, value, tpl)
        if not k:
            sys.exit("the template no longer carries {{%s}}; put it back or drop this "
                     "substitution" % token)

    tpl, k = re.subn(r"\{\{GIF_MAFG\}\}", lambda _m: gif_tag(), tpl)
    if k != 1:
        sys.exit("the template must carry exactly one {{GIF_MAFG}}; found %d" % k)

    for lang in BUILDS:
        m.build(tpl, lang)
    print("test record: %d entries in REPORT_v3.md section 6 (%s)"
          % (total, "、".join("%s %d" % (k, tally[k]) for k in m.CLASSES)))


if __name__ == "__main__":
    main()
