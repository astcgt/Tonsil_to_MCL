#!/usr/bin/env python
"""步驟 114：用真正的瀏覽器引擎渲染交件版並數頁數。

`113_estimate_pages.py` 是**估算器**：它自己算字寬、行高與元素高度，
所以它說「96%、放得下」只是估計。交件的硬性條件是「每語言五頁 A4」，
而那件事只有排版引擎能回答。

**為什麼用 Chromium**：負責人驗收時會用瀏覽器的列印預覽，
而 Chromium 就是那個引擎。WeasyPrint 之類的替代品是另一套分頁實作，
在「某一頁剛好要滿」的邊界上可能給出不同答案 —— 而那正是我們關心的情況。

環境（2026-12-02 建立，負責人同意裝）：
    env/render            python 3.11 ＋ playwright ＋ pypdf
    env/render/browsers   playwright 下載的 chrome-headless-shell
    env/render/lib        `xorg-libxdamage`（Chromium 唯一缺的系統函式庫；
                          `playwright install-deps` 要 root，conda-forge 這個不用）
必須設 `LD_LIBRARY_PATH=env/render/lib`，否則 Chromium 起不來。

用法：
    scripts/114_render_check.py            # 檢查兩個語言版本
    scripts/114_render_check.py --keep <目錄>   # 同時留下 PDF

結束碼：0 兩個都正好五頁；1 有不符。
"""
import argparse
import os
import pathlib
import sys
import tempfile

BASE = pathlib.Path("/raid/jupyter-alz.ee09/Tonsil_to_MCL")
RENDER_ENV = BASE / "env" / "render"
DEFAULT_TARGETS = ("REPORT_assignment.html", "REPORT_assignment.zh.html")
WANT_PAGES = 5
A4_PT = (595, 842)          # 595.28 × 841.89，容許 1 pt 誤差
TOL_PT = 2.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", help="把 PDF 留在這個目錄")
    ap.add_argument("files", nargs="*", help="要檢查的 HTML（預設為交件版兩份）")
    a = ap.parse_args()
    targets = tuple(a.files) if a.files else DEFAULT_TARGETS

    # 這兩個環境變數不設就起不來，所以在程式裡確認而不是靠呼叫者記得
    os.environ.setdefault("PLAYWRIGHT_BROWSERS_PATH", str(RENDER_ENV / "browsers"))
    ld = str(RENDER_ENV / "lib")
    if ld not in os.environ.get("LD_LIBRARY_PATH", ""):
        sys.exit("[114] 要先設 LD_LIBRARY_PATH=%s（Chromium 缺 libXdamage.so.1）" % ld)

    from playwright.sync_api import sync_playwright
    from pypdf import PdfReader

    out_dir = a.keep or tempfile.mkdtemp(prefix="render114_")
    os.makedirs(out_dir, exist_ok=True)
    bad = []
    with sync_playwright() as pw:
        br = pw.chromium.launch()
        pg = br.new_page()
        for f in targets:
            src = BASE / f
            if not src.exists():
                bad.append("%s 不存在" % f)
                continue
            pg.goto(src.as_uri(), wait_until="load")
            pg.emulate_media(media="print")
            out = os.path.join(out_dir, f.replace(".html", ".pdf"))
            pg.pdf(path=out, format="A4", print_background=True,
                   prefer_css_page_size=True)
            r = PdfReader(out)
            n = len(r.pages)
            box = r.pages[0].mediabox
            w, h = float(box.width), float(box.height)
            size_ok = (abs(w - A4_PT[0]) <= TOL_PT and abs(h - A4_PT[1]) <= TOL_PT)
            ok = (n == WANT_PAGES) and size_ok
            print("  %-28s %d 頁  %.0f×%.0f pt  %s"
                  % (f, n, w, h, "過" if ok else "**不過**"))
            if n != WANT_PAGES:
                bad.append("%s 是 %d 頁，要 %d 頁" % (f, n, WANT_PAGES))
            if not size_ok:
                bad.append("%s 的頁面不是 A4（%.0f×%.0f pt）" % (f, w, h))
        br.close()
    if a.keep:
        print("  PDF 留在 %s" % out_dir)
    if bad:
        print("\n*** 不過：%s ***" % "；".join(bad))
        return 1
    print("\n兩個語言版本都正好 %d 頁 A4（真實排版，不是估算）" % WANT_PAGES)
    return 0


if __name__ == "__main__":
    sys.exit(main())
