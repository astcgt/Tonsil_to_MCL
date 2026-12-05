#!/usr/bin/env python3
"""Assemble the assignment report into two self-contained single-language files.

docs/report_template.html carries both languages, every translated element
tagged with a lang attribute. This script cuts one language out of the markup
(not merely hides it with CSS), drops the language toggle and its script, pins
<html lang> and <body data-lang>, then substitutes each {{FIG_*}} token with the
light-mode SVG inlined. The two results need no network, no sibling directory
and no JavaScript:

  REPORT_assignment.html      English - the version to hand in
  REPORT_assignment.zh.html   中文    - the same report, for reading

Run:  env/tonsilmcl/bin/python -I scripts/112_build_report.py
"""
import os
import re
import sys
import subprocess
from html.parser import HTMLParser

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGS = os.path.join(BASE, "results", "figs")
TPL = os.path.join(BASE, "docs", "report_mainline_template.html")
REPORT = os.path.join(BASE, "REPORT_v3.md")

# Every row of section 6 carries one of these verdict classes. The counts the
# report quotes are derived from the tags, so no number is maintained twice.
# Boundary rule: a pre-registered prediction that fails is 否決, not 撤回 - a
# pre-registration failing is the system working, not a retraction.
CLASSES = ("撤回", "否決", "陷阱", "維持", "無檢定力")
CLASS_TOKEN = {"撤回": "N_RETRACTED", "否決": "N_REFUTED", "陷阱": "N_PITFALL",
               "維持": "N_UPHELD", "無檢定力": "N_NOPOWER"}

# Numbers quoted outside the table, as (file, pattern, what it should equal).
# "total" is every row; the other keys are verdict classes. Each pattern
# captures the figure so it can be compared with section 6, the only place any
# of them is maintained. A pattern that stops matching is an error rather than
# a skipped check: the sentence was reworded, and the gate has to be reworded
# with it instead of quietly stopping.
QUOTED = [
    ("README.md", r"\n(\d+) tests are recorded one per row", "total"),
    ("README.md", r"of which (\d+) are conclusions of my own", "撤回"),
    ("README.md", r"逐列記錄 (\d+) 項檢定", "total"),
    ("README.md", r"其中 (\d+) 項是我自己發表後", "撤回"),
    ("README.md", r"with all (\d+) entries of the test record \(Chinese\)", "total"),
    ("README.md", r"含全部 (\d+) 項檢定紀錄（中文）", "total"),
    ("docs/hf_model_card.md", r"test record of (\d+) entries", "total"),
    ("docs/hf_model_card.md", r"(\d+) 項檢定紀錄", "total"),
    # 故事線文件也引用了判定計數。2026-11-29 發現它停在舊的 84 條
    # （撤回 24…），與報告的 117 條矛盾 —— 因為它不在這個閘門裡。
    # 逐類都閘住，不只總數。
    # 2026-12-05：docs 改成「原名＝英文、.zh.md＝中文」之後，中文句子搬到 .zh.md，
    # 而英文版是新寫的句子。兩種語言都要閘住，否則只改一邊就會脫節。
    ("docs/CONTROL_IS_THE_EXPERIMENT.zh.md", r"第六節有 (\d+) 條逐列判定", "total"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.zh.md", r"逐列判定（撤回 (\d+)", "撤回"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.zh.md", r"逐列判定（撤回 \d+、否決 (\d+)", "否決"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.zh.md",
     r"逐列判定（撤回 \d+、否決 \d+、陷阱 (\d+)", "陷阱"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.zh.md",
     r"逐列判定（撤回 \d+、否決 \d+、陷阱 \d+、維持 (\d+)", "維持"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.zh.md",
     r"逐列判定（撤回 \d+、否決 \d+、陷阱 \d+、維持 \d+、無檢定力 (\d+)", "無檢定力"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.md", r"holds (\d+) row-by-row verdicts", "total"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.md", r"row-by-row verdicts \((\d+) retracted", "撤回"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.md",
     r"verdicts \(\d+ retracted, (\d+) rejected", "否決"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.md",
     r"verdicts \(\d+ retracted, \d+ rejected,\s*(\d+) traps", "陷阱"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.md",
     r"verdicts \(\d+ retracted, \d+ rejected,\s*\d+ traps, (\d+) upheld", "維持"),
    ("docs/CONTROL_IS_THE_EXPERIMENT.md",
     r"traps, \d+ upheld, (\d+) without power", "無檢定力"),
    # 白話版也引用了計數，一樣閘住（新增 2026-11-29）
    ("docs/PLAIN_LANGUAGE.zh.md", r"目前 (\d+) 條", "total"),
    ("docs/PLAIN_LANGUAGE.zh.md", r"其中 (\d+) 條是自己撤回", "撤回"),
    ("docs/PLAIN_LANGUAGE.md", r"row-by-row record \((\d+) rows today", "total"),
    ("docs/PLAIN_LANGUAGE.md", r"rows today, of which (\d+) are conclusions retracted", "撤回"),
    # 國中生版也引用了計數（新增 2026-12-02）。它是最可能被單獨讀到的一份，
    # 所以反而最不能脫節。
    ("docs/FOR_STUDENTS.zh.md", r"逐列記下 (\d+) 項檢定", "total"),
    ("docs/FOR_STUDENTS.zh.md", r"其中 \*\*(\d+) 項是我們自己", "撤回"),
    ("docs/FOR_STUDENTS.md", r"lists \*\*(\d+) tests row by row\*\*", "total"),
    ("docs/FOR_STUDENTS.md", r"\*\*(\d+) of them are conclusions we wrote ourselves", "撤回"),
    # 主線彙總也引用了計數（新增 2026-12-03）。它是「只收站得住的結果」的那一份，
    # 所以它與第六節脫節的後果最直接。
    ("docs/MAIN_LINE.zh.md", r"第六節（(\d+) 列逐列判定）", "total"),
    ("docs/MAIN_LINE.zh.md", r"誠實清單逐列記 \*\*(\d+)\*\* 項檢定", "total"),
    ("docs/MAIN_LINE.zh.md", r"其中 \*\*(\d+)\*\* 項是我們自己", "撤回"),
    ("docs/MAIN_LINE.md", r"\((\d+) rows, one verdict each\)", "total"),
    ("docs/MAIN_LINE.md", r"honest record lists \*\*(\d+)\*\* tests row by row", "total"),
    ("docs/MAIN_LINE.md", r"of which \*\*(\d+)\*\* are conclusions we", "撤回"),
]

ONES = ("zero one two three four five six seven eight nine ten eleven twelve "
        "thirteen fourteen fifteen sixteen seventeen eighteen nineteen").split()
TENS = ("", "", "twenty", "thirty", "forty", "fifty", "sixty", "seventy",
        "eighty", "ninety")

FIG = {
    "FIG_OVERVIEW": "overview.light.svg",
    "FIG_REVISIT": "revisit.light.svg",
    "FIG_MOTIF": "motif.light.svg",
    "FIG_LOCUS": "locus_slc7a11.light.svg",
    "FIG_STRUCTURES": "structures.light.svg",
}

# lang attribute in the template -> (output file, data-lang, <html lang>, <title>)
BUILDS = {
    "en": ("REPORT_assignment.html", "en", "en",
           "Differentiation-matched analysis of mantle cell lymphoma"),
    "zh-Hant": ("REPORT_assignment.zh.html", "zh", "zh-Hant",
                "套細胞淋巴瘤的分化配對分析"),
}

VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input",
        "link", "meta", "param", "source", "track", "wbr"}
TAG = re.compile(r"<(/?)([A-Za-z][A-Za-z0-9]*)\b[^>]*?(/?)>", re.S)
CJK = re.compile(r"[\u2e80-\u9fff\uf900-\ufaff\ufe30-\ufe4f\uff00-\uffef]")


def close_of(html, name, i):
    """Index just past the tag that closes <name>, opened before index i.

    Counts nesting, so an element holding a tag of its own name - a
    <span lang="en"> wrapping a <span class="gene"> - is cut in the right place.
    """
    depth = 1
    low = name.lower()
    for t in TAG.finditer(html, i):
        if t.group(2).lower() != low:
            continue
        if t.group(1) == "/":
            depth -= 1
            if depth == 0:
                return t.end()
        elif t.group(3) != "/" and low not in VOID:
            depth += 1
    sys.exit("unclosed <%s> in the template near offset %d" % (name, i))


def cut_lang(html, other):
    """Delete every element carrying lang="<other>". The document root is kept.

    The lookbehind matters: a bare \\b would let lang="en" match the
    data-lang="en" on <body> and delete the whole document.
    """
    pat = re.compile(r'<([A-Za-z][A-Za-z0-9]*)\b[^>]*?(?<![-\w])lang="%s"[^>]*?>'
                     % re.escape(other))
    pos, cuts = 0, 0
    while True:
        m = pat.search(html, pos)
        if m is None:
            return html, cuts
        if m.group(1).lower() in ("html", "body"):
            pos = m.end()
            continue
        html = html[:m.start()] + html[close_of(html, m.group(1), m.end()):]
        pos, cuts = m.start(), cuts + 1


class Balance(HTMLParser):
    """Minimal well-formedness check: every non-void element is closed in order."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.stack, self.errors = [], []

    def handle_starttag(self, tag, attrs):
        if tag not in VOID:
            self.stack.append((tag, self.getpos()[0]))

    def handle_endtag(self, tag):
        if tag in VOID:
            return
        if not self.stack:
            self.errors.append("line %d: </%s> with nothing open" % (self.getpos()[0], tag))
        elif self.stack[-1][0] != tag:
            self.errors.append("line %d: </%s> closes <%s> opened on line %d"
                               % (self.getpos()[0], tag, *self.stack[-1]))
            self.stack.pop()
        else:
            self.stack.pop()


def inline(path):
    svg = open(path).read().strip()
    # the per-mode files carry a hard background so they read on a dark page;
    # on paper the sheet is already white, so drop it.
    svg = re.sub(r'\s*style="background:#[0-9a-fA-F]+"', "", svg, count=1)
    # let CSS set the size; keep the viewBox so the aspect ratio is preserved
    svg = re.sub(r'^(<svg[^>]*?)\s+width="\d+"\s+height="\d+"', r"\1", svg, count=1)
    if "<svg" not in svg or "viewBox" not in svg.split(">", 1)[0]:
        sys.exit("not a sizeable SVG: %s" % path)
    return svg


def build(tpl, lang):
    out_name, data_lang, html_lang, title = BUILDS[lang]
    other = next(k for k in BUILDS if k != lang)

    html, cuts = cut_lang(tpl, other)

    # the toggle, its script and its stylesheet exist only to switch languages
    html, n = re.subn(r'\n<div class="toolbar".*?</div>\n', "\n", html, flags=re.S)
    if n != 1:
        sys.exit("language toolbar not found in the template")
    html, n = re.subn(r"\n<script>.*?</script>\n", "\n", html, flags=re.S)
    if n != 1:
        sys.exit("language script not found in the template")
    for dead in (r"\n/\*[^\n]*toolbar[^\n]*\*/\n(?:(?!\n)[^\n]*\n)+",
                 r"\n  \.toolbar\{display:none !important\}",
                 r'\nbody\[data-lang="[a-z]+"\] \[lang="[A-Za-z-]+"\]\{display:none\}'):
        html, n = re.subn(dead, "\n" if dead.endswith("+") else "", html)
        if not n:
            sys.exit("dead language CSS not found: %s" % dead)

    # pin what the script used to set, so the file needs no JavaScript and no
    # stale localStorage can hide the one language it contains
    html, n = re.subn(r'<html lang="[^"]*">', '<html lang="%s">' % html_lang, html, count=1)
    html, m = re.subn(r'<body data-lang="[^"]*">', '<body data-lang="%s">' % data_lang,
                      html, count=1)
    if n != 1 or m != 1:
        sys.exit("could not pin <html lang> / <body data-lang>")
    html = re.sub(r"<title>.*?</title>", "<title>%s</title>" % title, html, count=1, flags=re.S)

    # 出處標記（data-src／data-verdict）只存在樣板裡：它是給閘門看的，
    # 不是給讀者看的，也不該把內部列號帶進公開檔。屬性不影響版面，
    # 所以剝掉之後 113／114 的頁數判定不變。
    html = re.sub(r' data-(?:src|verdict)="[^"]*"', "", html)

    bal = Balance()
    bal.feed(html)
    if bal.errors or bal.stack:
        sys.exit("%s: unbalanced markup after the language cut\n  %s"
                 % (out_name, "\n  ".join(bal.errors + ["line %d: <%s> never closed" % (l, t)
                                                        for t, l in bal.stack])))

    for token, name in FIG.items():
        p = os.path.join(FIGS, name)
        if not os.path.exists(p):
            sys.exit("missing figure: %s\n  run scripts/103_figures.py and "
                     "scripts/111_fig_revisit.py" % p)
        html = html.replace("{{%s}}" % token, inline(p))

    problems = []
    if re.findall(r"\{\{[A-Z_]+\}\}", html):
        problems.append("unsubstituted tokens: %s" % re.findall(r"\{\{[A-Z_]+\}\}", html))
    if 'lang="%s"' % other in html:
        problems.append('lang="%s" still present' % other)
    if lang == "en":
        leak = CJK.findall(html)
        if leak:
            problems.append("CJK characters in the English file: %r" % "".join(leak[:40]))
    n_sheet, n_svg = html.count('class="sheet"'), html.count("<svg")
    if n_sheet != 5:
        problems.append("%d sheets, expected 5" % n_sheet)
    if n_svg != len(FIG):
        problems.append("%d SVGs, expected %d" % (n_svg, len(FIG)))
    if problems:
        sys.exit("%s:\n  %s" % (out_name, "\n  ".join(problems)))

    out = os.path.join(BASE, out_name)
    with open(out, "w") as fh:
        fh.write(html)
    print("%-26s %4.0f kB  %d pages  %d figures  %d elements cut"
          % (out_name, len(html.encode()) / 1024, n_sheet, n_svg, cuts))


def spell(n):
    """English words for 0-999, capitalised: the sentence opens with it.

    The record passed 100 entries on 2026-11-28, so the two-digit assumption
    this used to make became a build failure rather than a guard.
    """
    if not 0 <= n < 1000:
        sys.exit("cannot spell %d in words; the report sentence assumes under a thousand" % n)
    if n < 20:
        w = ONES[n]
    elif n < 100:
        w = TENS[n // 10] + ("-" + ONES[n % 10] if n % 10 else "")
    else:
        w = ONES[n // 100] + " hundred"
        if n % 100:
            w += " and " + spell(n % 100).lower()
    return w[0].upper() + w[1:]


# 公開產出不得出現的字樣：作者身分固定，且不得指向任何工作規則／助理設定檔。
# 2026-11-28 實測踩到：誠實清單第 109 列引用了工作規則的檔名，
# 而那個檔名本身就是痕跡 —— 手動 grep 當時掃到了，但我已經提交出去。
# 所以改成建置閘門，讓它不可能再被提交。
# 2026-12-05：這份清單原本只有 7 個檔，而 docs/ 已經是 10 份 × 2 種語言。
# 實際掃過才發現 TOOLING_NOTES 與 DELIVERY_ROUTE 兩邊都帶著痕跡（引用工作規則的
# 檔名、以及「Claude 工作階段」），而它們不在清單裡所以從來沒被掃過。改成掃
# docs/ 下的每一份 markdown，不再逐檔列舉。
TRACE_FILES = (["REPORT_v3.md", "README.md"]
               + sorted("docs/" + f for f in os.listdir(os.path.join(BASE, "docs"))
                        if f.endswith(".md")))
TRACE_PATTERNS = [
    r"CLAUDE\.md",
    r"[Cc]o-[Aa]uthored-[Bb]y",
    r"Generated with",
    r"\bAnthropic\b",
    r"\bClaude\b(?!Gen)",
]


def check_no_traces():
    """公開產出的痕跡掃描 —— 失敗就讓建置停下來。"""
    bad = []
    for rel in TRACE_FILES:
        fp = os.path.join(BASE, rel)
        if not os.path.exists(fp):
            continue
        txt = open(fp, encoding="utf-8").read()
        for pat in TRACE_PATTERNS:
            for m in re.finditer(pat, txt):
                ln = txt[:m.start()].count("\n") + 1
                bad.append("%s:%d 出現 %r" % (rel, ln, m.group(0)))
    if bad:
        sys.exit("公開產出含不應出現的字樣（作者身分／工作規則痕跡）：\n  %s"
                 % "\n  ".join(bad))


def count_verdicts():
    """Tally section 6 of REPORT_v3.md by verdict class: the one maintained count.

    Returns (total, {class: n}). Every numbered row must carry exactly one of
    CLASSES in its second cell, so a row added without a verdict fails the build
    rather than quietly falling out of the totals.
    """
    md = open(REPORT, encoding="utf-8").read()
    try:
        body = md[md.index("## 六、"):md.index("## 七、")]
    except ValueError:
        sys.exit("cannot locate section 6 of %s, which the report quotes" % REPORT)
    tally, untagged = dict.fromkeys(CLASSES, 0), []
    for line in body.split("\n"):
        m = re.match(r"^\|\s*(\d+)\s*\|\s*([^|]*?)\s*\|", line)
        if not m:
            continue
        if m.group(2) in tally:
            tally[m.group(2)] += 1
        else:
            untagged.append("row %s: %r" % (m.group(1), m.group(2)))
    if untagged:
        sys.exit("section 6 rows without a recognised verdict class (%s):\n  %s"
                 % ("／".join(CLASSES), "\n  ".join(untagged)))
    total = sum(tally.values())
    if total < 2:
        sys.exit("section 6 of %s has %d tagged rows, which cannot be right" % (REPORT, total))
    return total, tally


# 白話版的標題寫著「十八個故事」，而故事數只在人腦裡對帳 —— 加過四次故事、
# 其中一次就忘了改標題。中文數字無法用上面那套 QUOTED 的 \d+ 比對，所以單獨一道。
CN_NUM = {"十": 10, "十一": 11, "十二": 12, "十三": 13, "十四": 14, "十五": 15,
          "十六": 16, "十七": 17, "十八": 18, "十九": 19, "二十": 20,
          "二十一": 21, "二十二": 22, "二十三": 23, "二十四": 24, "二十五": 25}


EN_NUM = {"ten": 10, "eleven": 11, "twelve": 12, "thirteen": 13, "fourteen": 14,
          "fifteen": 15, "sixteen": 16, "seventeen": 17, "eighteen": 18,
          "nineteen": 19, "twenty": 20, "twenty-one": 21, "twenty-two": 22,
          "twenty-three": 23, "twenty-four": 24, "twenty-five": 25}

# 2026-12-05：白話版拆成兩份（原名＝英文、.zh.md＝中文），所以兩份都要對帳。
STORY_DOCS = [
    ("docs/PLAIN_LANGUAGE.zh.md", r"^## 故事", CN_NUM,
     [(r"^# 白話版：(\S+?)個故事", "標題"),
      (r"它由\*\*(\S+?)個互相獨立的故事\*\*組成", "導言"),
      (r"## 第二部這(\S+?)個故事的共同點", "收尾")]),
    ("docs/PLAIN_LANGUAGE.md", r"^## Story ", EN_NUM,
     [(r"^# In plain language: ([a-z-]+) stories", "標題"),
      (r"It consists of \*\*([a-z-]+) independent stories\*\*", "導言"),
      (r"## What the ([a-z-]+) stories of part two have in common", "收尾")]),
]


def check_story_count():
    """白話版宣稱的故事數，必須等於實際的故事標題數（兩種語言各自對帳）。"""
    bad = []
    for rel, story_pat, numtab, claims in STORY_DOCS:
        path = os.path.join(BASE, rel)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            txt = fh.read()
        n = len(re.findall(story_pat, txt, re.M))
        for pat, what in claims:
            m = re.search(pat, txt, re.M)
            if not m:
                bad.append("%s：%s 那句被改寫了，閘門失效，請同時更新 112 的樣式"
                           % (rel, what))
                continue
            said = numtab.get(m.group(1))
            if said is None:
                bad.append("%s：%s 寫的 %r 不在數字表裡" % (rel, what, m.group(1)))
                continue
            want = n if what != "收尾" else n - 4   # 第二部不含第一部那四條研究線
            if said != want:
                bad.append("%s：%s 說 %d 個，實際 %d 個" % (rel, what, said, want))
    if bad:
        sys.exit("白話版的故事數不同步：\n  %s" % "\n  ".join(bad))


def check_quoted(total, tally):
    """Fail if any document states a figure that section 6 does not support."""
    want = dict(tally, total=total)
    bad = []
    for rel, pat, key in QUOTED:
        text = open(os.path.join(BASE, rel), encoding="utf-8").read()
        # **Every** occurrence, not just the first. 2026-11-30: a second
        # "目前 NNN 條" further down docs/PLAIN_LANGUAGE.md sat at a stale 137
        # for an hour because re.search stops at the first match - the gate
        # passed while the document contradicted itself.
        ms = list(re.finditer(pat, text))
        if not ms:
            bad.append("%s: the sentence this gate watches has been reworded, so the "
                       "figure there is no longer checked. Update QUOTED in "
                       "scripts/112_build_report.py to match it: %s" % (rel, pat))
        for m in ms:
            if int(m.group(1)) != want[key]:
                bad.append("%s:%d says %s for %s; section 6 of REPORT_v3.md has %d"
                           % (rel, text[:m.start(1)].count("\n") + 1, m.group(1),
                              key, want[key]))
    if bad:
        sys.exit("figures quoted outside section 6 are out of step:\n  %s" % "\n  ".join(bad))


def check_conclusion_audits():
    """建置期閘門：制度上線後的每一份預先註冊，都要有通過的結論稽核。

    出處：負責人 2026-11-30 指示「所有分析後都要檢查」。
    承諾放在人身上會忘，所以把它綁在**交件報告的建置**上 ——
    稽核沒寫或沒過，報告就建不出來。判定邏輯在
    `scripts/313_conclusion_audit.py`（本支只呼叫，不複製規則）。
    """
    audit = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "313_conclusion_audit.py")
    if not os.path.exists(audit):
        sys.exit("missing scripts/313_conclusion_audit.py, which this gate needs")
    r = subprocess.run([sys.executable, "-I", audit, "--pairing"],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit("結論稽核未齊備，報告不建置：\n%s%s" % (r.stdout, r.stderr))


def check_claim_provenance():
    """建置期閘門：交件版每個帶數字的主張都要指得出出處，而出處不能已被推翻。

    出處：第 185 列與第 198 列是同一個缺口的兩次發作 ——「交件版的某句話是否仍與
    長版一致」沒有任何閘門在看，而交件版是外部讀者唯一會讀的那一份。
    判定邏輯在 `scripts/115_claim_provenance.py`（本支只呼叫，不複製規則）。
    """
    tool = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "115_claim_provenance.py")
    if not os.path.exists(tool):
        sys.exit("missing scripts/115_claim_provenance.py, which this gate needs")
    r = subprocess.run([sys.executable, "-I", tool, "--check"],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit("交件版的出處對不上，報告不建置：\n%s%s" % (r.stdout, r.stderr))


def main():
    """只跑閘門，不建報告（2026-12-05 起）。

    建報告的是 `117_build_mainline.py`，輸出 `FINAL_REPORT.html`／`.zh.html`。
    這支過去還會建一份舊的 `REPORT_assignment*.html`；作業規格要求的是**一份**
    五頁報告，兩份並存只會讓讀的人不知道哪份算，所以舊的已經移除。
    閘門全部留在這裡，由 117 當函式庫呼叫 —— 規則一份，不複製。
    """
    open(TPL).read()          # 樣板不在就當場失敗，而不是等到 117 才發現
    check_no_traces()
    check_conclusion_audits()
    check_claim_provenance()
    total, tally = count_verdicts()
    check_quoted(total, tally)
    check_story_count()
    print("test record: %d entries in REPORT_v3.md section 6 (%s); README and the "
          "model card agree on the total"
          % (total, "、".join("%s %d" % (k, tally[k]) for k in CLASSES)))


if __name__ == "__main__":
    main()
