#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""交件版（5 頁雙語）每一項帶數字的主張，都要指得出出處，而且出處不能已被推翻。

為什麼有這一支
--------------
第 185 列與第 198 列是同一個缺口的兩次發作：長版 `REPORT_v3.md` 有 198 列逐列
對帳、`112_build_report.py` 閘住判定計數，但「**交件版的某句話是否仍與長版一致**」
沒有任何閘門在看 —— 而交件版是外部讀者唯一會讀的那一份。
兩次都是人工逐句對質才抓到（185 抓到方法段兩句不實；198 抓到「最有前景的數字」
早被我們自己的第二個模型否決而交件版從未降級）。
第 198 列自己寫下的可推廣規則是：**降級的義務不會自己傳播到摘要版**。

這一支把那個義務綁在建置上。四條規則：

  R1 涵蓋：樣板裡任何含「結果形狀數字」的元素都要有 `data-src`（自己或祖先）。
           沒有出處的新數字會讓建置失敗，而不是靜靜地混進交件版。
  R2 可解析：每個 `data-src` 記號都要指到真的東西（第六節某列／長版某節／
           `results/` 某個檔的某個欄位／明示的外部引用）。
  R3 數字對帳：元素裡的每個數字，都要能在**它自己宣告的出處**裡找到（按它寫出的
           位數四捨五入比對）。範圍限定在宣告的出處，不是全語料搜尋 ——
           `results/` 下有 258 個檔、上萬個數字，全語料搜尋幾乎必然誤放
           （實測：24.3% 會「命中」`29_borzoi_results.json`，而真出處是
           `110_revisit_fig7.json`）。
  R4 狀態：這是真正對應 185／198 的那一條，三個方向：
           (a) 若元素引的列（或節）後來被某列撤回／否決，元素必須**也引到**那一列；
           (b) 任何對象欄點名交件版的撤回／否決列，交件版裡必須有元素引到它；
           (c) 元素若宣告了 `data-verdict`，它引到的列裡至少要有一列是那個判定。
           (b) 讓「記錄裡寫下的降級」對產出有強制力：下一次有人在第六節寫下
           一列「交件版某句話不實」，報告就建不出來，直到交件版真的改了。
           (d) 撤回列點名交件版的**每一節**，那一節裡都要有元素引到它 ——
           因為 R3 只驗數字，**不帶數字的句子它看不到**（第 242 列就是這樣漏掉一天的）。
  R5 腳本存在：交件版點名的 `NNN_xxx.py` 要真的在 `scripts/` 裡。
  R6 出處有程式認識：當作出處的結果檔，倉庫裡要有腳本**提到**它（以檔名比對）。
           這是「可重現」的**弱代理** —— 它證明不了那支腳本真的會寫出那個檔，
           只擋得住「整個倉庫沒有任何程式碼認識這個檔」。`rows:` 記號不在範圍內。
           具名豁免見 `R6_KNOWN_NO_SCRIPT`，且豁免自己也要過檢查。

錨點語法（寫在 `docs/report_template.html` 的元素屬性上）
----------------------------------------------------------
    data-src="row:198 sec:2.38"      # 記號之間以空白分隔，所以**記號內不能有空白**
        row:N              第六節第 N 列
        sec:N.NN           長版 `### N.NN` 小節
        file:PATH#/a/b     `results/` 下某個 JSON 的某個欄位（JSON pointer）
        ext:短引用          外部文獻的數字；短引用要寫得出是哪一篇
        num:12.34          由同元素其他出處涵蓋不到、但已在 ext 交代的單一數字
    data-verdict="維持"    這個元素**呈現**的判定（可選；填了就比對 R4a）

錨點不會進公開檔：`112_build_report.py` 建置時把 `data-src`／`data-verdict`
剝掉，所以交件版的位元輸出與加閘門之前一致（113／114 的頁數判定不受影響）。

能力邊界（照實寫）
------------------
* R4(b) 只在**有人把問題寫進第六節**之後才有力。它強制「寫下的降級要落到交件版」，
  **不會**自己發現一句沒人記錄過的不實陳述 —— 185／198 兩次都是人工對質抓到的，
  這一支擋的是「同一個洞第三次發作」，不是「第一次發作」。
* R3 只驗數字，不驗句子。「p = 3.5 × 10⁻⁴」這個數字正確，而 198 列撤回的是
  它旁邊「最具前景」那個**形容**。數字對帳抓不到形容詞。
* `data-verdict` 是人填的。填錯（把已撤回的寫成「維持」）時，只有 R4a 在它引到
  推翻列時才會發現；完全不引那一列才是 R4a 要擋的情形。

用法
----
    python3 -I scripts/115_claim_provenance.py --check      # 閘門（112 會呼叫）
    python3 -I scripts/115_claim_provenance.py --selftest   # 合成案例 ＋ 兩次事故重演
    python3 -I scripts/115_claim_provenance.py --propose    # 幫忙找候選出處（掛錨點時用）
"""
import json
import os
import re
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 預設是繳交報告的樣板（2026-12-05 起只有這一份；舊的交件版樣板已移除）。
# 要查別的樣板用環境變數 REPORT_TEMPLATE 指過來。
TPL = os.environ.get("REPORT_TEMPLATE") or os.path.join(
    BASE, "docs", "report_mainline_template.html")
REPORT = os.path.join(BASE, "REPORT_v3.md")
CLASSES = ("撤回", "否決", "陷阱", "維持", "無檢定力")

# R6 的具名豁免。**只放已經在第六節記錄下來、並已在交件版方法段交代的檔**。
# 放進來不代表問題解決，只代表它已經被寫下來、不必每次建置都再報一次。
# R6 的具名豁免：檔名 → 第六節的列號。豁免**不是**宣告問題解決，而是宣告
# 「這件事已經寫進記錄、而且交件版已經交代」。閘門會回頭檢查那一列真的存在、
# 判定是撤回／否決、而且**文字裡點名了這個檔** —— 否則豁免不生效，R6 照響。
# 這樣豁免才不會變成「篩選永遠放行」。
R6_KNOWN_NO_SCRIPT = {"81_eregulon_gc_adjusted.csv": 200}
KILLED = ("撤回", "否決")

# 要掛錨點的元素；<td> 與 <p> 是數字實際住的地方，祖先 <tr>/<table>/<section>/<div>
# 也可以掛，掛在祖先上就覆蓋底下所有後代。
LEAF = ("td", "p", "li", "figcaption", "h3")
VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input",
        "link", "meta", "param", "source", "track", "wbr"}

# 「結果形狀」的數字：兩位以上小數、百分比、N/M、以及帶千分位的整數。
# 一位小數（例如 p = 1.3 × 10⁻²⁷ 的 1.3）與裸整數不收 —— 它們在任何文字裡都太常見，
# 收進來會讓 R3 變成雜訊而不是閘門。
# 開頭允許負號（ASCII `-` 與 U+2212 `−`），所以**符號寫反也會被擋下**。
# U+2013 `–` 不當負號 —— 交件版用它表示範圍（「0.003–0.020」）。
NUM = re.compile(r"[-−]?\d+\.\d{2,}|[-−]?\d+(?:\.\d+)? ?%"
                 r"|\b\d+ ?/ ?\d+\b|[-−]?\b\d{1,3}(?:,\d{3})+\b")


def norm(s):
    """把同一個數字的各種寫法收斂成一種，才能比對。"""
    s = s.replace("−", "-")                      # 真的負號
    s = s.replace("–", "~").replace("—", "~")   # 範圍連接號，不是負號
    s = s.replace(" ", " ")
    return re.sub(r"\s+", "", s)


def numbers(text):
    """文字裡的結果形狀數字，保留原樣與正規化後的樣子。"""
    out = []
    t = re.sub(r"10\.\d{4,}/[^\s]+|\.\d{6,}", " ", text)        # DOI／bioRxiv 編號
    t = re.sub(r"\b(19|20)\d{2}(\.\d{2})?\b", " ", t)           # 年份
    for m in NUM.finditer(t):
        out.append(norm(m.group(0)))
    return out


# ---------------------------------------------------------------- HTML 掃描

class El(object):
    __slots__ = ("name", "attrs", "start", "end", "parents", "line")

    def __init__(self, name, attrs, start, line):
        self.name, self.attrs, self.start, self.line = name, attrs, start, line
        self.end, self.parents = None, []


TAG = re.compile(r"<(/?)([A-Za-z][A-Za-z0-9]*)((?:[^>\"']|\"[^\"]*\"|'[^']*')*?)(/?)>")
ATTR = re.compile(r"([A-Za-z_][-A-Za-z0-9_]*)\s*=\s*(\"([^\"]*)\"|'([^']*)')")


def scan(html):
    """走一遍 HTML，回傳元素清單（含祖先鏈）。<style>／<script> 裡的內容跳過。

    自己寫而不用 regex 配對，是因為要正確處理祖先上的 `data-src`
    —— 祖先掛了錨點，底下所有後代都算有出處。
    """
    # 內容抹掉但**保留換行**，否則報出的行號會整體偏移（<style> 有 123 行）
    html = re.sub(r"<style.*?</style>|<script.*?</script>",
                  lambda m: re.sub(r"[^\n]", " ", m.group(0)), html, flags=re.S)
    els, stack, nl = [], [], [0]
    for m in TAG.finditer(html):
        closing, name, raw, selfclose = m.group(1), m.group(2).lower(), m.group(3), m.group(4)
        if closing:
            for i in range(len(stack) - 1, -1, -1):
                if stack[i].name == name:
                    stack[i].end = m.start()
                    del stack[i:]
                    break
            continue
        attrs = {}
        for a in ATTR.finditer(raw):
            attrs[a.group(1).lower()] = a.group(3) if a.group(3) is not None else a.group(4)
        el = El(name, attrs, m.end(), html.count("\n", 0, m.start()) + 1)
        el.parents = list(stack)
        els.append(el)
        if name not in VOID and not selfclose:
            stack.append(el)
    for el in stack:
        el.end = len(html)
    for el in els:
        if el.end is None:
            el.end = len(html)
    return html, els


def text_of(html, el):
    """元素的純文字。實體要解碼 —— 樣板用 `&minus;` 寫負號，不解碼就看不到符號。"""
    import html as _html
    return _html.unescape(re.sub(r"<[^>]+>", " ", html[el.start:el.end]))


def all_src_tokens(els):
    out = set()
    for el in els:
        if el.attrs.get("data-src"):
            out.update(el.attrs["data-src"].split())
    return out


def anchors(el):
    """元素自己或最近的祖先宣告的 data-src 記號。"""
    for node in [el] + el.parents[::-1]:
        if node.attrs.get("data-src"):
            return node.attrs["data-src"].split(), node
    return None, None


def verdict_of(el):
    for node in [el] + el.parents[::-1]:
        if node.attrs.get("data-verdict"):
            return node.attrs["data-verdict"]
    return None


# ---------------------------------------------------------------- 記錄端

def load_record(md=None):
    """第六節逐列、長版逐節，以及「誰推翻了誰」的索引。"""
    if md is None:
        md = open(REPORT, encoding="utf-8").read()
    body = md[md.index("## 六、"):md.index("## 七、")]
    rows = {}
    for line in body.split("\n"):
        m = re.match(r"^\|\s*(\d+)\s*\|\s*([^|]*?)\s*\|(.*)$", line)
        if m:
            rows[int(m.group(1))] = {"verdict": m.group(2), "line": line,
                                     "target": m.group(3).split("|")[0]}
    secs = {}
    for m in re.finditer(r"^#{3,4} (\d+\.\d+[a-z]?)\s", md, re.M):
        nxt = md.find("\n### ", m.end())
        secs[m.group(1)] = md[m.start():nxt if nxt > 0 else len(md)]
    # 推翻索引：撤回／否決列的「對象」欄裡點到的列與節
    over_row, over_sec, over_deliv, deliv_secs = {}, {}, [], {}
    for n in sorted(rows):
        if rows[n]["verdict"] not in KILLED:
            continue
        t = rows[n]["target"]
        hits_deliv = bool(re.search(r"report_template\.html|交件版", t))
        if hits_deliv:
            over_deliv.append(n)
            # 這一列點名了交件版的哪幾節。R4d 會要求那幾節各自引到它 ——
            # 2026-12-03 的實例：第 198 列的對象欄同時點了「2.7 節」與「第 3 節」，
            # 當時只改了 2.7；第 3 節那句（沒有數字，所以 R3 看不到）留了一天。
            deliv_secs[n] = (sorted(set(re.findall(r"(\d+\.\d+)\s*節", t)))
                             + sorted(set("#" + x for x in re.findall(r"第\s*(\d+)\s*節", t))))
        for r in set(int(x) for x in re.findall(r"第\s*(\d+)\s*列", t)):
            over_row.setdefault(r, []).append(n)
        if not hits_deliv:            # 點名交件版時，節號指的是交件版自己的節
            for s in set(re.findall(r"(\d+\.\d+)\s*節", t)):
                over_sec.setdefault(s, []).append(n)
    return rows, secs, over_row, over_sec, over_deliv, deliv_secs


def jpointer(obj, ptr):
    for part in [p for p in ptr.split("/") if p]:
        part = part.replace("~1", "/").replace("~0", "~")
        if isinstance(obj, list):
            obj = obj[int(part)]
        else:
            obj = obj[part]
    return obj


def resolve(tok, rows, secs, base=None):
    """把一個 data-src 記號解析成 (種類, 鍵, 可比對的文字或數值)。"""
    base = base or BASE
    if tok.startswith("row:"):
        n = int(tok[4:])
        if n not in rows:
            return None, "row:%d 不在第六節（最大 %d）" % (n, max(rows))
        return ("row", n, rows[n]["line"]), None
    if tok.startswith("sec:"):
        s = tok[4:]
        if s not in secs:
            return None, "sec:%s 不是長版的小節標題" % s
        return ("sec", s, secs[s]), None
    if tok.startswith("file:"):
        spec = tok[5:]
        path, _, ptr = spec.partition("#")
        full = os.path.join(base, path)
        if not os.path.exists(full):
            return None, "file:%s 不存在" % path
        if not ptr:
            return ("file", spec, open(full, encoding="utf-8", errors="replace").read()), None
        try:
            val = jpointer(json.load(open(full, encoding="utf-8")), ptr)
        except Exception as e:
            return None, "file:%s 的欄位 %s 取不到（%s）" % (path, ptr, e)
        if isinstance(val, (dict, list)):
            # 指到一個子物件（例如 #/chrY）：當成那一段的文字比對，
            # 範圍仍然限定在這個子物件裡，不是整個檔。
            return ("file", spec, json.dumps(val, ensure_ascii=False)), None
        return ("val", spec, val), None
    if tok.startswith("rows:"):
        # 「215,204 個 peak」這種數字是**列數**，不會以字串出現在任何檔裡。
        # rows:PATH 核對資料列數；rows:PATH#col=value 核對符合條件的列數。
        spec = tok[5:]
        path, _, cond = spec.partition("#")
        full = os.path.join(base, path)
        if not os.path.exists(full):
            return None, "rows:%s 不存在" % path
        import csv as _csv
        import gzip as _gzip
        opener = (lambda: _gzip.open(full, "rt", errors="replace")) if path.endswith(".gz") \
            else (lambda: open(full, encoding="utf-8", errors="replace"))
        with opener() as fh:
            if cond:
                col, _, val = cond.partition("=")
                n = sum(1 for r in _csv.DictReader(fh)
                        if str(r.get(col, "")).strip().lower() == val.strip().lower())
            else:
                n = sum(1 for _ in fh) - 1
        return ("val", spec, float(n)), None
    if tok.startswith("ext:"):
        if len(tok) <= 4:
            return None, "ext: 後面要寫出是哪一篇"
        return ("ext", tok[4:], None), None
    if tok.startswith("num:"):
        return ("num", tok[4:], norm(tok[4:])), None
    return None, ("看不懂的記號 %r（可用 row: sec: file: rows: ext: num:）" % tok)


def covers(kind, payload, want):
    """宣告的出處能不能支持 `want` 這個數字（按 want 寫出的位數比對）。"""
    if kind == "num":
        return payload == want
    if kind == "ext":
        return False
    pct = want.endswith("%")
    w = want.rstrip("%").lstrip("+").replace(",", "")   # 「19,975」要變成 19975 才算得出來
    if "/" in w:
        # 「4 / 4」這種：**只核分子**（通過幾道），分母是門檻的個數 —— 那是定義，
        # 不是量出來的數，出處檔裡本來就不會有「4/4」這個字串。
        if norm(w) in norm(payload):
            return True
        try:
            top = float(w.split("/")[0])
        except ValueError:
            return False
        for m in re.finditer(r"-?\d+(?:\.\d+)?", norm(payload).replace(",", " ")):
            if abs(float(m.group(0)) - top) < 1e-9:
                return True
        return False
    try:
        wv = float(w)
    except ValueError:
        return False
    dec = len(w.split(".")[1]) if "." in w else 0
    if kind == "val":
        try:
            vals = [float(payload)]
        except (TypeError, ValueError):
            return False
    else:
        # 逗號在散文裡是千分位（「1,839」），在 CSV 裡是欄位分隔（「0.52,0.40」）。
        # 兩種解讀都抽一遍取聯集，否則 CSV 會被黏成一個巨大的假數字。
        base_txt = norm(payload)
        vals = []
        for variant in (base_txt.replace(",", ""), base_txt.replace(",", " ")):
            for m in re.finditer(r"-?\d+(?:\.\d+)?", variant):
                try:
                    vals.append(float(m.group(0)))
                except ValueError:
                    pass
    for v in vals:
        for scale in ((100.0, 1.0) if pct else (1.0,)):
            if abs(round(v * scale, dec) - wv) < 10 ** -(dec + 6):
                return True
    return False


# ---------------------------------------------------------------- 四條規則

def audit(tpl_html, rec_md=None, base=None):
    """回傳 (問題清單, 統計)。問題清單非空 = 閘門不過。"""
    rows, secs, over_row, over_sec, over_deliv, deliv_secs = load_record(rec_md)
    html, els = scan(tpl_html)
    leaves = [e for e in els if e.name in LEAF]
    leafset = set(id(e) for e in leaves)
    # 只檢最內層的 LEAF：外層的數字會由內層負責，否則同一個數字報兩次
    has_leaf_desc = set()
    for e in leaves:
        for p in e.parents:
            if id(p) in leafset:
                has_leaf_desc.add(id(p))
    inner = [e for e in leaves if id(e) not in has_leaf_desc]

    # 先收齊**所有**元素引到的列，R4a 才不會取決於元素出現的順序
    # （原本邊累積邊比對，同一份樣板換個排列會給出不同答案）
    cited_rows = set()
    for el in els:
        for tok in (el.attrs.get("data-src") or "").split():
            if tok.startswith("row:"):
                try:
                    cited_rows.add(int(tok[4:]))
                except ValueError:
                    pass
    bad, n_checked, n_nums = [], 0, 0
    for el in inner:
        txt = text_of(html, el)
        nums = numbers(txt)
        if not nums:
            continue
        n_checked += 1
        n_nums += len(nums)
        snip = re.sub(r"\s+", " ", txt).strip()[:70]
        toks, owner = anchors(el)
        if not toks:
            bad.append("R1 第 %d 行 <%s> 有 %d 個結果數字但沒有出處：%s…"
                       % (el.line, el.name, len(nums), snip))
            continue
        resolved = []
        for tok in toks:
            r, err = resolve(tok, rows, secs, base)
            if err:
                bad.append("R2 第 %d 行 <%s> 的 data-src %s" % (el.line, el.name, err))
            else:
                resolved.append(r)
        # R3 數字對帳
        for want in set(nums):
            if not any(covers(k, p, want) for k, _, p in resolved):
                bad.append("R3 第 %d 行 <%s> 的數字 %s 在它宣告的出處（%s）裡找不到：%s…"
                           % (el.line, el.name, want, " ".join(toks), snip))
        # R4a 引到的列／節後來被推翻，就必須也引到推翻它的那一列
        for kind, key, _ in resolved:
            killers = over_row.get(key, []) if kind == "row" else (
                over_sec.get(key, []) if kind == "sec" else [])
            for m in killers:
                if m not in cited_rows and ("row:%d" % m) not in toks:
                    bad.append("R4a 第 %d 行 <%s> 引了 %s:%s，而第 %d 列（%s）推翻了它，"
                               "交件版沒有引到第 %d 列：%s…"
                               % (el.line, el.name, kind, key, m,
                                  rows[m]["verdict"], m, snip))
        v = verdict_of(el)
        if v is not None:
            if v not in CLASSES + ("引用",):
                bad.append("R4 第 %d 行 <%s> 的 data-verdict %r 不在判定詞彙表（%s／引用）"
                           % (el.line, el.name, v, "／".join(CLASSES)))
            else:
                keys = [key for k, key, _ in resolved if k == "row"]
                if keys and v != "引用" and not any(rows[n]["verdict"] == v for n in keys):
                    bad.append("R4c 第 %d 行 <%s> 宣告判定「%s」，但它引到的列"
                               "（%s）沒有一列是這個判定（%s）"
                               % (el.line, el.name, v,
                                  "、".join("第 %d 列" % n for n in keys),
                                  "、".join(rows[n]["verdict"] for n in keys)))
    # R5 交件版方法段點名的腳本要真的存在
    #     由來：2026-12-02 掛錨點時發現方法段把 2.2 節的數字歸給
    #     `27_motif_enrichment.py`，而那支算的是 peak 層級（FOS::JUN 1.94），
    #     交件版寫的 1.39 來自 eRegulon 層級的 GC 校正表。名字對不上數字。
    scripts_dir = os.path.join(base or BASE, "scripts")
    have = set(os.listdir(scripts_dir)) if os.path.isdir(scripts_dir) else set()
    for m in re.finditer(r"\b(\d{2,3}[a-z]?_[A-Za-z0-9_]+\.(?:py|sh|R))\b", html):
        if m.group(1) not in have:
            bad.append("R5 第 %d 行點名的腳本 scripts/%s 不存在"
                       % (html.count("\n", 0, m.start()) + 1, m.group(1)))
    # R6 當作出處的結果檔，倉庫裡要有腳本提到它（弱代理，見 docstring）
    srcs = []
    for root, _, fs in os.walk(scripts_dir):
        for f in fs:
            if f.endswith((".py", ".sh", ".R")):
                try:
                    srcs.append(open(os.path.join(root, f), encoding="utf-8",
                                     errors="replace").read())
                except Exception:
                    pass
    blob = "\n".join(srcs)
    seen_r6 = set()
    for tok in sorted(all_src_tokens(els)):
        if not tok.startswith("file:"):
            continue
        name = os.path.basename(tok[5:].partition("#")[0])
        stem = name.rsplit(".", 1)[0]
        if name in seen_r6:
            continue
        n = R6_KNOWN_NO_SCRIPT.get(name)
        if n is not None:
            r = rows.get(n)
            if r is not None and r["verdict"] in KILLED and name in r["line"]:
                continue
            seen_r6.add(name)
            bad.append("R6 出處 %s 的豁免指向第 %d 列，而那一列%s —— 豁免不生效"
                       % (name, n,
                          "不存在" if r is None else
                          ("的判定是「%s」而不是撤回／否決" % r["verdict"]
                           if r["verdict"] not in KILLED else "沒有點名這個檔")))
            continue
        if name not in blob and stem not in blob:
            seen_r6.add(name)
            bad.append("R6 出處 %s 沒有任何腳本寫得出來（在 scripts/ 裡找不到它的檔名）"
                       "—— 引用它的數字無法從倉庫重現" % name)

    # R4b 對象欄點名交件版的撤回／否決列，交件版必須引到
    all_toks = all_src_tokens(els)
    for n in over_deliv:
        if ("row:%d" % n) not in all_toks:
            bad.append("R4b 第 %d 列（%s）的對象是交件版本身，而交件版沒有任何元素引到它 ——"
                       " 記錄裡寫下的降級沒有落到交件版：%s"
                       % (n, rows[n]["verdict"],
                          re.sub(r"\s+", " ", rows[n]["target"])[:90]))
    # R4d 撤回列點名的每一節，都要有元素引到那一列。
    #     R3 只驗數字，所以**沒有數字的那種句子**它看不到（第 242 列就是這樣漏掉的）。
    #     這一條改用「章節涵蓋」來補那個盲點。
    #     區段要從「該節號的第一個標題」算到「節號不同的下一個標題」—— 每一節有
    #     中英兩個 <h3>，只取到下一個標題會得到一個空區段（第一版就是這樣誤報的）。
    heads = []
    for m in re.finditer(r"<h([23])\b[^>]*>(.*?)</h\1>", html, re.S):
        txt = re.sub(r"<[^>]+>", " ", m.group(2)).strip()
        num = None
        if m.group(1) == "3":
            mm = re.match(r"(\d+\.\d+)\b", txt)
            num = mm.group(1) if mm else None
        else:
            mm = re.match(r"(\d+)\b", txt)
            num = "#" + mm.group(1) if mm else None
        heads.append((m.start(), num))
    for n, secs_named in deliv_secs.items():
        for sec in secs_named:
            at = next((k for k, (_, num) in enumerate(heads) if num == sec), None)
            if at is None:
                bad.append("R4d 第 %d 列點名交件版的「%s 節」，而樣板裡找不到那一節的標題"
                           % (n, sec.lstrip("#")))
                continue
            end = next((pos for pos, num in heads[at + 1:] if num != sec), len(html))
            seg = html[heads[at][0]:end]
            if ("row:%d" % n) not in seg:
                bad.append("R4d 第 %d 列（%s）點名交件版的「%s 節」，而那一節裡沒有任何元素"
                           "引到它 —— 撤回只落在別節，這一節的句子還是舊的"
                           % (n, rows[n]["verdict"], sec.lstrip("#")))
    stat = {"elements": n_checked, "numbers": n_nums, "rows": len(rows),
            "cited_rows": len(cited_rows), "deliverable_rows": len(over_deliv)}
    return bad, stat


# ---------------------------------------------------------------- 合成測試

def _rec(rows_src):
    """造一份只有第六節的合成記錄。"""
    head = "# t\n\n## 六、逐列\n\n| # | 判定 | 對象 | 方法 | 結果 |\n|---|---|---|---|---|\n"
    body = "".join("| %d | %s | %s | m | r |\n" % r for r in rows_src)
    return head + body + "\n## 七、結束\n"


CASES = [
    # (名稱, 樣板片段, 合成記錄的列, 應該要抓到的規則代號或 None)
    ("沒有出處的數字",
     '<table><tr><td>保留率 0.8666</td></tr></table>',
     [(1, "維持", "某事")], "R1"),
    ("出處指到不存在的列",
     '<table><tr><td data-src="row:99">保留率 0.8666</td></tr></table>',
     [(1, "維持", "某事")], "R2"),
    ("數字不在宣告的出處裡",
     '<table><tr><td data-src="row:1">保留率 0.8666</td></tr></table>',
     [(1, "維持", "保留率 0.1234 的某事")], "R3"),
    ("數字對得上就放行",
     '<table><tr><td data-src="row:1">保留率 0.8666</td></tr></table>',
     [(1, "維持", "保留率 0.8666 的某事")], None),
    ("百分比與小數互換也算對得上",
     '<table><tr><td data-src="row:1">占 57.3%</td></tr></table>',
     [(1, "維持", "frac = 0.5731902947663926")], None),
    ("祖先掛的錨點覆蓋後代",
     '<table data-src="row:1"><tr><td>保留率 0.8666</td></tr></table>',
     [(1, "維持", "保留率 0.8666")], None),
    # 事故重演一：198 列 —— 引了一個後來被自己第二個模型否決的主張
    ("重演 198：引到已被推翻的列而沒引推翻列",
     '<section><p data-src="row:1">此設計優於天然夥伴（p 對照 0.9512），最具前景。</p></section>',
     [(1, "維持", "設計對亂序對照的邊際 0.9512"),
      (2, "撤回", "第 1 列的「優於天然夥伴」")], "R4a"),
    ("重演 198：引到推翻列就放行",
     '<section><p data-src="row:1 row:2">此設計優於天然夥伴（p 對照 0.9512）。'
     '第二個模型不支持這一點。</p></section>',
     [(1, "維持", "設計對亂序對照的邊際 0.9512"),
      (2, "撤回", "第 1 列的「優於天然夥伴」")], None),
    # 事故重演二：185 列 —— 記錄裡寫下「交件版某句不實」，交件版卻沒反映
    ("重演 185：記錄點名交件版，交件版沒引到",
     '<section><p data-src="row:1">方法：未使用 AlphaFold 3（信心 0.8666）。</p></section>',
     [(1, "維持", "信心 0.8666"),
      (2, "撤回", "交件版（`docs/report_template.html`）方法段兩句話")], "R4b"),
    # R4d：撤回列點名了兩節，而只有一節改了（2026-12-03 的實際漏法）
    ("重演 242：撤回點名兩節，只有一節引到它",
     '<section><h3 lang="en">2.7 Designing</h3><p data-src="row:1 row:2">保留率 0.8666</p>'
     '<h2><span class="n">3</span>Synthesis</h2><p>最重要的那個數字…</p></section>',
     [(1, "維持", "保留率 0.8666"),
      (2, "撤回", "交件版（`docs/report_template.html`）2.7 節的某句，以及第 3 節的某句")],
     "R4d"),
    ("重演 242：兩節都引到它就放行",
     '<section><h3 lang="en">2.7 Designing</h3><p data-src="row:1 row:2">保留率 0.8666</p>'
     '<h2><span class="n">3</span>Synthesis</h2><p data-src="row:2">已更正的句子</p></section>',
     [(1, "維持", "保留率 0.8666"),
      (2, "撤回", "交件版（`docs/report_template.html`）2.7 節的某句，以及第 3 節的某句")],
     None),
    # R4c／R5／R6 各自的最小案例 —— 規則沒有案例咬住，等於沒驗證
    ("宣告的判定與引到的列不符",
     '<table><tr><td data-src="row:1" data-verdict="維持">保留率 0.8666</td></tr></table>',
     [(1, "撤回", "保留率 0.8666 的某事")], "R4c"),
    ("點名不存在的腳本",
     '<table><tr><td data-src="row:1">見 999_nosuchscript.py 的 0.8666</td></tr></table>',
     [(1, "維持", "保留率 0.8666")], "R5"),
    ("R6 的豁免指向不存在的列時不生效",
     '<table><tr><td data-src="file:results/81_eregulon_gc_adjusted.csv">1.3899</td></tr></table>',
     [(1, "維持", "某事")], "R6"),
    ("重演 185：交件版引到那一列就放行",
     '<section><p data-src="row:1 row:2">方法：已使用 AlphaFold 3（信心 0.8666）。</p></section>',
     [(1, "維持", "信心 0.8666"),
      (2, "撤回", "交件版（`docs/report_template.html`）方法段兩句話")], None),
]


def selftest():
    print("=== 合成案例與事故重演 ===")
    ok = True
    for name, frag, rows_src, want in CASES:
        bad, _ = audit(frag, _rec(rows_src))
        got = sorted(set(b.split()[0] for b in bad))
        hit = (want in got) if want else (not bad)
        ok = ok and hit
        print("  %s %-34s 期望 %-5s 實得 %s"
              % ("ok  " if hit else "FAIL", name, want or "全過", got or "全過"))
        if not hit:
            for b in bad:
                print("        %s" % b)
    print("\n%s" % ("全部通過。" if ok else "**有案例不如預期。**"))
    return 0 if ok else 1


# ---------------------------------------------------------------- 掛錨點的輔助

def propose():
    """對每個還沒有出處的元素，列出含有它數字的候選列／節／results 檔。"""
    rows, secs, _, _, _ = load_record()
    html, els = scan(open(TPL, encoding="utf-8").read())
    import glob
    files = {}
    for p in sorted(glob.glob(os.path.join(BASE, "results", "*.json"))):
        try:
            files[os.path.relpath(p, BASE)] = open(p, encoding="utf-8", errors="replace").read()
        except Exception:
            pass
    leaves = [e for e in els if e.name in LEAF]
    leafset = set(id(e) for e in leaves)
    anc = set(id(p) for e in leaves for p in e.parents if id(p) in leafset)
    for el in [e for e in leaves if id(e) not in anc]:
        txt = text_of(html, el)
        nums = numbers(txt)
        if not nums or anchors(el)[0]:
            continue
        print("\n第 %d 行 <%s>  %s…" % (el.line, el.name,
                                        re.sub(r"\s+", " ", txt).strip()[:100]))
        print("   數字：%s" % " ".join(sorted(set(nums))))
        score = {}
        for want in set(nums):
            for n, r in rows.items():
                if covers("row", r["line"], want):
                    score.setdefault("row:%d" % n, set()).add(want)
            for s, body in secs.items():
                if covers("sec", body, want):
                    score.setdefault("sec:%s" % s, set()).add(want)
            for f, body in files.items():
                if covers("file", body, want):
                    score.setdefault("file:%s" % f, set()).add(want)
        # 記錄端（sec:／row:）優先列出：它是記錄本身，而且 R4a 的推翻關係串得起來；
        # file: 是退路，只在長版沒載那個數字時用。
        for label, pred in (("記錄", lambda k: not k.startswith("file:")),
                            ("輸出", lambda k: k.startswith("file:"))):
            ks = [k for k in score if pred(k)]
            for k in sorted(ks, key=lambda k: (-len(score[k]), k))[:4]:
                print("   %s %-44s 涵蓋 %d/%d：%s"
                      % (label, k, len(score[k]), len(set(nums)), " ".join(sorted(score[k]))))


def main():
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    if "--propose" in sys.argv:
        propose()
        sys.exit(0)
    bad, stat = audit(open(TPL, encoding="utf-8").read())
    print("交件版出處閘門：檢了 %d 個帶數字的元素、%d 個數字；"
          "第六節 %d 列，交件版引到 %d 列；對象是交件版的撤回／否決列 %d 列"
          % (stat["elements"], stat["numbers"], stat["rows"],
             stat["cited_rows"], stat["deliverable_rows"]))
    if bad:
        print("\n不通過 %d 項：" % len(bad))
        for b in bad:
            print("  %s" % b)
        sys.exit(1)
    print("全部通過。")


if __name__ == "__main__":
    main()
