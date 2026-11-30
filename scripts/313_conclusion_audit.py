#!/usr/bin/env python
"""步驟 313：結論稽核器 —— 分析跑完、結論寫出去**之前**的強制檢查。

負責人 2026-11-30 指示：「所有跑之前都要檢查，所有分析後都要檢查，
所有結論檢查和方法、背景、邏輯是否相符」。

本專案原有的檢查只蓋住**跑之前**（`scripts/277_preflight.py` 的 C1–C11，
以及 `scripts/306_gate_validator.py` 的七關尺規驗證 V1–V7）。
**跑完之後到把結論說出口之間，沒有任何關卡** —— 誠實清單第 151 列
（拿熱力學的耦合能去考幾何信心分數）與第 155 列（分母退化但照樣印出百分比）
都是在這一段漏掉的。本支補上那一段。

做法：每一個會產生新結論的步驟，跑完後要寫一份
`results/NNN_CONCLUSION_AUDIT.md`，由本支逐項核對。
格式見 `docs/CONCLUSION_AUDIT.md`，範本用 `--template NNN` 產生。

用法：
    python3 -I scripts/313_conclusion_audit.py --check results/NNN_CONCLUSION_AUDIT.md
    python3 -I scripts/313_conclusion_audit.py --template 314 > results/314_CONCLUSION_AUDIT.md
    python3 -I scripts/313_conclusion_audit.py --selftest
    python3 -I scripts/313_conclusion_audit.py --pairing     # 預註冊↔稽核的配對檢查

退出碼：0 全過；1 有 FAIL；2 使用錯誤。
"""
import argparse
import datetime as dt
import glob
import os
import re
import subprocess
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")

OK, WARN, FAIL = "OK", "WARN", "FAIL"

# 第六節的五個判定類別（與 112_build_report.py 數出來的那五類一致）
VERDICTS = ("撤回", "否決", "陷阱", "維持", "無檢定力")

# 這個日期之後**新加入**的預先註冊，一律要有對應的結論稽核。
# 之前的步驟（307–312 等）在制度上線前完成，不回溯要求。
PAIRING_CUTOFF = dt.datetime(2026, 11, 30, 15, 0)

REQUIRED_HEADS = [
    "## 結論句",
    "## 一、方法",
    "## 二、資料",
    "## 三、背景",
    "## 四、邏輯",
    "## 五、尺度",
    "## 六、不能宣稱",
]

PLACEHOLDERS = ("（待填）", "(待填)", "TODO", "TBD", "XXX", "<填")

# A5 多峰時「尺度怎麼處理」的可接受寫法。
# **刻意放寬過一次**（2026-12-01）：原本只認「不以 sd／改用／不當尺度／不做 sd」，
# 於是「沒有被當成任何尺度使用」這種意思完全正確的寫法被判 FAIL ——
# 偏嚴的誤判只會訓練作者改措辭，不會讓他想問題。陰性對照見 selftest 的 TPL 段。
A5_SCALE_HANDLED = re.compile(
    r"不(?:以|用|拿|做)\s*sd"
    r"|不當尺度"
    r"|改(?:用|以|看|成)"
    r"|沒(?:有)?被當成[^。\n]{0,16}尺度"
    r"|sd[^。\n]{0,24}不是[^。\n]{0,16}尺度",
    re.I)


class Report(object):
    def __init__(self, title):
        self.title = title
        self.rows = []

    def add(self, level, code, msg):
        self.rows.append((level, code, msg))

    def show(self):
        print("=" * 72)
        print(self.title)
        print("=" * 72)
        mark = {OK: "  ok ", WARN: " warn", FAIL: "FAIL "}
        for level, code, msg in self.rows:
            print("%s %-4s %s" % (mark[level], code, msg))
        n_fail = sum(1 for r in self.rows if r[0] == FAIL)
        n_warn = sum(1 for r in self.rows if r[0] == WARN)
        print("-" * 72)
        print("結果：%s（FAIL %d、WARN %d、OK %d）"
              % ("不通過" if n_fail else "通過", n_fail, n_warn,
                 len(self.rows) - n_fail - n_warn))
        return n_fail


def _section(text, head):
    """取出某個 `## 標題` 到下一個 `## ` 之間的正文。"""
    i = text.find(head)
    if i < 0:
        return ""
    j = text.find("\n## ", i + len(head))
    return text[i + len(head):] if j < 0 else text[i + len(head):j]


NUM_RE = r"(?<![A-Za-z_])-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


def _normalise(s):
    """數字抓取前的正規化。**只能有這一份** —— 抄成兩份就會走樣。

    順序要緊：**夾在兩個數字之間的破折號是範圍分隔，必須先換成空白**，
    再把剩下的 Unicode 減號換成 ASCII 減號。反過來做會讓 `46.2–159.6`
    變成 `46.2-159.6`、被讀成一個負數（2026-12-01 實際踩到，因為我把這兩行
    抄進第二個函式時順序反了）。
    """
    s = re.sub(r"(?<=\d)[\u2212\u2013\uff0d\u2014](?=\d)", " ", s)
    s = s.replace("\u2212", "-").replace("\u2013", "-").replace("\uff0d", "-")
    return re.sub(r"(?<=\d),(?=\d{3}\b)", "", s)


def _num_texts(s):
    """抓出字串裡數字的**原始文字**（保留有沒有寫小數點這個資訊）。"""
    return [m.group(0) for m in re.finditer(NUM_RE, _normalise(s))]


def _nums(s):
    """抓出字串裡的數值。正規化全部交給 `_normalise()`，不要在這裡再寫一份。

    三個已踩過的坑都由 `_normalise()` 處理：報告正文用 Unicode 減號「−」
    （`-0.969` 會被讀成正數）、數字之間的範圍破折號、千分位逗號。
    而「前面緊接著字母的數字」（`sha256` 的 256）由 `NUM_RE` 排除。
    """
    out = []
    for t in _num_texts(s):
        try:
            out.append(float(t))
        except ValueError:
            pass
    return out


def _paths(s):
    """抓出看起來像專案內相對路徑的字串。"""
    pat = r"(?:results|scripts|data|docs|env|management)/[\w./@+-]+"
    return [p.rstrip(".,；。)）") for p in re.findall(pat, s)]


# ---------------------------------------------------------------- 逐項檢查

def a1_structure(text, rep):
    """A1 七個必要段落都在。"""
    missing = [h for h in REQUIRED_HEADS if h not in text]
    if missing:
        rep.add(FAIL, "A1", "缺少段落：%s" % "、".join(missing))
    else:
        rep.add(OK, "A1", "七個必要段落都在")


def a2_placeholders(text, rep):
    """A2 沒有沒填完的佔位符。"""
    hit = [p for p in PLACEHOLDERS if p in text]
    if hit:
        rep.add(FAIL, "A2", "還有沒填完的佔位符：%s" % "、".join(hit))
    else:
        rep.add(OK, "A2", "沒有佔位符")


def a3_verdict(text, rep):
    """A3 判定必須是第六節那五類之一。"""
    m = re.search(r"\*\*判定\*\*：\s*([^\s\n（(]+)", text)
    if not m:
        rep.add(FAIL, "A3", "找不到「**判定**：」那一行")
        return
    v = m.group(1).strip()
    if v not in VERDICTS:
        rep.add(FAIL, "A3", "判定「%s」不在五類之內（%s）"
                % (v, "／".join(VERDICTS)))
    else:
        rep.add(OK, "A3", "判定 = %s" % v)


def a4_dimension(text, rep):
    """A4 方法：量綱是否相符，以及**不相符時不准用門檻**。

    這是第 151 列那個錯誤的直接攔截點：`iptm` 量的是「若形成複合體，
    幾何有多確定」，不是自由能，所以不能拿熱力學耦合能當它的門檻。
    """
    sec = _section(text, "## 一、方法")
    if not sec.strip():
        rep.add(FAIL, "A4", "方法段是空的")
        return
    m = re.search(r"同一種物理量嗎：\s*(是|否)", sec)
    if not m:
        rep.add(FAIL, "A4", "方法段沒有回答「同一種物理量嗎：是／否」")
        return
    same = m.group(1) == "是"
    stat = ""
    ms = re.search(r"合法的統計量是：(.*)", sec)
    if ms:
        stat = ms.group(1).strip()
    if same:
        rep.add(OK, "A4", "宣告量綱相符")
        return
    if not stat:
        rep.add(FAIL, "A4", "量綱不符，但沒有寫「合法的統計量是：」")
        return
    if re.search(r"門檻|threshold|cutoff|至少掉|超過.*sd", stat):
        rep.add(FAIL, "A4",
                "量綱不符卻宣稱可用門檻（「%s」）—— 第 151 列就是這個錯；"
                "量綱不符時合法的是區辨力（AUC）或排序相關，不是門檻" % stat)
    else:
        rep.add(OK, "A4", "量綱不符，改用：%s" % stat)


def a5_denominator(text, rep):
    """A5 資料：分母／虛無不得退化，且 sd 必須是有意義的尺度。

    第 149 列（sd = 0，比值未定義）與第 155 列（最大相鄰間隔 0.0018 > sd，
    分母取到失效的對照）都在這裡被擋下。
    """
    sec = _section(text, "## 二、資料")
    if not sec.strip():
        rep.add(FAIL, "A5", "資料段是空的")
        return
    mn = re.search(r"樣本數：\s*n\s*=\s*(\d+)", sec)
    if not mn:
        rep.add(FAIL, "A5", "資料段沒有寫「樣本數：n = 」")
    elif int(mn.group(1)) < 3:
        rep.add(FAIL, "A5", "n = %s，連變異都算不出來" % mn.group(1))
    else:
        rep.add(OK, "A5", "n = %s" % mn.group(1))

    msd = re.search(r"sd\s*=\s*(-?[\d.eE+-]+)", sec)
    mgap = re.search(r"最大相鄰間隔\s*=\s*(-?[\d.eE+-]+)", sec)
    if not msd or not mgap:
        rep.add(FAIL, "A5",
                "退化檢查沒寫完整 —— 要同時給「sd = 」與「最大相鄰間隔 = 」")
        return
    try:
        sd, gap = float(msd.group(1)), float(mgap.group(1))
    except ValueError:
        rep.add(FAIL, "A5", "退化檢查的數值讀不出來")
        return
    if sd == 0:
        rep.add(FAIL, "A5",
                "虛無的 sd = 0（退化）—— 任何「掉幾個 sd」的比值都未定義（第 149 列）")
        return
    # **形狀判定不在這裡算**。「最大相鄰間隔 > sd」這條舊規則有兩個毛病，
    # 2026-11-30 以模擬實測：①沒按 n 校正（單峰常態在 n=20 就有 25% 命中、
    # n=10 有 43%）；②就算校正了也幾乎沒有檢定力（兩群相距 6 個單位時只有 0.2%），
    # 因為分離本身會把整體 sd 撐大。正確的統計量是「最大間隔 ÷ 主群 sd」，
    # 臨界值隨 n 由模擬給出 —— 算在 `scripts/306_gate_validator.py` 的 `shape()`。
    # 這裡只要求作者**把那個判定寫下來**，並在判多峰時交代尺度怎麼處理。
    mm = re.search(r"多峰判定：\s*(是|否|不適用)", sec)
    if not mm:
        rep.add(FAIL, "A5",
                "沒有「多峰判定：是／否／不適用」那一行 —— "
                "判定由 scripts/306_gate_validator.py 的 shape() 算"
                "（最大間隔 ÷ 主群 sd，臨界值按 n 模擬），把結果寫進來")
        return
    if mm.group(1) == "是":
        if not A5_SCALE_HANDLED.search(sec):
            rep.add(FAIL, "A5",
                    "判定為多峰，但沒有交代尺度怎麼處理 —— "
                    "多峰時 sd 不是有意義的尺度（第 155 列）。"
                    "可接受的寫法：不以／不用／不拿／不做 sd、不當尺度、"
                    "改用／改以／改看／改成…、「沒被當成…尺度」、"
                    "「sd…不是…尺度」")
            return
        rep.add(OK, "A5", "虛無多峰且已交代尺度處理（sd %.4g、最大間隔 %.4g）"
                % (sd, gap))
    else:
        rep.add(OK, "A5", "虛無非退化、%s（sd %.4g、最大相鄰間隔 %.4g）"
                % ("形狀判定不適用" if mm.group(1) == "不適用" else "非多峰",
                   sd, gap))


def a6_background(text, rep):
    """A6 背景：至少要指名一項先前結果／文獻，並說明相容或矛盾。"""
    sec = _section(text, "## 三、背景")
    items = [ln for ln in sec.splitlines()
             if re.search(r"：\s*[*＊]{0,2}\s*(相容|矛盾)", ln)]
    if not items:
        rep.add(FAIL, "A6",
                "背景段沒有任何「<出處>：相容／矛盾」條目 —— "
                "新結論必須對得上既有結果，否則矛盾會留在報告裡互相打")
        return
    bad = []
    for ln in items:
        # **只看判定詞本身**。第一版用「'矛盾' in ln」，於是一句
        # 「…兩件事，不矛盾」的相容條目被誤判成未處理的矛盾（步驟 319 踩到）。
        m = re.search(r"[：:]\s*[*＊]{0,2}\s*(相容|矛盾|待定)", ln)
        if not m or m.group(1) != "矛盾":
            continue
        after = ln[m.end():].strip(" —-：:*＊")
        if len(after) < 10:
            bad.append(ln.strip())
    if bad:
        rep.add(FAIL, "A6", "有條目判「矛盾」但沒寫清楚怎麼處理：%s"
                % "；".join(bad))
    else:
        rep.add(OK, "A6", "%d 項背景比對，矛盾者都有說明" % len(items))


def a7_logic(text, rep):
    """A7 邏輯：至少兩步推論，每一步都要指得出證據，且路徑必須存在。"""
    sec = _section(text, "## 四、邏輯")
    steps = [ln for ln in sec.splitlines() if re.match(r"\s*\d+\.\s", ln)]
    if len(steps) < 2:
        rep.add(FAIL, "A7", "邏輯段不足兩步 —— 「中間有一步沒寫」是常見失誤")
        return
    missing_ev, missing_path = [], []
    for ln in steps:
        if "證據" not in ln:
            missing_ev.append(ln.strip()[:40])
            continue
        for p in _paths(ln):
            if not os.path.exists(os.path.join(BASE, p)):
                missing_path.append(p)
    if missing_ev:
        rep.add(FAIL, "A7", "這些步驟沒有標證據：%s" % "；".join(missing_ev))
    elif missing_path:
        rep.add(FAIL, "A7", "引用的證據檔不存在：%s" % "、".join(sorted(set(missing_path))))
    else:
        rep.add(OK, "A7", "%d 步推論，每步都有存在的證據檔" % len(steps))


def a8_scale(text, rep):
    """A8 尺度：本效應相對於同批資料裡已知可偵測效應的比例（V7）。"""
    sec = _section(text, "## 五、尺度")
    if "**尺度例外**" in sec:
        rep.add(WARN, "A8", "作者宣告尺度例外 —— 人工覆核這段的理由")
        return
    # **虛無結論的尺度要求是反過來的。** 宣稱「沒有效應」時，V7 的問題不是
    # 「效應會不會太小看不到」，而是「這個檢定有沒有能力看到值得在意的效應」。
    # 第一版只處理前者，於是一個有檢定力的虛無結論會被自己的稽核擋下
    # （步驟 319 實際踩到）。所以虛無結論改檢查：可偵測下限必須寫出來，
    # 而且**關切效應要高於那個下限** —— 否則才是真的沒有檢定力。
    if "**虛無結論**" in sec:
        mf = re.search(r"可偵測下限：\s*(-?[\d.eE+-]+)", sec)
        mc = re.search(r"關切效應：\s*(-?[\d.eE+-]+)", sec)
        if not mf or not mc:
            rep.add(FAIL, "A8",
                    "宣告為虛無結論，但沒有同時給「可偵測下限：」與「關切效應：」"
                    "—— 沒有這兩個數，「沒看到」與「看不到」分不開")
            return
        try:
            floor, care = float(mf.group(1)), float(mc.group(1))
        except ValueError:
            rep.add(FAIL, "A8", "可偵測下限或關切效應讀不出來")
            return
        if abs(care) < abs(floor):
            rep.add(FAIL, "A8",
                    "關切效應 %.4g 低於可偵測下限 %.4g —— 這個檢定連值得在意的"
                    "效應都看不到，所以「沒看到」不能當結論（只能寫無檢定力）"
                    % (care, floor))
        else:
            rep.add(OK, "A8",
                    "虛無結論：關切效應 %.4g 高於可偵測下限 %.4g，"
                    "所以「沒看到」是有檢定力的" % (care, floor))
        return
    m = re.search(r"比值：\s*(-?[\d.eE+-]+)", sec)
    if not m:
        rep.add(FAIL, "A8",
                "尺度段沒有「比值：」—— 沒有可比的已知效應本身就是警訊，"
                "真的沒有就寫「**尺度例外**」並說明")
        return
    try:
        r = float(m.group(1))
    except ValueError:
        rep.add(FAIL, "A8", "比值讀不出來")
        return
    if abs(r) < 0.10:
        rep.add(FAIL, "A8",
                "比值 %.3f < 0.10 —— 本效應不到已知可偵測效應的十分之一，"
                "先天無檢定力（V7）" % r)
    elif abs(r) > 5.0:
        # 第 155 列的真正錯誤在這裡：`max(A3, C1)` 取到一個**失效的對照**，
        # 「已知可偵測效應」因此只剩 0.0018，於是比值變成 7.5 倍，
        # 程式還印出「達成已知差距的 588%」。效應比「已知看得見的最大差距」
        # 大好幾倍，通常是參照壞了，不是效應驚人。
        if "**參照已驗證**" not in sec:
            rep.add(FAIL, "A8",
                    "比值 %.3f > 5 —— 本效應比「已知可偵測效應」大好幾倍，"
                    "通常表示那個參照退化了（第 155 列就是這樣）。"
                    "若參照真的可信，寫一行「**參照已驗證**：…」說明它在"
                    "該有訊號的那一組裡確實有訊號" % r)
        else:
            rep.add(WARN, "A8", "比值 %.3f > 5，但作者宣告參照已驗證 —— 人工覆核" % r)
    else:
        rep.add(OK, "A8", "比值 %.3f 在 0.10–5 之間" % r)


def a9_limits(text, rep):
    """A9 不能宣稱：每個結論都要自己寫出邊界。"""
    sec = _section(text, "## 六、不能宣稱")
    bullets = [ln for ln in sec.splitlines() if re.match(r"\s*[-*]\s+\S", ln)]
    if not bullets:
        rep.add(FAIL, "A9", "「不能宣稱」是空的 —— 沒有邊界的結論會被過度引用")
    else:
        rep.add(OK, "A9", "%d 條邊界" % len(bullets))


def a10_numbers(text, rep):
    """A10 結論句**與資料段**裡的數字，必須在被引用的檔案裡找得到。

    一開始只檢查結論句，結果步驟 319 的稽核在資料段把「最大相鄰間隔」
    寫成 0.00717（實際 0.0218）而沒有被抓到 —— 那正是這一關該抓的錯。
    """
    concl = _section(text, "## 結論句") + "\n" + _section(text, "## 二、資料")
    cited = set()
    for p in _paths(text):
        cited.add(p)
    # **刪除線裡的數字不是主張。** 報告既有的慣例是用 `~~…~~` 標已撤回的文字，
    # 而稽核紀錄要能寫下「我第一版填錯的是這個值」—— 那個錯值不該被要求有檔案可查。
    concl = re.sub(r"~~.*?~~", " ", concl, flags=re.S)
    # **只檢查寫成小數的數字。** 原本用 `"." in str(n)` 過濾，但所有數字都被
    # 解析成 float，所以 `str(200.0)` 也含小數點 —— 於是「10 格 × 20 樣本 = 200」
    # 這種算出來的整數、以及 `0.01/√12` 裡的 12，都被要求要有檔案可查。
    # 計數與公式常數不是量測值，改用原始字串判斷有沒有寫小數點。
    want = [float(t) for t in _num_texts(concl)
            if "." in t and abs(float(t)) < 1e6]
    if not want:
        rep.add(WARN, "A10", "結論句與資料段裡都沒有數字（描述性結論可以，但要確認是故意的）")
        return
    blob = ""
    for p in sorted(cited):
        fp = os.path.join(BASE, p)
        if os.path.isfile(fp) and os.path.getsize(fp) < 40 * 1024 * 1024:
            try:
                with open(fp, "rb") as fh:
                    blob += fh.read().decode("utf-8", "replace")
            except OSError:
                pass
    # 檔案裡是全精度（0.8197958…），結論句裡是四捨五入後的（0.820），
    # 所以不能用字串比對 —— 要把檔案裡的數字按**宣稱的位數**四捨五入再比。
    have = _nums(blob)
    lost = []
    for n in want:
        dec = len(("%r" % n).split(".")[-1]) if "." in ("%r" % n) else 0
        if not any(round(h, dec) == round(n, dec) for h in have):
            lost.append("%g" % n)
    if lost:
        rep.add(WARN, "A10",
                "結論句／資料段的這些數字在引用檔裡找不到（可能是四捨五入或打錯）：%s"
                % "、".join(lost))
    else:
        rep.add(OK, "A10", "結論句與資料段的 %d 個數字都在引用檔裡找到" % len(want))


CHECKS = [a1_structure, a2_placeholders, a3_verdict, a4_dimension,
          a5_denominator, a6_background, a7_logic, a8_scale, a9_limits,
          a10_numbers]


def check_file(path, quiet=False):
    with open(path, "rb") as fh:
        text = fh.read().decode("utf-8")
    rep = Report("結論稽核：%s" % os.path.relpath(path, BASE))
    for fn in CHECKS:
        fn(text, rep)
    if quiet:
        return sum(1 for r in rep.rows if r[0] == FAIL)
    return rep.show()


# ------------------------------------------------------- 預註冊↔稽核的配對

def first_commit_time(path):
    try:
        out = subprocess.check_output(
            ["git", "log", "--diff-filter=A", "--follow", "--format=%cI",
             "--", path], cwd=BASE, stderr=subprocess.DEVNULL)
    except (OSError, subprocess.CalledProcessError):
        return None
    lines = [l for l in out.decode().split() if l]
    if not lines:
        return None
    s = lines[-1]
    try:
        return dt.datetime.strptime(s[:19], "%Y-%m-%dT%H:%M:%S")
    except ValueError:
        return None


def check_pairing():
    """制度上線後新加入的每一份預先註冊，都要有對應的結論稽核。"""
    rep = Report("預註冊 ↔ 結論稽核 配對檢查（分界 %s）"
                 % PAIRING_CUTOFF.strftime("%Y-%m-%d %H:%M"))
    pre = sorted(glob.glob(os.path.join(RES, "*_PREREGISTRATION.md")))
    n_new = 0
    for p in pre:
        step = os.path.basename(p).split("_")[0]
        t = first_commit_time(os.path.relpath(p, BASE))
        if t is None:
            rep.add(WARN, "P0", "%s 還沒 commit，配對檢查跳過" % step)
            continue
        if t < PAIRING_CUTOFF:
            continue
        n_new += 1
        audit = os.path.join(RES, "%s_CONCLUSION_AUDIT.md" % step)
        if not os.path.exists(audit):
            rep.add(FAIL, "P1",
                    "步驟 %s 的預先註冊是制度上線後才加入的（%s），"
                    "但缺少 results/%s_CONCLUSION_AUDIT.md"
                    % (step, t.strftime("%m-%d %H:%M"), step))
        else:
            n = check_file(audit, quiet=True)
            if n:
                rep.add(FAIL, "P2", "步驟 %s 的結論稽核有 %d 項不通過" % (step, n))
            else:
                rep.add(OK, "P2", "步驟 %s：稽核齊備且通過" % step)
    if not n_new:
        rep.add(OK, "P1", "制度上線後還沒有新的預先註冊，無須配對")
    return rep.show()


# ------------------------------------------------------------------ 範本

TEMPLATE = """# 步驟 {step} 結論稽核

**稽核時間**：{now}
**對應預先註冊**：results/{step}_PREREGISTRATION.md
**判定**：TODO

## 結論句

（一到三句，就是要寫進報告的那幾句話。數字要與引用檔一致。）

## 一、方法

<!-- 這三處一律留（待填）：預設填好「是」「否」「相容」的話，
     沒動它們的作者也會通過 A4／A5／A6 —— 守門就等於永遠放行。
     留佔位符可以讓 A2 大聲失敗，那是正確的失敗方式。 -->

- 器材量的物理量：
- 真值／比較對象的物理量：
- 同一種物理量嗎：（待填）
- 若否，合法的統計量是：

## 二、資料

- 樣本數：n =
- 覆蓋度：
- 分母／虛無的分布形狀：（引用 results/...）
- 退化檢查：sd = ，最大相鄰間隔 = ，主群 sd =
- 多峰判定：（待填）—— 由 scripts/306_gate_validator.py 的 shape() 算
  （最大間隔 ÷ 主群 sd，臨界值按 n 模擬）。判多峰時還要寫明**不以 sd 當尺度**、改用什麼

## 三、背景

- 這個結論必須與下列先前結果／文獻相容：
  - 〈出處或 results/... 路徑〉：（待填 —— 擇一寫「相容」「矛盾」或「待定」）—— 說明

## 四、邏輯

1. 前提 → 推論（證據：results/...）
2. 前提 → 推論（證據：results/...）

## 五、尺度

- 本效應：
- 同批資料裡已知可偵測的效應：
- 比值：

## 六、不能宣稱

-
"""


# ------------------------------------------------------------------ 自我檢定

def _record(**kw):
    """組一份合格的稽核紀錄，再由各案例局部破壞它。"""
    d = dict(
        verdict="維持",
        concl="設計序列降低了目標對 DNA 的接觸，方向與機制一致。",
        q_inst="共摺疊預測的接觸機率（幾何）",
        q_truth="共摺疊預測的接觸機率（幾何）",
        same="是",
        stat="",
        n="20",
        cover="7/7 格",
        shape="單峰（引用 results/312_dna_block.json）",
        sd="0.0120",
        gap="0.0040",
        msd="0.0105",
        mm="否（由 scripts/306_gate_validator.py 的 shape() 算，臨界值按 n 模擬）",
        bg="〈results/311_orientation.json〉：相容 —— 方向量測與本結論不衝突",
        logic=("1. 打亂對照不降 → 下降不是長度假象（證據：results/312_dna_block.json）\n"
               "2. 設計品自身接觸 DNA 很低 → 沒有造出新的 DNA 結合體"
               "（證據：results/312_dna_block.csv）"),
        eff="0.0136",
        known="0.0422",
        ratio="0.322",
        limits="- 預測的幾何，不是親和力，也不是細胞功能",
    )
    d.update(kw)
    return """# 自我檢定紀錄

**稽核時間**：2026-11-30 15:00 (+0800)
**對應預先註冊**：results/312_PREREGISTRATION.md
**判定**：{verdict}

## 結論句

{concl}

## 一、方法

- 器材量的物理量：{q_inst}
- 真值／比較對象的物理量：{q_truth}
- 同一種物理量嗎：{same}
- 若否，合法的統計量是：{stat}

## 二、資料

- 樣本數：n = {n}
- 覆蓋度：{cover}
- 分母／虛無的分布形狀：{shape}
- 退化檢查：sd = {sd}，最大相鄰間隔 = {gap}，主群 sd = {msd}
- 多峰判定：{mm}

## 三、背景

- 這個結論必須與下列先前結果／文獻相容：
  - {bg}

## 四、邏輯

{logic}

## 五、尺度

- 本效應：{eff}
- 同批資料裡已知可偵測的效應：{known}
- 比值：{ratio}

## 六、不能宣稱

{limits}
""".format(**d)


# 四個案例直接取自誠實清單的真實錯誤，第五個是乾淨對照。
CASES = [
    ("T1 第 151 列：拿熱力學耦合能當幾何分數的門檻",
     dict(q_inst="AF3 的 iptm（若形成複合體，幾何有多確定）",
          q_truth="突變體相對野生型的耦合能差 ΔΔG（熱力學）",
          same="否",
          stat="相對 D1_best 至少掉 1 個打亂對照 sd 的門檻"),
     "A4"),
    ("T2 第 149 列：虛無的 sd = 0，比值未定義",
     dict(sd="0.0", gap="0.0"), "A5"),
    ("T3 第 155 列：已知可偵測效應來自失效的對照，比值 7.5 倍",
     dict(eff="0.0136", known="0.0018", ratio="7.556"), "A8"),
    ("T3b 判定多峰卻沒交代尺度怎麼處理",
     dict(mm="是"), "A5"),
    ("T4 第 151 列的另一半：效應不到已知可偵測效應的十分之一",
     dict(eff="0.0008", known="0.0422", ratio="0.019"), "A8"),
    ("T5 乾淨對照（應該全過）", dict(), None),
    ("T6 有檢定力的虛無結論（應該全過）",
     dict(concl="BACH1 項本身對這個依賴沒有可偵測的貢獻。",
          eff="0.0027",
          known="**虛無結論**：這一節是虛無結論，所以尺度的問題是檢定力\n"
                "- 可偵測下限：0.059\n- 關切效應：0.075",
          ratio="0.0057"), None),
    ("T7 沒有檢定力卻寫成虛無結論",
     dict(concl="沒有可偵測的貢獻。",
          eff="0.0027",
          known="**虛無結論**：這一節是虛無結論\n"
                "- 可偵測下限：0.200\n- 關切效應：0.075",
          ratio="0.0057"), "A8"),
]


def _fill_template_mechanically():
    """把範本的每個欄位機械式填成「不適用」。

    **為什麼要有這個檢定**：範本如果預設填好了合格的值，沒動它的作者也會過關 ——
    守門就等於永遠放行。本專案一晚上踩到四處同一類：
    「同一種物理量嗎：是」、「多峰判定：否」、背景示範行自己符合 A6 的正則、
    以及**範本預設 `判定：維持`**（五類裡最有利的那個）。
    公用 postflight 還多一處：A5 的豁免正則被自己的說明行觸發。
    所以這個檢定常駐：填滿「不適用」之後，硬關卡必須照樣不通過。
    """
    import re as _re
    t = TEMPLATE.format(step="999", now="2026-01-01 00:00 (+0800)")
    t = _re.sub(r"（待填[^）]*）", "不適用", t)
    t = t.replace("〈出處或 results/... 路徑〉", "不適用")
    t = t.replace("前提 → 推論（證據：results/...）", "不適用")
    t = t.replace("（引用 results/...）", "不適用")
    t = t.replace("TODO", "不適用")
    t = _re.sub(r"(?m)^(- [^：\n]*：)\s*$", r"\1不適用", t)
    t = _re.sub(r"(?m)^(- 樣本數：n =)\s*$", r"\1 不適用", t)
    t = _re.sub(r"(?m)^-\s*$", "- 不適用", t)
    return t


# 範本與措辭的常駐檢定。
# (標題, 文字, 必須 FAIL 的檢查碼集合 或 None=必須全過)
TPL_CASES = [
    ("TPL1 未填的範本（佔位符與判定都該被抓到）",
     TEMPLATE.format(step="999", now="2026-01-01 00:00 (+0800)"),
     {"A2", "A3"}),
    ("TPL2 機械式填「不適用」的範本（硬關卡不得降級）",
     _fill_template_mechanically(),
     {"A4", "A5", "A6", "A7", "A8"}),
]

# A5 多峰分支的措辭：該過的要過、該否的要否（放寬之後的陰性對照）
A5_WORDING_CASES = [
    ("多峰臂不以 sd 當尺度，改用保留率", True),
    ("TRIM21 臂的 sd 沒有被當成任何尺度使用", True),
    ("這一臂不拿 sd 當尺度", True),
    ("sd 在多峰時不是有意義的尺度", True),
    ("改以格間差距當尺度", True),
    ("我們有注意到這件事", False),
    ("多峰不影響結論", False),
    ("分布有兩群", False),
]


def selftest_template():
    """回傳失敗數。範本與措辭的檢定，與 CASES 分開計數。"""
    n_bad, n_tot = 0, 0
    for title, text, expect in TPL_CASES:
        n_tot += 1
        rep = Report("(內部)")
        for fn in CHECKS:
            fn(text, rep)
        codes = sorted(set(r[1] for r in rep.rows if r[0] == FAIL))
        if expect is None:
            good = not codes
            detail = "無 FAIL" if good else "預期全過，卻 FAIL 於 %s" % "、".join(codes)
        else:
            missing = expect - set(codes)
            good = not missing
            detail = ("擋下於 %s" % "、".join(codes)) if good else                      ("**沒擋下** —— 少了 %s（實際 FAIL：%s）"
                      % ("、".join(sorted(missing)), "、".join(codes) or "無"))
        print("%s %-56s %s" % ("  ok " if good else "FAIL ", title, detail))
        if not good:
            n_bad += 1
    bad_w = [(w, want) for w, want in A5_WORDING_CASES
             if bool(A5_SCALE_HANDLED.search(w)) != want]
    n_tot += 1
    if bad_w:
        n_bad += 1
        print("FAIL  %-56s %s" % ("TPL3 A5 措辭的正反對照",
                                  "判錯：%s" % "；".join(w for w, _ in bad_w)))
    else:
        print("  ok  %-56s %s" % ("TPL3 A5 措辭的正反對照",
                                  "%d 句全部判對（含 3 句陰性）"
                                  % len(A5_WORDING_CASES)))
    return n_bad, n_tot


def selftest():
    print("=" * 72)
    print("313 自我檢定：用誠實清單裡的真實錯誤餵進去，看擋不擋得下來")
    print("=" * 72)
    n_bad = 0
    for title, kw, expect in CASES:
        text = _record(**kw)
        rep = Report("(內部)")
        for fn in CHECKS:
            fn(text, rep)
        fails = [r for r in rep.rows if r[0] == FAIL]
        codes = sorted(set(r[1] for r in fails))
        if expect is None:
            good = not fails
            detail = "無 FAIL" if good else "預期全過，卻 FAIL 於 %s" % "、".join(codes)
        else:
            good = expect in codes
            detail = ("擋下於 %s" % "、".join(codes)) if good else \
                     ("**沒擋下** —— 預期 %s，實際 FAIL：%s"
                      % (expect, "、".join(codes) or "無"))
        print("%s %-56s %s" % ("  ok " if good else "FAIL ", title, detail))
        if not good:
            n_bad += 1
            for r in fails:
                print("        · %s %s" % (r[1], r[2]))
    nb_t, nt_t = selftest_template()
    n_bad += nb_t
    tot = len(CASES) + nt_t
    print("-" * 72)
    print("自我檢定：%d/%d 通過" % (tot - n_bad, tot))
    return n_bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check")
    ap.add_argument("--template")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--pairing", action="store_true")
    a = ap.parse_args()

    if a.template:
        now = dt.datetime.now().strftime("%Y-%m-%d %H:%M (+0800)")
        sys.stdout.write(TEMPLATE.format(step=a.template, now=now))
        return 0
    if a.selftest:
        return 1 if selftest() else 0
    if a.pairing:
        return 1 if check_pairing() else 0
    if a.check:
        p = a.check if os.path.isabs(a.check) else os.path.join(BASE, a.check)
        if not os.path.exists(p):
            sys.stderr.write("找不到：%s\n" % p)
            return 2
        return 1 if check_file(p) else 0
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
