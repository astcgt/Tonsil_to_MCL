#!/usr/bin/env python
"""步驟 277：起跑前的程式與邏輯檢查（負責人 2026-11-28 指示：跑之前要先檢查）。

規則**全部來自這個專案實際踩過的坑**，不是通用 linter。每一條都註明出處。
用法：
    env/tonsilmcl/bin/python -I scripts/277_preflight.py scripts/275_markers_heldout.py
    env/tonsilmcl/bin/python -I scripts/277_preflight.py --all          # 掃 26x–27x
退出碼：0 全過或只有提醒；1 有 FAIL。**有 FAIL 就不要排程。**
"""
import argparse
import ast
import glob
import importlib.util
import json
import os
import re
import subprocess
import sys

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
OK, WARN, FAIL = "過", "提醒", "**不通過**"


def sh(cmd):
    return subprocess.run(cmd, shell=True, cwd=BASE, capture_output=True,
                          text=True).stdout.strip()


def mask_strings_and_comments(src):
    """把註解與「單獨成句、沒被使用的字串」（docstring 之類）換成同長度的空白，保留行號。

    這樣 C4 的樣式比對只會打到真正會執行的程式碼。

    **當參數用的字串要留著**（2026-11-30 用合成腳本實測修正）：舊版把所有字串常數都遮掉，
    而在 Python 裡 `pgrep -f`、`git add -A` 正是寫在傳給 subprocess 的字串裡 ——
    所以這幾條在 Python 腳本上永遠抓不到；金鑰更只會以字串出現，金鑰檢查等於從來沒有作用。
    """
    import io
    import tokenize
    lines = src.split("\n")
    try:
        toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    except Exception:
        return src
    spans = [(t.start, t.end) for t in toks if t.type == tokenize.COMMENT]
    try:
        for node in ast.walk(ast.parse(src)):
            if isinstance(node, ast.Expr) and isinstance(getattr(node, "value", None), ast.Constant) \
                    and isinstance(node.value.value, str):
                spans.append(((node.lineno, node.col_offset), (node.end_lineno, node.end_col_offset)))
    except SyntaxError:
        pass
    for (r1, c1), (r2, c2) in spans:
        for r in range(r1, r2 + 1):
            i = r - 1
            if i >= len(lines):
                break
            a = c1 if r == r1 else 0
            b = c2 if r == r2 else len(lines[i])
            lines[i] = lines[i][:a] + " " * max(0, b - a) + lines[i][b:]
    return "\n".join(lines)


class Report:
    def __init__(self, path):
        self.path = path
        self.rows = []

    def add(self, level, code, msg):
        self.rows.append((level, code, msg))

    def failed(self):
        return any(r[0] == FAIL for r in self.rows)

    def show(self):
        print("\n=== %s ===" % os.path.relpath(self.path, BASE))
        for level, code, msg in self.rows:
            print("  [%-6s] %-4s %s" % (level, code, msg))


# ---------------------------------------------------------------- 檢查項 ---
def c1_syntax(src, tree, rep):
    """C1 語法與編譯。"""
    try:
        compile(src, rep.path, "exec")
        rep.add(OK, "C1", "語法與編譯通過")
    except SyntaxError as e:
        rep.add(FAIL, "C1", "語法錯誤：第 %s 行 %s" % (e.lineno, e.msg))


def c2_import(rep):
    """C2 模組層級可載入（抓 import 錯誤、模組層級 NameError）。

    出處：270 系列是用 heredoc 寫出來的，模組層級常數打錯只有載入才會發現。
    """
    # 被檢查的檔可能不在 scripts/ 裡（例如從 git 歷史抽出來當對照），
    # 而這些腳本會 `import _compat` —— 所以要把 scripts/ 補進 sys.path，
    # 否則會產生與被檢查程式無關的假警報。
    sp = os.path.join(BASE, "scripts")
    if sp not in sys.path:
        sys.path.insert(0, sp)
    # 有些腳本刻意跑在**別的環境**（例 env/esmfold 才有 transformers）。
    # 用預設環境載入會產生與被檢查程式無關的假 FAIL，而假警報會訓練人
    # 忽略檢查器 —— 等於把檢查器廢掉。所以腳本可以用一行宣告它的環境：
    #     # preflight-env: env/esmfold
    # 宣告了就改用那個環境的 python 去載入。
    src0 = open(rep.path).read()
    m_env = re.search(r"^#\s*preflight-env:\s*(\S+)", src0, re.M)
    if m_env:
        py = os.path.join(BASE, m_env.group(1), "bin", "python")
        if os.path.exists(py):
            r = subprocess.run([py, "-c",
                                "import importlib.util as u,sys;"
                                "sp=u.spec_from_file_location('_pf',sys.argv[1]);"
                                "m=u.module_from_spec(sp);sp.loader.exec_module(m)",
                                rep.path], cwd=BASE, capture_output=True, text=True)
            if r.returncode == 0:
                rep.add(OK, "C2", "模組層級載入成功（用宣告的環境 %s）"
                        % m_env.group(1))
            else:
                tail = (r.stderr or "").strip().splitlines()
                rep.add(FAIL, "C2", "在宣告的環境 %s 載入失敗：%s"
                        % (m_env.group(1), tail[-1] if tail else "?"))
            return
        rep.add(FAIL, "C2", "宣告的環境不存在：%s" % m_env.group(1))
        return
    spec = importlib.util.spec_from_file_location("_pf", rep.path)
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
        rep.add(OK, "C2", "模組層級載入成功")
    except SystemExit:
        rep.add(OK, "C2", "模組層級載入成功（以 SystemExit 結束，正常）")
    except Exception as e:
        rep.add(FAIL, "C2", "載入失敗：%s: %s" % (type(e).__name__, e))


def c3_prereg(src, rep):
    """C3 預先註冊：被引用的檔案必須存在、而且**必須已經 commit**。

    出處：本專案的全部可信度來自「規則先寫定」；273/274 的 commit 先於執行。
    """
    m = re.findall(r"results/(\d+\w*_PREREGISTRATION\.md)", src)
    if not m:
        rep.add(WARN, "C3", "docstring 沒有引用預先註冊檔 —— 若這支會產生新結論，先寫一份")
        return
    for f in sorted(set(m)):
        p = "results/" + f
        if not os.path.exists(os.path.join(BASE, p)):
            rep.add(FAIL, "C3", "引用的預先註冊檔不存在：%s" % p)
            continue
        c = sh("git log -1 --date=format:'%m-%d %H:%M' "
               "--format='%h %ad' -- " + p)
        if not c:
            rep.add(FAIL, "C3", "%s 還沒 commit —— 先 commit 再跑，否則無法證明規則先寫定" % p)
        else:
            rep.add(OK, "C3", "%s 已 commit（%s）" % (p, c.replace("\t", " ")))
        txt = open(os.path.join(BASE, p)).read()
        if "事先預測" not in txt:
            rep.add(WARN, "C3", "%s 沒有「事先預測」節 —— 判對判錯都要能計分" % p)
        # 正文裡的時間戳記必須與 git 的 commit 時間一致。
        # 為什麼要查（實測犯過兩次）：預先註冊的全部價值在於「寫在看到數字之前」，
        # 所以檔案裡的時間必須可被 git 驗證；寫錯的時鐘數字會讓整份註冊的
        # 可信度變成無法查核。
        mt = re.search(r"寫成時間：(\d{4})-(\d{2})-(\d{2})\s+(\d{2}):(\d{2})", txt)
        # **必須用「加入該檔的那一次 commit」**，不是最後一次變動 ——
        # 後者會被事後的更正 commit 蓋掉，把一份合格的註冊誤判成不合格（實測發生過）。
        git_t = sh("git log --diff-filter=A --date=format:'%Y-%m-%d %H:%M' "
                   "--format='%ad' -- " + p).strip().splitlines()
        git_t = git_t[-1] if git_t else ""
        if mt and git_t:
            said = "%s-%s-%s %s:%s" % mt.groups()
            # 允許 30 分鐘誤差（1800 秒；先寫檔、稍後 commit 是正常流程）。
            # 舊註解寫 15 分鐘，與程式碼不一致；負責人 2026-11-30 裁示維持實際執行的 30 分鐘（D-017）。
            try:
                import datetime as _dt
                a = _dt.datetime.strptime(said, "%Y-%m-%d %H:%M")
                b = _dt.datetime.strptime(git_t, "%Y-%m-%d %H:%M")
                delta = (b - a).total_seconds()
                if delta < -60:
                    rep.add(FAIL, "C3", "%s 正文寫「%s」**晚於**它被加入的 commit"
                                        "「%s」—— 時鐘數字寫錯了"
                            % (p, said, git_t))
                elif delta > 1800:
                    rep.add(FAIL, "C3", "%s 正文寫「%s」但直到「%s」才 commit"
                                        "（相隔 %.0f 分）—— 這段空窗期無法證明"
                                        "規則先寫定" % (p, said, git_t, delta / 60))
                else:
                    rep.add(OK, "C3", "%s 的時間戳記與加入 commit 一致（相隔 %.0f 分）"
                            % (p, delta / 60))
            except Exception:
                pass


def c4_landmines(src, rep):
    """C4 這個專案踩過的具體地雷（逐條註明出處）。"""
    rules = [
        (r"\bnp\.char\.", FAIL, "np.char 在 object/category 陣列上會丟 "
         "TypeError（275 實測）→ 改用 pandas .str"),
        (r"pgrep\s+-f", FAIL, "pgrep -f 會匹配迴圈自己（踩過 3 次）→ 用 kill -0 PID"),
        (r"/tmp/claude[-\w]*", FAIL, "寫死了工作階段暫存路徑（AI 痕跡，218 踩過）→ 用環境變數"),
        (r"git\s+add\s+-A|git\s+commit\s+(-a\b|-am)", FAIL,
         "git add -A / commit -a 會掃進別的工作階段的檔（CLAUDE.md 第 6 節禁止）"),
        (r"getsize\([^)]*\)\s*<", WARN,
         "用檔案大小判斷下載完整性不可靠（被中斷的檔過得了門檻，275 實測）→ 真的開檔驗證"),
        (r"trust_remote_code\s*=\s*True", FAIL,
         "trust_remote_code=True 會執行下載來的程式碼（235 擋下過）"),
        (r"AIzaSy|api[_-]?key\s*=\s*[\"'][A-Za-z0-9_\-]{20,}", FAIL,
         "疑似金鑰寫死在程式裡（紅線 1）→ 只從 .secrets/ 讀"),
    ]
    # **只看真正會執行的程式碼**：用 tokenize 把註解與字串常數（含 docstring）
    # 整體遮掉，但保留行號。
    # 為什麼不能只過濾 `#` 開頭的行（實測踩到兩次假警報）：
    #   ① 260_scheduler.py 的**模組 docstring** 裡有一句在警告 `pgrep -f` 的坑；
    #   ② 本檔自己的規則字串會整串命中。
    # 註解裡寫「不要用 git add -A」是在警告它，不是在用它。
    scan = mask_strings_and_comments(src)
    if os.path.abspath(rep.path) == os.path.abspath(__file__):
        rep.add(OK, "C4", "跳過本檔自己（規則字串會整串命中）")
        return
    hit = False
    for pat, level, msg in rules:
        # 金鑰本來就藏在字串裡，要比對原文；其餘規則比對遮掉註解與 docstring 後的程式碼
        target = src if pat.startswith("AIzaSy") else scan
        for mt in re.finditer(pat, target):
            ln = target[:mt.start()].count("\n") + 1
            rep.add(level, "C4", "第 %d 行：%s" % (ln, msg))
            hit = True
    if not hit:
        rep.add(OK, "C4", "沒有命中已知地雷")


def c5_gate_liveness(src, tree, rep):
    """C5 閘門活性：門檻常數必須真的被比較，判定旗標必須真的進輸出。

    出處：275 第一次執行的 G0「虛無核糖體比例 < 5%」因為基因名是 ENSEMBL 識別碼
    而結構上恆為 0 → **永遠通過、不可能失敗的假閘門**（CLAUDE.md 第 4 節紅線）。
    這裡抓的是靜態可查的那一半：常數定義了卻沒用、或算了卻沒寫進輸出。
    """
    consts = []
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and re.match(
                        r"^(G\d|C\d|H\d|MIN_|MAX_|N_|.*_MIN_|.*_MAX_|.*_CUT|"
                        r".*_THRESH|.*_P$|BONF.*|PAN_.*|TOPN|SEED)", t.id):
                    consts.append(t.id)
    body = src
    unused = []
    for c in consts:
        # 定義那一行不算使用
        uses = len(re.findall(r"\b%s\b" % re.escape(c), body)) - 1
        if uses <= 0:
            unused.append(c)
    if unused:
        rep.add(FAIL, "C5", "門檻常數定義了但沒被使用（死閘門）：%s" % ", ".join(unused))
    else:
        rep.add(OK, "C5", "%d 個門檻常數都有被使用" % len(consts))

    # 判定旗標是否進輸出
    flags = set(re.findall(r'"(pass|passes|confirmed)"\s*:', body))
    if re.search(r"json\.dump\(", body):
        if flags:
            rep.add(OK, "C5", "判定旗標有寫進輸出（%s）" % "、".join(sorted(flags)))
        else:
            rep.add(WARN, "C5", "輸出裡找不到 pass/passes/confirmed —— 判定要可事後查核")
    else:
        rep.add(WARN, "C5", "沒有 json.dump —— 結論要落地成檔案才可查證")


def c6_verdict_last(src, rep):
    """C6 守門失敗時必須**提前結束**，不得算完才說作廢。

    出處：270 的 G0 判否後直接 return，所以 AIFM2 的數字沒被計算也沒被看到 ——
    這是「不先偷看答案」的實作保證。
    """
    has_void = bool(re.search(r"VOID|作廢|controls_failed", src))
    early = bool(re.search(r"(VOID|controls_failed)[\s\S]{0,400}?\breturn\b", src))
    if not has_void:
        rep.add(WARN, "C6", "找不到 VOID／作廢路徑 —— 守門失敗時該怎麼辦要寫出來")
    elif early:
        rep.add(OK, "C6", "守門失敗時有提前 return（不會先算出答案再說作廢）")
    else:
        rep.add(WARN, "C6", "有 VOID 路徑但沒看到提前 return —— 確認不會先算完主結果")


def c7_outputs(src, rep):
    """C7 輸出路徑：排程用的 --done 條件要對得上真的會寫出來的檔。"""
    outs = sorted(set(re.findall(r"\{RES\}/([0-9A-Za-z_\.]+\.(?:json|csv|csv\.gz))",
                                 src)))
    if outs:
        rep.add(OK, "C7", "會寫出：%s（--done 用最後寫出的那個）" % "、".join(outs))
    else:
        rep.add(WARN, "C7", "找不到明確的輸出檔路徑")


def c8_isolation(rep):
    """C8 `python -I`：scratchpad 的檔名會遮蔽標準庫（踩過）。"""
    rep.add(OK, "C8", "提醒：排程指令一律用 `python -I`（隔離模式）")


def c9_binaries(src, rep):
    """C9 程式裡寫死的外部執行檔必須存在，**而且它的 shebang 解釋器也必須存在**。

    出處（2026-11-29 實測）：這個專案的目錄從 `Tonsil_MCL_diff` 改名成
    `Tonsil_to_MCL`，於是所有 venv 的 console script（`env/*/bin/<工具>`）
    的 shebang 都指向已不存在的舊路徑。`subprocess` 會丟
    `FileNotFoundError`，而那個錯誤指的是**解釋器**不是腳本 ——
    非常容易被誤判成「工具沒安裝」。
    """
    pats = re.findall(r'f?"\{BASE\}/([A-Za-z0-9_./-]+)"', src)
    cands = [x for x in set(pats) if "/bin/" in x or x.endswith((".sh", ".py"))]
    if not cands:
        rep.add(OK, "C9", "沒有寫死的外部執行檔")
        return
    bad = []
    for c in sorted(cands):
        fp = os.path.join(BASE, c)
        if not os.path.exists(fp):
            bad.append("%s 不存在" % c)
            continue
        try:
            with open(fp, "rb") as fh:
                head = fh.read(2)
                if head == b"#!":
                    fh.seek(0)
                    interp = fh.readline().decode("utf-8", "replace")[2:].split()[0]
                    if interp and not os.path.exists(interp):
                        bad.append("%s 的 shebang 指向不存在的 %s" % (c, interp))
        except Exception:
            pass
    for b in bad:
        rep.add(FAIL, "C9", b)
    if not bad:
        rep.add(OK, "C9", "%d 個寫死的外部路徑都可用（含 shebang 解釋器）"
                % len(cands))

MANUAL = [
    "門檻在最壞情況下**有可能達到**嗎？（265 的 ±50% 相對容差做不到）",
    "每個對照在**它應該有訊號的那一組**裡真的有訊號嗎？（270 的 ALB 地板對地板）",
    "機制翻成統計量的**方向**寫對了嗎？（270 的 H3 符號寫反）",
    "這個守門**有可能失敗**嗎？拿虛無／亂序輸入餵它會不會真的判否？（275 的假閘門）",
    "切分給多個 worker 的子集**互斥**嗎？（同目錄並行會互相破壞）",
    "**跑完之後**：寫 `results/NNN_CONCLUSION_AUDIT.md`，"
    "跑 `python3 -I scripts/313_conclusion_audit.py --check <那份>`，"
    "過了才可以把結論說出去（負責人 2026-11-30 指示）",
]


def check(path):
    rep = Report(os.path.abspath(path))
    src = open(rep.path).read()
    try:
        tree = ast.parse(src)
    except SyntaxError as e:
        rep.add(FAIL, "C1", "語法錯誤：第 %s 行 %s" % (e.lineno, e.msg))
        return rep
    c1_syntax(src, tree, rep)
    c2_import(rep)
    c3_prereg(src, rep)
    c4_landmines(src, rep)
    c5_gate_liveness(src, tree, rep)
    c6_verdict_last(src, rep)
    c7_outputs(src, rep)
    c8_isolation(rep)
    c9_binaries(src, rep)
    c10_yardstick(src, rep)
    c12_background(src, rep)
    return rep


# 制度上線（2026-11-30 15:00）前就已提交的註冊，不追溯 —— 事後改寫已提交的
# 註冊等於破壞「規則先寫定」本身。名單寫死以便審計。
PREREG_BEFORE_C12 = {
    "220", "230", "240", "250", "255", "256", "262", "263", "265", "267",
    "269", "270", "271", "272", "273", "274", "275", "276", "278", "280",
    "281", "283", "285", "286", "287", "289", "290", "292", "294", "295",
    "297", "301", "302", "304", "307", "308", "309", "310", "312",
}


def c12_background(src, rep):
    """C12 背景一致性：預先註冊必須指名這個預測要與哪些既有結果相容。

    負責人 2026-11-30 指示「所有結論檢查和方法、背景、邏輯是否相符」。
    方法由 C10（七關尺規驗證）管、邏輯由 C5／C6 管，**背景原本沒有關卡** ——
    報告各節之間的數字互相矛盾，正是第 5 節要主動回報的情況之一。
    這一關在跑之前就要求把「要對得上誰」寫下來，跑完之後由
    `scripts/313_conclusion_audit.py` 的 A6 核對。
    """
    m = re.findall(r"results/(\d+)\w*_PREREGISTRATION\.md", src)
    if not m:
        return
    for step in sorted(set(m)):
        cand = glob.glob(os.path.join(BASE, "results",
                                      "%s*_PREREGISTRATION.md" % step))
        if not cand:
            continue
        with open(cand[0], encoding="utf-8") as fh:
            txt = fh.read()
        name = os.path.basename(cand[0])
        old = step in PREREG_BEFORE_C12
        if "背景一致性" not in txt:
            rep.add(WARN if old else FAIL, "C12",
                    "%s 沒有「背景一致性」節 —— 要先寫下這個預測必須與哪些"
                    "既有結果／文獻相容，以及若矛盾該怎麼處理%s"
                    % (name, "（制度上線前的既有註冊，不追溯）" if old else ""))
            continue
        hits = re.findall(r"[：:]\s*[*＊]{0,2}\s*(相容|矛盾|待定)", txt)
        if not hits:
            rep.add(WARN if old else FAIL, "C12",
                    "%s 的背景一致性節沒有任何「<出處>：相容／矛盾／待定」條目"
                    % name)
        else:
            rep.add(OK, "C12", "%s 的背景一致性有 %d 項比對" % (name, len(hits)))



def c10_yardstick(src, rep):
    """C10 尺規驗證：有門檻的預先註冊，必須回答「這個門檻為什麼成立」。

    出處：同一類錯誤已經犯過五次（誠實清單第 134、144、149、150、151 列）——
    **器材量的量、拿來當真值的量、以及寫下的門檻，三者並不互相成立。**
    其中 V1（量綱）與 V5（可比性）程式抓不到，只能靠書面回答，
    所以這一關的工作是**強制提問**；V2／V3／V4／V6／V7 由
    `scripts/306_gate_validator.py` 用對照組的真實資料自動驗證。
    """
    m = re.findall(r"results/(\d+\w*_PREREGISTRATION\.md)", src)
    if not m:
        return
    # **既有註冊不追溯**：這一關是 2026-11-30 才建立的，而已經提交的註冊不該被
    # 事後改寫（改寫等於破壞「規則先寫定」本身）。所以舊檔只提醒、不擋，
    # 名單寫死在這裡以便審計；**2026-11-30 之後的新註冊一律適用**。
    GRANDFATHERED = {
        "290_PREREGISTRATION.md", "292_PREREGISTRATION.md",
        "294_PREREGISTRATION.md", "295_PREREGISTRATION.md",
        "297_PREREGISTRATION.md", "301_PREREGISTRATION.md",
        "302_PREREGISTRATION.md", "304_PREREGISTRATION.md",
    }
    need = ["V1", "V2", "V3", "V4", "V5", "V6", "V7"]
    for f in sorted(set(m)):
        path = os.path.join(BASE, "results", f)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            txt = fh.read()
        # 只有「以虛無 sd／標準差為尺」或寫了門檻數字的註冊才要求
        has_thr = bool(re.search(r"門檻|threshold|≥|≤|個\s*(?:打亂|虛無)?\s*(?:標準差|sd)",
                                 txt))
        if not has_thr:
            continue
        if "尺規驗證" not in txt:
            lvl = WARN if f in GRANDFATHERED else FAIL
            rep.add(lvl, "C10",
                    "%s 有門檻但沒有「尺規驗證」節 —— "
                    "依第 134/144/149/150/151 列的教訓，門檻要先驗證再寫死%s"
                    % (f, "（2026-11-30 前的既有註冊，不追溯）"
                       if f in GRANDFATHERED else ""))
            continue
        missing = [k for k in need if k not in txt]
        if missing:
            rep.add(WARN if f in GRANDFATHERED else FAIL, "C10",
                    "%s 的尺規驗證缺 %s —— 七關要逐項回答（V1 量綱、V2 虛無非退化、"
                    "V3 虛無形狀、V4 可達性、V5 可比性、V6 複合分數變異、V7 尺度對比）"
                    % (f, "／".join(missing)))
        else:
            rep.add(OK, "C10", "%s 的尺規驗證七關都有回答" % f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scripts", nargs="*")
    ap.add_argument("--all", action="store_true", help="掃 scripts/26*.py 與 27*.py")
    ap.add_argument("--quiet-manual", action="store_true")
    a = ap.parse_args()
    paths = list(a.scripts)
    if a.all:
        paths += sorted(glob.glob(f"{BASE}/scripts/26*.py")
                        + glob.glob(f"{BASE}/scripts/27*.py"))
    if not paths:
        ap.error("給至少一支腳本，或用 --all")
    reps = [check(p) for p in dict.fromkeys(paths)]
    for r in reps:
        r.show()
    bad = [r for r in reps if r.failed()]
    print("\n" + "=" * 60)
    print("掃過 %d 支｜不通過 %d 支" % (len(reps), len(bad)))
    for r in bad:
        print("  ✗ %s" % os.path.relpath(r.path, BASE))
    if not a.quiet_manual:
        print("\n--- 以下五件事程式查不出來，排程前自己逐條確認 ---")
        for i, m in enumerate(MANUAL, 1):
            print("  %d. %s" % (i, m))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
