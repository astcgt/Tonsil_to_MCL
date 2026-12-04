#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""步驟 337：一次跑完所有閘門與自我測試，印一張判定表。

為什麼有這一支
--------------
本專案的查證分散在七、八支腳本裡（112／113／114／115／306／313，加上家目錄的
公用工具）。「全部都跑過了」這句話之前靠人記，而人會漏 —— 漏掉的那一支正好是
出問題的那一支，是本專案已經發生過的事（第 185／198／199／200 列都是人工逐句
核對才抓到的）。這一支把「全部跑一遍」變成一個指令、一張表、一個退出碼。

它**不是**新的檢查，而是既有檢查的集合：每一項的判定邏輯都在它自己那支腳本裡，
337 只負責呼叫與匯總。所以它不會、也不該產生任何新結論。

含三項倉庫外的公用工具（`~/tools` 底下，依全帳號規則不進 git）。找不到就標「跳過」，
不算失敗 —— 但會印出來，免得「跳過」被當成「通過」。

退出碼：0 全過；1 有不通過。跳過不影響退出碼，但會列在表上。

用法
----
    env/protdes/bin/python -I scripts/337_full_check.py
    env/protdes/bin/python -I scripts/337_full_check.py --quick   # 跳過重建與真實渲染
"""
import os
import subprocess
import sys
import time

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY = os.path.join(BASE, "env/protdes/bin/python")
RENDER_PY = os.path.join(BASE, "env/render/bin/python")
RENDER_LIB = os.path.join(BASE, "env/render/lib")
HOME = os.path.expanduser("~")
SYS_PY = "/usr/bin/python3"


def run(argv, env=None, cwd=BASE, timeout=1800):
    e = dict(os.environ)
    e.update(env or {})
    t0 = time.time()
    try:
        r = subprocess.run(argv, cwd=cwd, env=e, capture_output=True, text=True,
                           timeout=timeout)
        return r.returncode, (r.stdout + r.stderr), time.time() - t0
    except subprocess.TimeoutExpired:
        return 124, "**逾時**（%d 秒）" % timeout, time.time() - t0
    except OSError as ex:
        return 127, "無法執行：%s" % ex, time.time() - t0


def last(out, n=1):
    lines = [l for l in out.strip().split("\n") if l.strip()]
    return " ｜ ".join(lines[-n:])[:150] if lines else "（無輸出）"


CHECKS = [
    # (名稱, 指令, 需要的檔案, 說明)
    ("306 守門尺規自我測試", [PY, "-I", "scripts/306_gate_validator.py", "--selftest"],
     None, "V1–V7 與 shape() 的合成案例、4 個歷史錯誤"),
    ("313 結論稽核自我測試", [PY, "-I", "scripts/313_conclusion_audit.py", "--selftest"],
     None, "A1–A10 的正反對照"),
    ("313 預註冊↔稽核配對", [PY, "-I", "scripts/313_conclusion_audit.py", "--pairing"],
     None, "分界後每份預先註冊都要有通過的稽核"),
    ("115 出處閘門自我測試", [PY, "-I", "scripts/115_claim_provenance.py", "--selftest"],
     None, "R1–R6 的合成案例與兩次事故重演"),
    ("115 交件版出處對帳", [PY, "-I", "scripts/115_claim_provenance.py", "--check"],
     None, "交件版每個帶數字的主張都指得出未被推翻的出處"),
    ("112 計數與引用閘門", [PY, "-I", "scripts/112_build_report.py"],
     None, "判定計數、各文件引用、無 AI 痕跡、呼叫 313 與 115"),
    ("117 建置繳交報告", [PY, "-I", "scripts/117_build_mainline.py"],
     None, "FINAL_REPORT.html／.zh.html 建得出來，六張圖與 GIF 都在"),
    ("113 頁數估算（參考值）", [PY, "-I", "scripts/113_estimate_pages.py"],
     None, "估算，不守門：圖頁低估約 110 mm；頁數由下一項認定"),
    ("114 真實渲染頁數", [RENDER_PY, "-I", "scripts/114_render_check.py"],
     RENDER_PY, "Chromium 實際排版，兩語言各正好 5 頁 —— 這是頁數的關卡"),
    ("336 motif 群稽核重跑", [PY, "-I", "scripts/336_motif_group_audit.py"],
     None, "從原始檔重算 eRegulon 表的計數"),
    ("336 結論稽核", [PY, "-I", "scripts/313_conclusion_audit.py", "--check",
                   "results/336_CONCLUSION_AUDIT.md"], None, "十一項全過才算"),
    ("公用版 postflight 平行比對",
     [SYS_PY, "-I", os.path.join(HOME, "tools/postflight/parity_tonsil.py")],
     os.path.join(HOME, "tools/postflight/parity_tonsil.py"),
     "313 與 ~/bin/postflight 的判定要一致（已知刻意差異除外）"),
    ("gpusched 待命診斷自我測試",
     [SYS_PY, "-I", os.path.join(HOME, "tools/gpusched/selftest_block_reasons.py")],
     os.path.join(HOME, "tools/gpusched/selftest_block_reasons.py"),
     "七條「卡在哪個資源」的分支"),
    ("gpusched 完成判定自我測試",
     [SYS_PY, "-I", os.path.join(HOME, "tools/gpusched/selftest_classify.py")],
     os.path.join(HOME, "tools/gpusched/selftest_classify.py"),
     "rc × 完成檢查的四種組合，含「看起來像判定、其實是崩潰」那一種"),
]

SLOW = {"114 真實渲染頁數", "112 計數與引用閘門", "117 建置繳交報告", "336 motif 群稽核重跑"}


def rebuild_is_deterministic():
    """同樣的輸入重建兩次，輸出要逐位元相同。"""
    outs = ["FINAL_REPORT.html", "FINAL_REPORT.zh.html"]
    before = {}
    for f in outs:
        with open(os.path.join(BASE, f), "rb") as fh:
            before[f] = fh.read()
    rc, out, _ = run([PY, "-I", "scripts/117_build_mainline.py"])
    if rc:
        return False, "重建失敗：%s" % last(out)
    diff = []
    for f in outs:
        with open(os.path.join(BASE, f), "rb") as fh:
            if fh.read() != before[f]:
                diff.append(f)
    return (not diff), ("逐位元相同" if not diff else "這些檔重建後變了：%s" % "、".join(diff))


def main():
    quick = "--quick" in sys.argv
    env_render = {"LD_LIBRARY_PATH": RENDER_LIB}
    rows, fails, skips = [], 0, 0
    for name, argv, need, note in CHECKS:
        if quick and name in SLOW:
            rows.append(("跳過", name, "--quick 指定跳過", note)); skips += 1; continue
        if need and not os.path.exists(need):
            rows.append(("跳過", name, "找不到 %s" % need, note)); skips += 1; continue
        rc, out, secs = run(argv, env_render if argv[0] == RENDER_PY else None)
        ok = (rc == 0)
        fails += 0 if ok else 1
        rows.append(("過" if ok else "不通過", name,
                     "%.0fs　%s" % (secs, last(out)), note))
    if not quick:
        ok, msg = rebuild_is_deterministic()
        fails += 0 if ok else 1
        rows.append(("過" if ok else "不通過", "117 重建可重現性", msg,
                     "同輸入重建兩次，輸出逐位元相同"))
    w = max(len(r[1]) for r in rows)
    print("=" * 100)
    print("步驟 337：全專案查證匯總（%s）" % time.strftime("%Y-%m-%d %H:%M %z"))
    print("=" * 100)
    for verdict, name, detail, note in rows:
        mark = {"過": "  ok ", "不通過": "FAIL ", "跳過": " -- "}[verdict]
        print("%s %-*s %s" % (mark, w, name, detail))
        print("%s %-*s （%s）" % (" " * 5, w, "", note))
    print("-" * 100)
    print("結果：%d 過、%d 不通過、%d 跳過" % (len(rows) - fails - skips, fails, skips))
    if skips:
        print("**跳過不等於通過** —— 上面標「--」的項目這一次沒有實際執行。")
    if fails:
        print("\n有項目不通過，結論不要說出去。")
        return 1
    print("\n全部通過。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
