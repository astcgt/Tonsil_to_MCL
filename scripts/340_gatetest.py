#!/usr/bin/env python
"""步驟 340 的閘門可失敗性實測。

用法：env/tonsilmcl/bin/python -I scripts/340_gatetest.py
"""
# preflight-env: env/tonsilmcl
import importlib.util as _u
import json
import os
import sys
import tempfile

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"


def fresh():
    s = _u.spec_from_file_location("m340",
                                   f"{BASE}/scripts/340_family_positioning.py")
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = "m340"
    s.loader.exec_module(m)
    return m


def run(m, tag, tmp, extra=()):
    stem = os.path.join(tmp, tag)
    sys.argv = ["340", "--outstem", stem] + list(extra)
    m.main()
    d = json.load(open(stem + ".json"))
    return d.get("verdict", {}).get("call"), d


def main():
    tmp = tempfile.mkdtemp(prefix="340gate_")
    res = []

    # 1：把陽性對照換成一個本來就不必需的基因 → G1 必須判不過
    m = fresh()
    m.POS_CTRL = "MAFA"
    call, _ = run(m, "t1_bad_poscontrol", tmp)
    res.append(("G1 已知答案（陽性對照換成非必需基因）", call,
                "VOID_depmap_mismatch", call == "VOID_depmap_mismatch"))

    # 2：離線 → 四條文獻陳述都取不到 → 毒性段落只能寫未知
    call, _ = run(fresh(), "t2_offline", tmp, extra=["--no-net"])
    res.append(("G3 文獻逐字查證（離線，取不到任何句子）", call,
                "VOID_literature_unverified", call == "VOID_literature_unverified"))

    # 3：把被緩衝的標的換成廣泛必需基因 → 緩衝假說應該**不**成立
    m = fresh()
    m.TARGET = "RPL13A"
    call, d = run(m, "t3_wrong_target", tmp)
    sub = d.get("Q2_paralogue_buffer", {}).get("call")
    res.append(("G2 兩個方向都出得來（標的換成廣泛必需基因）", sub,
                "paralogue_buffer_not_supported",
                sub == "paralogue_buffer_not_supported"))

    # 4（陽性對照）：原封不動
    call, d = fresh(), None
    call, d = run(fresh(), "t4_untouched", tmp)
    ok = (call == "family_level_toxicity_reasoning_rewritten"
          and d["Q3_literature"]["n_verified"] >= 1
          and d["Q3_literature"]["n_verified"] < d["Q3_literature"]["n_total"])
    res.append(("陽性對照（不動輸入；且必須有未查證的那一條）", call,
                "family_level_toxicity_reasoning_rewritten", ok))

    print()
    print("=" * 86)
    print("步驟 340 閘門可失敗性實測")
    print("=" * 86)
    n = 0
    for name, got, want, okk in res:
        print("  %-4s %-40s 期望 %-40s 實際 %s"
              % ("過" if okk else "不過", name, want, got))
        n += int(okk)
    print("-" * 86)
    print("結果：%d / %d" % (n, len(res)))
    print("暫存輸出：%s" % tmp)
    return 0 if n == len(res) else 1


if __name__ == "__main__":
    sys.exit(main())
