#!/usr/bin/env python
"""步驟 310 的閘門可失敗性實測（預先註冊承諾、原本漏寫的那一支）。

步驟 310 的結論是「這把尺在我們的系統上不成立」（G4 不過）。
一個**永遠**不過的守門和一個永遠放行的守門一樣沒有資訊量，
所以這裡要證明兩件事：
  ① G4 在**它被校準的表示法**上會過 —— 不過不是程式寫死的；
  ② 其餘守門（G1 定框、G2 虛無、標的視窗）各自能被打不過。

用法：env/protdes/bin/python -I scripts/310_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
import json
import os
import sys
import tempfile

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
VOIDS = ("VOID_scorer_fails_known_case", "VOID_register_inconsistent",
         "VOID_null_degenerate", "VOID_target_window_missing")


def fresh():
    s = _u.spec_from_file_location("m310",
                                   f"{BASE}/scripts/310_score_candidates.py")
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = "m310"
    s.loader.exec_module(m)
    return m


def run(m, tag, tmp):
    stem = os.path.join(tmp, tag)
    sys.argv = ["310", "--outstem", stem]
    m.main()
    d = json.load(open(stem + ".json"))
    return d.get("verdict", {}).get("call"), d


def use_calibrated_native(m, poly_l_ref=False):
    """把 G4 的已知答案換成**校準時的表示法**：UniProt bZIP 的 40 殘基視窗。

    這就是步驟 310 的 D1 診斷所做的事；D1 在那裡算出 -2.000（會結合側），
    所以 G4 在這個表示法下應該要過。
    """
    orig = m.binder_seq
    win, _why = m.M307.zipper_window("NFE2L2")
    m.NAT_LEN = len(win)

    def patched(name, d):
        if name == m.NAT:
            return win, []
        if poly_l_ref and name == m.REF:
            return "L" * m.D1_LEN, []
        return orig(name, d)

    m.binder_seq = patched
    return win


def main():
    tmp = tempfile.mkdtemp(prefix="310gate_")
    res = []

    # 1：G4 能不能過？換成校準時的 40 殘基視窗表示法
    m = fresh()
    win = use_calibrated_native(m)
    call, d = run(m, "t1_calibrated_native", tmp)
    g4 = d.get("G4_known_case", {})
    fg = d.get("G3_selectivity", {}).get("frame_grouping", {})
    # G4 在校準表示法上會過（-2.000，落在實測會結合側），所以「不過」不是寫死的。
    # 而且**過了之後**才看得到第二件事：候選之間 0.65 kcal/mol 的差距
    # 框內差為 0 —— 完全由重新定框造成，不是選擇性訊號。
    ok = (bool(g4.get("pass")) and call == "ruler_sees_only_frame_reassignment"
          and fg.get("spread_is_frame_reassignment") is True
          and fg.get("max_within_frame_spread") == 0.0)
    res.append(("G4 在校準表示法上會過（天然 NRF2 換成 %d 殘基視窗）" % len(win),
                "G4 pass=%s → %s" % (g4.get("pass"), call),
                "G4 pass=True 且判定為定框假訊號", ok))

    # 2：G1 定框 —— 把核心位置整體位移一格，它們就不再落在 a／d 位
    m = fresh()
    m.CORE = [p + 1 for p in m.CORE]
    call, _ = run(m, "t2_core_shifted", tmp)
    res.append(("G1 定框與結構證據一致（核心位置位移一格）", call,
                "VOID_register_inconsistent",
                call == "VOID_register_inconsistent"))

    # 3：G2 虛無非退化 —— 參照候選換成單一殘基重複，打亂後逐位元相同
    m = fresh()
    use_calibrated_native(m, poly_l_ref=True)
    call, _ = run(m, "t3_degenerate_null", tmp)
    res.append(("G2 打亂虛無非退化（參照候選換成 poly-L）", call,
                "VOID_null_degenerate", call == "VOID_null_degenerate"))

    # 4：標的視窗取不到 —— 加一個不存在的標的
    m = fresh()
    m.TARGETS = list(m.TARGETS) + ["NOT_A_GENE"]
    call, _ = run(m, "t4_missing_window", tmp)
    res.append(("標的視窗必須全部取到（加一個不存在的標的）", call,
                "VOID_target_window_missing",
                call == "VOID_target_window_missing"))

    # 5（陽性對照）：原封不動 → 必須重現已發布的判定
    call, d = run(fresh(), "t5_untouched", tmp)
    ok = (call == "VOID_scorer_fails_known_case"
          and d["G1_sequences"]["pass"] is True
          and d["G4_known_case"]["pass"] is False)
    res.append(("陽性對照（不動任何輸入）", call,
                "VOID_scorer_fails_known_case", ok))

    print()
    print("=" * 96)
    print("步驟 310 閘門可失敗性實測")
    print("=" * 96)
    n = 0
    for name, got, want, okk in res:
        print("  %-4s %-44s 期望 %-34s 實際 %s"
              % ("過" if okk else "不過", name, want, got))
        n += int(okk)
    print("-" * 96)
    print("結果：%d / %d" % (n, len(res)))
    print("暫存輸出：%s" % tmp)
    return 0 if n == len(res) else 1


if __name__ == "__main__":
    sys.exit(main())
