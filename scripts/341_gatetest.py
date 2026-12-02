#!/usr/bin/env python
"""步驟 341 的閘門可失敗性實測：每一道守門都用合成輸入推一次，看它會不會真的擋下來。

為什麼需要這一支：預先註冊寫「每一條都可能失敗」只是宣稱。
本專案的歷史錯誤有一半落在「守門永遠放行」上（見 CLAUDE.md 第 4 節「沈默不等於成功」）。
所以每個會產生結論的步驟都要有一支這個。

五個情境：
  1. 動過的能量表        → G1 應判 VOID_baseline_not_reproduced
  2. 偏誤的 AUC 實作      → 交叉比對應判 VOID_auc_implementations_disagree
  3. 偏誤只出現在虛無附近 → G2 應判 VOID_null_not_centred
  4. HP 覆蓋強制壓到 0.5  → G3 應判 VOID_hp_coverage_too_low
  5. 破壞邊際的對稱性     → 「平移是常數」這個量測應該變成非零（證明它是活的）
  6. 不動任何東西        → 應得真正的判定，且 G1 逐位元重現

用法：env/protdes/bin/python -I scripts/341_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
import json
import os
import sys
import tempfile

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"


def fresh():
    sp = _u.spec_from_file_location("_m341", f"{BASE}/scripts/341_stability_term.py")
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = "_m341"
    sp.loader.exec_module(m)
    return m


def run(m, extra=(), tag="x"):
    d = tempfile.mkdtemp(prefix="341gate_")
    stem = os.path.join(d, tag)
    argv = sys.argv
    sys.argv = ["341_stability_term.py", "--outstem", stem, "--nshuf", "40"] + list(extra)
    try:
        rc = m.main()
    finally:
        sys.argv = argv
    with open(f"{stem}.json", encoding="utf-8") as fh:
        return rc, json.load(fh)


def main():
    rows = []

    def record(n, what, expect, got, ok, detail=None):
        r = {"scenario": n, "what": what, "expected": expect, "got": got,
             "pass": bool(ok)}
        if detail:
            r["detail"] = detail
        rows.append(r)
        print("[341gate] 情境 %d %s：預期 %s，實得 %s → %s"
              % (n, what, expect, got, "過" if ok else "**不過**"), flush=True)

    # --- 1. 動過的能量表：G1 必須抓到 -------------------------------
    m = fresh()
    m.M300.AA["I"]["N"] = 0.0          # 原值 +4.9，把專一性的主訊號拆掉
    m.M300.AA["N"]["I"] = 0.0          # 原值 +4.3
    rc, o = run(m, tag="s1")
    call = o.get("verdict", {}).get("call")
    record(1, "把 I↔N 的耦合能改成 0", "VOID_baseline_not_reproduced", call,
           call == "VOID_baseline_not_reproduced",
           {"observed_M0_auc": o["G1_known_answer"]["M0"]["observed"],
            "known": o["G1_known_answer"]["M0"]["known"],
            "rc": rc})

    # --- 2. 偏誤的 AUC 實作：交叉比對必須抓到 -----------------------
    m = fresh()
    _orig = m.fast_auc
    m.fast_auc = lambda y, s: _orig(y, s) + 0.01
    rc, o = run(m, tag="s2")
    call = o.get("verdict", {}).get("call")
    record(2, "秩次法 AUC 整體偏 +0.01", "VOID_auc_implementations_disagree", call,
           call == "VOID_auc_implementations_disagree",
           {"max_abs_diff": o["auc_implementation_crosscheck"]["max_abs_diff"],
            "rc": rc})

    # --- 3. 偏誤只出現在虛無附近：G2 必須抓到 -----------------------
    # 0.55 以下一律拉到 0.55 —— 真分數（0.77／0.81）不受影響，所以交叉比對會過，
    # 但打亂標籤後的虛無被整批推離 0.5。這正是「虛無沒有居中」該擋的情形。
    m = fresh()
    _orig3 = m.fast_auc
    m.fast_auc = lambda y, s: max(_orig3(y, s), 0.55)
    rc, o = run(m, tag="s3")
    call = o.get("verdict", {}).get("call")
    record(3, "只把虛無附近的 AUC 推到 0.55 以上", "VOID_null_not_centred", call,
           call == "VOID_null_not_centred",
           {"crosscheck_passed":
            o["auc_implementation_crosscheck"]["max_abs_diff"] <= 1e-12,
            "G2_M0_ci95": o["G2_null"]["M0"]["ci95"], "rc": rc})

    # --- 4. HP 覆蓋不足：G3 必須抓到 --------------------------------
    m = fresh()
    rc, o = run(m, extra=["--force-hp-cover", "0.5"], tag="s4")
    call = o.get("verdict", {}).get("call")
    record(4, "把 HP 覆蓋強制壓到 0.50", "VOID_hp_coverage_too_low", call,
           call == "VOID_hp_coverage_too_low",
           {"n_pairs_ok": o["G3_hp_coverage"]["n_pairs_ok"], "rc": rc})

    # --- 5. 破壞邊際對稱性：「平移是常數」必須不再成立 ---------------
    m = fresh()
    rc, o = run(m, extra=["--break-margin-symmetry"], tag="s5")
    q = o.get("Q2_rerank_338", {})
    dev = q.get("margin_shift_is_constant_within_scaffold", {})
    worst = max((v["max_abs_deviation_from_constant"] for v in dev.values()),
                default=0.0)
    sp = q.get("spearman_within_scaffold_M0_vs_M2_rounded", {})
    worst_sp = min(sp.values(), default=1.0)
    ok5 = worst > 1e-6 and worst_sp < 1.0 - 1e-9
    record(5, "binder 的 HP 只加到小 MAF 側",
           "平移不再是常數、收同分後的同骨架 Spearman < 1",
           "最大偏離 %.4g、Spearman 最小 %.9f" % (worst, worst_sp), ok5,
           {"deviation": dev, "spearman_within_scaffold_rounded": sp, "rc": rc})

    # --- 6. 不動任何東西：應得真判定，G1 逐位元重現 -----------------
    m = fresh()
    rc, o = run(m, tag="s6")
    call = o.get("verdict", {}).get("call")
    g1 = o["G1_known_answer"]
    exact = (g1["M0"]["abs_diff"] == 0.0 and g1["M1"]["abs_diff"] == 0.0)
    sp6 = o["Q2_rerank_338"]["spearman_within_scaffold_M0_vs_M2_rounded"]
    ok6 = (call in ("stability_term_improves_discrimination",
                    "stability_term_does_not_improve_discrimination")
           and exact and all(abs(v - 1.0) < 1e-12 for v in sp6.values()))
    record(6, "不動任何東西", "真判定 ＋ G1 逐位元重現 ＋ 收同分後同骨架 Spearman = 1",
           "%s（G1 逐位元 %s）" % (call, "是" if exact else "否"), ok6,
           {"auc": o["model_auc"]["M0"]["auc"],
            "spearman_within_scaffold_rounded": sp6,
            "spearman_raw": o["Q2_rerank_338"]["spearman_within_scaffold_M0_vs_M2"],
            "rc": rc})

    out = {"what": "步驟 341 每一道守門的可失敗性實測",
           "nshuf_used": 40,
           "note": "情境 1–4 期待 VOID；情境 5 期待一個被量出來的非零偏離；情境 6 期待真判定",
           "scenarios": rows,
           "n_pass": sum(1 for r in rows if r["pass"]),
           "n_total": len(rows)}
    out["pass"] = bool(out["n_pass"] == out["n_total"])
    p = f"{BASE}/results/341_gatetest.json"
    json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
    print("\n[341gate] %d/%d 通過 → %s"
          % (out["n_pass"], out["n_total"], "全部守門都可能失敗"
             if out["pass"] else "**有守門擋不下來**"), flush=True)
    print("[341gate] 輸出：results/341_gatetest.json", flush=True)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
