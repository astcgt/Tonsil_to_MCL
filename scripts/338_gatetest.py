#!/usr/bin/env python
"""步驟 338 的閘門可失敗性實測。

每一條守門都要能被打不過 —— 否則它只是裝飾（277 的手動第四條、
誠實清單第 148 列「篩選永遠放行」換來的規則）。

做法：匯入真正的 `338_negative_design.py`，**只換輸入**（真值標籤、骨架序列、
對照用的那一對蛋白、字母表、窮舉器），然後跑真正的 `main()`，看判定是否如預期。

用法：env/protdes/bin/python -I scripts/338_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
import itertools
import json
import os
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"


def fresh():
    """每個情境都重新載入模組，避免上一個情境的 patch 殘留。"""
    s = _u.spec_from_file_location("m338", f"{BASE}/scripts/338_negative_design.py")
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = "m338"
    s.loader.exec_module(m)
    return m


def run(m, tag, tmp):
    stem = os.path.join(tmp, tag)
    sys.argv = ["338", "--outstem", stem]
    rc = m.main()
    d = json.load(open(stem + ".json"))
    return rc, d.get("verdict", {}).get("call"), d


def main():
    tmp = tempfile.mkdtemp(prefix="338gate_")
    results = []

    # ---- 情境 1：真值標籤打亂 → AUC 掉到 0.5 → G1 兩種算法都不過 ----
    m = fresh()
    real_truth = m.M307.load_truth()

    def shuffled_truth():
        rng = np.random.default_rng(7)
        kd = [r["kd"] for r in real_truth]
        rng.shuffle(kd)
        return [{"p1": r["p1"], "p2": r["p2"], "kd": k}
                for r, k in zip(real_truth, kd)]

    m.M307.load_truth = shuffled_truth
    rc, call, _ = run(m, "t1_shuffled_truth", tmp)
    results.append(("G1 已知答案（真值打亂）", call, "VOID_no_usable_statistic",
                    call == "VOID_no_usable_statistic"))

    # ---- 情境 2：骨架換成同質多聚體 → 打亂後分數不動 → G2 虛無退化 ----
    m = fresh()
    real_zw = m.M307.zipper_window

    def poly_zw(gene):
        if gene == "POLYK":
            return "K" * 40, "SYNTH:1-40"
        return real_zw(gene)

    m.M307.zipper_window = poly_zw
    m.SCAFFOLDS = ["POLYK"]
    rc, call, _ = run(m, "t2_degenerate_null", tmp)
    results.append(("G2 虛無非退化（同質骨架）", call, "VOID_null_degenerate",
                    call == "VOID_null_degenerate"))

    # ---- 情境 3：對照換成一對本來就分得開的蛋白 → G3 判人工製品 ----
    m = fresh()
    m.PARALOG_B = "FOS"          # MAFG vs FOS：實測與能量都分得很開
    rc, call, _ = run(m, "t3_artefact", tmp)
    results.append(("G3 人工製品對照（換成分得開的一對）", call,
                    "VOID_margins_are_artefact",
                    call == "VOID_margins_are_artefact"))

    # ---- 情境 4：窮舉器少吐一條 → 覆蓋閘門 ----
    m = fresh()
    real_product = itertools.product

    class DroppingItertools:
        @staticmethod
        def product(*a, **k):
            out = list(real_product(*a, **k))
            return iter(out[:-1])          # 故意少一條

    m.itertools = DroppingItertools
    rc, call, _ = run(m, "t4_incomplete", tmp)
    results.append(("Q3 覆蓋零缺漏（窮舉少一條）", call,
                    "VOID_incomplete_enumeration",
                    call == "VOID_incomplete_enumeration"))

    # ---- 情境 5：字母表只剩一個殘基 → 約束不成立 → 沒有可報的邊際 ----
    m = fresh()
    m.ALPHABET = ["L"]
    rc, call, _ = run(m, "t5_single_letter", tmp)
    results.append(("V7／keep 約束（字母表只剩 L）", call,
                    "no_margin_above_detectable_scale",
                    call == "no_margin_above_detectable_scale"))

    # ---- 情境 6（陽性對照）：原封不動 → 必須過 ----
    m = fresh()
    rc, call, _ = run(m, "t6_untouched", tmp)
    results.append(("陽性對照（不動任何輸入，必須放行）", call,
                    "negative_design_feasible_on_measured_energies",
                    call == "negative_design_feasible_on_measured_energies"))

    print()
    print("=" * 78)
    print("步驟 338 閘門可失敗性實測")
    print("=" * 78)
    npass = 0
    for name, got, want, ok in results:
        print("  %-4s %-34s 期望 %-44s 實際 %s"
              % ("過" if ok else "不過", name, want, got))
        npass += int(ok)
    print("-" * 78)
    print("結果：%d / %d" % (npass, len(results)))
    print("暫存輸出：%s" % tmp)
    return 0 if npass == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
