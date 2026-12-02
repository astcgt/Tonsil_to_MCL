#!/usr/bin/env python
"""步驟 339 的閘門可失敗性實測（合成結構 ＋ 換區段定義）。

每一條守門都要能被打不過，而且**判定要能兩個方向都出現** ——
一個永遠回「家族共有」的分類器沒有資訊量（誠實清單第 148 列的教訓）。

用法：env/protdes/bin/python -I scripts/339_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
import json
import os
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
PDB = f"{BASE}/data/structures/7x5e.pdb"


def fresh():
    s = _u.spec_from_file_location("m339",
                                   f"{BASE}/scripts/339_surface_feasibility.py")
    m = _u.module_from_spec(s)
    m.__dict__["__name__"] = "m339"
    s.loader.exec_module(m)
    return m


def run(m, tag, tmp, pdb=PDB):
    stem = os.path.join(tmp, tag)
    sys.argv = ["339", "--outstem", stem, "--pdb", pdb]
    m.main()
    d = json.load(open(stem + ".json"))
    return d.get("verdict", {}).get("call"), d


def rewrite_pdb(src, dst, fn):
    """照行改寫 ATOM／HETATM 的座標；其餘行原樣保留。"""
    with open(src) as fh, open(dst, "w") as out:
        for ln in fh:
            if ln.startswith(("ATOM", "HETATM")):
                ch = ln[21]
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                nx, ny, nz = fn(ch, x, y, z)
                ln = "%s%8.3f%8.3f%8.3f%s" % (ln[:30], nx, ny, nz, ln[54:])
            out.write(ln)


def main():
    tmp = tempfile.mkdtemp(prefix="339gate_")
    res = []

    # 情境 1：把第二套複本的座標打亂 → 兩套複本的表面圖不一致
    noisy = os.path.join(tmp, "noisy_copy.pdb")
    rng = np.random.default_rng(0)
    rewrite_pdb(PDB, noisy,
                lambda ch, x, y, z: ((x, y, z) if ch not in ("E", "F", "G", "H")
                                     else tuple(np.array([x, y, z])
                                                + rng.normal(0, 5.0, 3))))
    call, _ = run(fresh(), "t1_noisy", tmp, pdb=noisy)
    res.append(("G1 兩套複本一致（第二套加 5 Å 雜訊）", call,
                "VOID_copies_disagree", call == "VOID_copies_disagree"))

    # 情境 2：把 DNA 搬到 100 Å 外 → 移除 DNA 不會讓面積增加
    faraway = os.path.join(tmp, "dna_far.pdb")
    rewrite_pdb(PDB, faraway,
                lambda ch, x, y, z: ((x + 100.0, y, z)
                                     if ch in ("C", "D", "G", "H") else (x, y, z)))
    m = fresh()
    # 搬走 DNA 本身會讓兩套複本的 SASA 相關略降（原始值 0.804 本來就勉強），
    # 而本情境要測的是 G4／G4b，所以把 G1 的門檻在這一個情境放寬並寫明。
    m.G1_RHO = 0.70
    call, _ = run(m, "t2_dna_far", tmp, pdb=faraway)
    res.append(("G4b 有訊號的管線對照（DNA 搬到 100 Å 外，G1 門檻放寬到 0.70）", call,
                "VOID_sasa_pipeline_broken", call == "VOID_sasa_pipeline_broken"))

    # 情境 3：把區段定義縮成 4 個殘基 → 面積不足，這條路被否決
    m = fresh()
    # 縮成鹼性區裡的四個殘基：面積很小，但**仍然碰 DNA**，
    # 所以 G4 的訊號還在、不會提前 void —— 這一關真的只測面積。
    m.EHR = (51, 54)
    call, _ = run(m, "t3_tiny_face", tmp)
    res.append(("G3 面積夠不夠（受測面縮成 4 個碰 DNA 的殘基）", call,
                "surface_too_small_to_target", call == "surface_too_small_to_target"))

    # 情境 4（分類器的陰性對照）：把查詢換成拉鍊面 →
    # 它在序列上**是**小 MAF 比較特有的，所以不該回「家族共有」
    m = fresh()
    m.SPEC_SEGMENTS = {"EHR": m.ZIP, "zipper": m.ZIP}   # 只換分類器的查詢
    call, d = run(m, "t4_zipper_as_query", tmp)
    got = d["G2_specificity"]["call"]
    res.append(("G2 兩個方向都出得來（查詢換成拉鍊面）", got,
                "EHR_is_small_MAF_specific", got == "EHR_is_small_MAF_specific"))

    # 情境 5（陽性對照）：原封不動 → 必須得到實際判定
    call, d = run(fresh(), "t5_untouched", tmp)
    ok = (call == "surface_area_does_not_refute_the_route"
          and d["G2_specificity"]["call"]
          == "EHR_is_family_wide_not_small_MAF_specific")
    res.append(("陽性對照（不動任何輸入）", call,
                "surface_area_does_not_refute_the_route", ok))

    print()
    print("=" * 86)
    print("步驟 339 閘門可失敗性實測")
    print("=" * 86)
    n = 0
    for name, got, want, okk in res:
        print("  %-4s %-36s 期望 %-44s 實際 %s"
              % ("過" if okk else "不過", name, want, got))
        n += int(okk)
    print("-" * 86)
    print("結果：%d / %d" % (n, len(res)))
    print("暫存輸出：%s" % tmp)
    return 0 if n == len(res) else 1


if __name__ == "__main__":
    sys.exit(main())
