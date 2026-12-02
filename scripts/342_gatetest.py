#!/usr/bin/env python
"""步驟 342 的閘門可失敗性實測：用**合成結構**把每一道守門各推一次。零 GPU。

為什麼需要這一支：預先註冊寫「每一條都可能失敗」只是宣稱。
本專案歷史錯誤有一半落在「守門永遠放行」（CLAUDE.md 第 4 節）。

合成結構是理想 α 螺旋（每殘基上升 1.5 Å、半徑 2.3 Å、轉 100°），
兩條並排；要反平行就把第二條的軸向反轉；要破壞定框就沿軸位移一個殘基；
要做「不是螺旋」就把上升改成 3.4 Å（伸展鏈，d(CA_i,CA_i+4) ≈ 13.6 Å，落在 [5,7] 之外）。

六個情境：
  1. 序列與預先註冊不符          → VOID_sequence_mismatch_vs_prereg
  2. binder 的 a 位整體位移 1    → G0 晶體對照判否 → VOID_register_readout_invalid
  3. 連天然那格都做成反平行      → G1 判否 → VOID_orientation_ruler_or_model_invalid
  4. 每格只給 10 個樣本          → G5 判否 → VOID_insufficient_samples
  5. 對判定函式餵一個 iptm 欄位  → G6 判否 → VOID_confidence_score_leaked
  6. 天然平行、設計反平行、樣本足 → 真判定，且方向判定與合成的事實相符

用法：env/protdes/bin/python -I scripts/342_gatetest.py
"""
# preflight-env: env/protdes
import importlib.util as _u
import json
import os
import shutil
import sys
import tempfile

import numpy as np

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"

CIF_COLS = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id",
            "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id",
            "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy",
            "B_iso_or_equiv", "auth_seq_id", "auth_asym_id",
            "pdbx_PDB_model_num"]

RISE_HELIX = 1.5
RISE_EXTENDED = 3.4
RADIUS = 2.3
TURN_DEG = 100.0


def fresh():
    sp = _u.spec_from_file_location("_m342",
                                    f"{BASE}/scripts/342_cofold_geometry.py")
    m = _u.module_from_spec(sp)
    m.__dict__["__name__"] = "_m342"
    sp.loader.exec_module(m)
    return m


def helix(n, x_off, up=True, rise=RISE_HELIX, shift=0):
    """理想螺旋的 CA 座標；up=False 就是軸向反轉（反平行）。"""
    out = []
    for i in range(n):
        k = i + shift
        th = np.deg2rad(TURN_DEG * k)
        z = rise * k * (1.0 if up else -1.0)
        out.append(np.array([x_off + RADIUS * np.cos(th),
                             RADIUS * np.sin(th), z]))
    return out


def write_cif(path, chains):
    """chains = [(鏈名, [xyz, ...])]。只寫 CA，夠三個讀數用。"""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("data_synthetic\nloop_\n")
        for c in CIF_COLS:
            fh.write("_atom_site.%s\n" % c)
        aid = 1
        for ch, xs in chains:
            for i, xyz in enumerate(xs, start=1):
                fh.write("ATOM %d C CA . ALA %s 1 %d ? %.3f %.3f %.3f "
                         "1.00 50.00 %d %s 1\n"
                         % (aid, ch, i, xyz[0], xyz[1], xyz[2], i, ch))
                aid += 1
        fh.write("#\n")


def build(root, cell_orientation, n_samples=20, binder_shift=0,
          scram_extended=True, n_res=40, neg_name="CTRLNEG_scram"):
    """為每格寫 n_samples 個合成樣本。cell_orientation: {格名: 'parallel'|'antiparallel'}"""
    for cell, orient in cell_orientation.items():
        binder = cell.split("__", 1)[1]
        up = (orient == "parallel")
        rise = RISE_EXTENDED if (binder == neg_name and scram_extended) \
            else RISE_HELIX
        for s in range(n_samples):
            # 每個樣本加一點抖動，否則 sd = 0（虛無退化）
            jitter = 0.02 * ((s % 5) - 2)
            tgt = helix(n_res, 0.0)
            bnd = helix(n_res, 9.0 + jitter, up=up, rise=rise,
                        shift=binder_shift)
            write_cif(os.path.join(root, cell, "seed-%d" % (s // 5 + 1),
                                   "pred.model_idx_%d.cif" % s),
                      [("A", tgt), ("B", bnd)])


def patch_listers(m, root):
    def lister(name):
        import glob
        return sorted(glob.glob(os.path.join(root, name, "seed-*",
                                             "pred.model_idx_*.cif")))
    m.af3_cifs = lister
    m.chai_cifs = lister


def run(m, extra=(), tag="x"):
    d = tempfile.mkdtemp(prefix="342gate_")
    stem = os.path.join(d, tag)
    argv = sys.argv
    sys.argv = ["342_cofold_geometry.py", "--stage", "score",
                "--outstem", stem] + list(extra)
    try:
        rc = m.main()
    finally:
        sys.argv = argv
    with open(f"{stem}.json", encoding="utf-8") as fh:
        return rc, json.load(fh)


def all_cells(m, orient_for):
    return {m.cell_name(t, b): orient_for(t, b)
            for t in m.TARGETS for b in m.BINDER_ORDER}


def main():
    rows = []
    tmproots = []

    def record(n, what, expect, got, ok, detail=None):
        r = {"scenario": n, "what": what, "expected": expect, "got": got,
             "pass": bool(ok)}
        if detail:
            r["detail"] = detail
        rows.append(r)
        print("[342gate] 情境 %d %s：預期 %s，實得 %s → %s"
              % (n, what, expect, got, "過" if ok else "**不過**"), flush=True)

    def newroot():
        d = tempfile.mkdtemp(prefix="342struct_")
        tmproots.append(d)
        return d

    # --- 1. 序列與預先註冊不符 ---------------------------------------
    m = fresh()
    m.PREREG_SEQS = dict(m.PREREG_SEQS)
    m.PREREG_SEQS["D_1ASN"] = "A" * 40
    rc, o = run(m, tag="s1")
    call = o.get("verdict", {}).get("call")
    record(1, "把註冊序列表改掉", "VOID_sequence_mismatch_vs_prereg", call,
           call == "VOID_sequence_mismatch_vs_prereg",
           {"mismatches": o["sequence_crosscheck_vs_prereg"]["mismatches"],
            "rc": rc})

    # --- 2. binder 的 a 位整體位移 1 → 晶體對照該垮 ------------------
    m = fresh()
    rc, o = run(m, extra=["--shift-register-by", "2"], tag="s2")
    call = o.get("verdict", {}).get("call")
    g0 = o.get("G0_crystal_register_control", {})
    record(2, "把定框整體位移兩個殘基", "VOID_register_readout_invalid", call,
           call == "VOID_register_readout_invalid",
           {"crystal_min_seen": g0.get("min_seen"),
            "per_copy": [{k: r.get(k) for k in ("copy", "aa_register_fraction",
                                                "n_scored")}
                         for r in g0.get("rows", [])],
            "resolution_scan": {k: v.get("min_seen")
                                for k, v in o.get("register_resolution_scan", {})
                                .items() if isinstance(v, dict)},
            "rc": rc})

    # --- 3. 連天然那格都反平行 → G1 該垮 ----------------------------
    m = fresh()
    root = newroot()
    build(root, all_cells(m, lambda t, b: "antiparallel"))
    patch_listers(m, root)
    rc, o = run(m, tag="s3")
    call = o.get("verdict", {}).get("call")
    record(3, "全部做成反平行（含天然那格）",
           "VOID_orientation_ruler_or_model_invalid", call,
           call == "VOID_orientation_ruler_or_model_invalid",
           {"G1": {k: v for k, v in o.get("G1_orientation_known_answer", {}).items()
                   if k in ("AF3", "Chai-1", "pass")}, "rc": rc})

    # --- 4. 樣本不足 → G5 該垮 --------------------------------------
    m = fresh()
    root = newroot()
    build(root, all_cells(m, lambda t, b: "parallel"), n_samples=10)
    patch_listers(m, root)
    rc, o = run(m, tag="s4")
    call = o.get("verdict", {}).get("call")
    record(4, "每格只給 10 個樣本", "VOID_insufficient_samples", call,
           call == "VOID_insufficient_samples",
           {"n_cells_short": len(o.get("G5_coverage", {}).get("cells_short", [])),
            "rc": rc})

    # --- 5. 判定函式拿到分數欄位 → G6 該垮 --------------------------
    m = fresh()
    root = newroot()
    build(root, all_cells(m, lambda t, b: "parallel"))
    patch_listers(m, root)
    rc, o = run(m, extra=["--inject-score-field"], tag="s5")
    call = o.get("verdict", {}).get("call")
    record(5, "對判定函式餵一個 iptm 欄位", "VOID_confidence_score_leaked", call,
           call == "VOID_confidence_score_leaked",
           {"offending": o.get("G6_no_confidence_fields", {})
                          .get("offending_fields"), "rc": rc})

    # --- 6. 天然平行、設計反平行 → 真判定且方向判對 -----------------
    m = fresh()
    root = newroot()
    truth = all_cells(m, lambda t, b: ("antiparallel" if b == "D_4ASN"
                                       else "parallel"))
    build(root, truth)
    patch_listers(m, root)
    rc, o = run(m, tag="s6")
    call = o.get("verdict", {}).get("call")
    got_or = o.get("verdict", {}).get("orientation_by_model", {})
    wrong = []
    for model, cells in got_or.items():
        for cell, c in cells.items():
            if c != truth[cell]:
                wrong.append({"model": model, "cell": cell,
                              "built": truth[cell], "called": c})
    g1 = o.get("G1_orientation_known_answer", {}).get("pass")
    ok6 = (call == "cofold_geometry_measured" and not wrong and bool(g1))
    record(6, "天然平行、D_4ASN 反平行、樣本足",
           "真判定且每格方向判定與合成事實相符",
           "%s（判錯 %d 格）" % (call, len(wrong)), ok6,
           {"wrong_cells": wrong[:6], "G1_pass": g1,
            "helix_power": o.get("helix_readout_power"),
            "G2": {k: v for k, v in
                   o.get("G2_negative_control_on_register", {}).items()
                   if k in ("AF3", "Chai-1", "pass")},
            "rc": rc})

    out = {"what": "步驟 342 每一道守門的可失敗性實測（合成結構，零 GPU）",
           "synthetic_structure_recipe": (
               "理想 α 螺旋：每殘基上升 %.1f Å、半徑 %.1f Å、轉 %.0f°；"
               "反平行＝第二條軸向反轉；非螺旋＝上升改 %.1f Å"
               % (RISE_HELIX, RADIUS, TURN_DEG, RISE_EXTENDED)),
           "scenarios": rows,
           "n_pass": sum(1 for r in rows if r["pass"]),
           "n_total": len(rows)}
    out["pass"] = bool(out["n_pass"] == out["n_total"])
    json.dump(out, open(f"{BASE}/results/342_gatetest.json", "w", encoding="utf-8"),
              indent=2, ensure_ascii=False)
    for d in tmproots:
        shutil.rmtree(d, ignore_errors=True)
    print("\n[342gate] %d/%d 通過 → %s"
          % (out["n_pass"], out["n_total"],
             "全部守門都可能失敗" if out["pass"] else "**有守門擋不下來**"),
          flush=True)
    print("[342gate] 輸出：results/342_gatetest.json", flush=True)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
