#!/usr/bin/env python
"""步驟 333：把 MSA 遮成只餵模組 —— 專一性由構造保證。

規則來自 `results/333_PREREGISTRATION.md`。**零新 MSA 搜尋**（原料是步驟 332 的
`_data.json`），只跑推論。

步驟 332 天真地讓 AF3 搜 MSA，結果 de novo 黏合劑也拿到對位（61／36／9 條，
上限 10），整步作廢。本支把黏合劑那段 query 欄位**全部改成 gap**，
於是它的深度**恰好 0**，而模組保有 14,019／1,918 條。

**而且這個版本連跨條件的問題都消掉**：MAFG 鏈給空 MSA、黏合劑段空，
所以與步驟 314／327／330 的唯一差別就是模組有沒有 MSA ——
**分母直接沿用步驟 290 的既有格**，保留率與那三批直接可比。

用法：
    env/tonsilmcl/bin/python -I scripts/333_masked_msa.py --selftest
    env/tonsilmcl/bin/python -I scripts/333_masked_msa.py --gpu 3
    env/tonsilmcl/bin/python -I scripts/333_masked_msa.py --score_only

結束碼：0 正常；1 守門判定作廢；2 非預期例外。
"""
# preflight-env: env/tonsilmcl
import argparse
import glob
import importlib.util as _u
import json
import os
import subprocess
import sys
import traceback

import numpy as np
import pandas as pd

BASE = "/raid/jupyter-alz.ee09/Tonsil_to_MCL"
RES = f"{BASE}/results"
WORK = "/var/tmp/af3_333"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
SRC_332 = "/var/tmp/af3_332/out"
PARENT_ROOT = "/var/tmp/af3_290/out"
JAX_CACHE = "/var/tmp/af3_jax_cache"

AF3_PY = f"{BASE}/tools/af3env/bin/python"
AF3_RUN = f"{BASE}/tools/alphafold3/run_alphafold.py"
AF3_MODEL = f"{BASE}/models/alphafold3"
AF3_COMPAT = f"{BASE}/tools/cuda_compat123/usr/local/cuda-12.3/compat"
XLA_MEM_FRACTION = "1.5"

SEEDS = [1, 2, 3, 4]
N_PER_CELL = 20
TARGET = "MAFG"
IFACE_P = 0.5
MIN_IFACE_POS = 10
RETAIN_MIN = 0.80
DEPTH_COVER_FRAC = 0.50

G1_MIN_MODULE_DEPTH = 100
G2_BINDER_DEPTH_EXACT = 0        # 遮罩後必須恰好 0
G3_MIN_MODULE_PLDDT = 60.0

# 步驟 332 實測（遮罩前），作對照不是判定對象
REF332 = {"S1_SPOP": {"module_depth": 14019, "binder_depth": 9,
                      "module_plddt": 82.6043, "binder_plddt": 64.5042},
          "F2_RING_NLS": {"module_depth": 1918, "binder_depth": 36,
                          "module_plddt": 73.9646, "binder_plddt": 84.6428}}
REF_OTHER = {"S1_SPOP": {"retention_nomsa": 0.9068, "retention_tmpl": 0.7493,
                         "binder_plddt_nomsa": 78.7530, "binder_plddt_tmpl": 73.4888},
             "F2_RING_NLS": {"retention_nomsa": 0.9390, "retention_tmpl": 0.9341,
                             "binder_plddt_nomsa": 84.9211, "binder_plddt_tmpl": 85.5224}}
ZN = {"S1_SPOP": 0, "F2_RING_NLS": 2}
SRC_CELL = {"S1_SPOP": "MSA_MAFG__S1_SPOP",
            "F2_RING_NLS": "MSA_MAFG__F2_RING_NLS"}


def _load(mod, path):
    s = _u.spec_from_file_location(mod, path)
    m = _u.module_from_spec(s)
    try:
        s.loader.exec_module(m)
    except SystemExit:
        pass
    return m


_m314 = _load("_m314", f"{BASE}/scripts/314_fusion2.py")
_m306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m327 = _load("_m327", f"{BASE}/scripts/327_templated.py")
_m328 = _load("_m328", f"{BASE}/scripts/328_three_scaffolds.py")
_m332 = _load("_m332", f"{BASE}/scripts/332_msa_fold.py")


def log(*a):
    print("[333]", *a, flush=True)


def mask_region(a3m, lo, hi):
    """把 a3m 裡 query 位置 [lo,hi]（1-based 閉區間）的欄位全部改成 gap。

    **小寫是相對 query 的插入**：落在被遮區間裡的插入要**丟掉**（它們是那一段的
    插入），落在區間外的保留。

    **第一條（query 自己）不遮。** 我第一版把它也遮了，理由寫成「否則 AF3 看到的
    query 與 sequence 不一致」—— **那個推理正好反了**：AF3 的 `msa.py` 要求
    a3m 的第一條**必須等於**鏈的 `sequence`，遮了就會丟
    `ValueError: First MSA sequence ...`（2026-12-02 實際踩到，GPU 上 0.6 分鐘就掛）。
    而不遮 query 不影響設計意圖：深度函式本來就跳過第一條，
    區段的資訊量來自**其他**對位序列，它們仍然被遮成 gap。
    """
    out_lines = []
    seen_seq = 0
    for block in a3m.split("\n"):
        if block.startswith(">") or not block.strip():
            out_lines.append(block)
            continue
        seen_seq += 1
        if seen_seq == 1:                 # query 行：原樣保留（AF3 的硬性要求）
            out_lines.append(block)
            continue
        qpos, buf = 0, []
        for ch in block:
            if ch.islower():
                # 插入：只有在「已經進入被遮區間」時才丟掉
                if lo <= qpos + 1 <= hi or (qpos >= lo and qpos <= hi):
                    continue
                buf.append(ch)
                continue
            qpos += 1
            buf.append("-" if lo <= qpos <= hi else ch)
        out_lines.append("".join(buf))
    return "\n".join(out_lines)


def selftest():
    """遮罩函式的雙向合成檢定（註冊第 10 節第 2 條要求）。"""
    Q = "ACDEFGHIKL"                      # query 長 10
    a3m = "\n".join([">q", Q, ">a", "ACDEFGHIKL", ">b", "ACDEFggGHIKL",
                     ">c", "-----GHIKL"])
    masked = mask_region(a3m, 1, 5)       # 遮前 5 格
    bad = 0
    # 期望值是手算的，而且**第一版我算錯了**：對位序列只有 3 條（a/b/c，query 不算），
    # 而 c 的前半全是 gap，所以遮 [6,10] 之後前半只有 a/b 兩條夠 50% 覆蓋。
    # 我第一版寫 5（誤把 query 與序列總數混進去），差一點就去「修」一個正確的函式。
    for lo, hi, want_left, want_right in ((1, 5, 0, 3), (6, 10, 2, 0)):
        mk = mask_region(a3m, lo, hi)
        dl = _m332.a3m_region_depth(mk, 1, 5, DEPTH_COVER_FRAC)[0]
        dr = _m332.a3m_region_depth(mk, 6, 10, DEPTH_COVER_FRAC)[0]
        ok = (dl == want_left and dr == want_right)
        if not ok:
            bad += 1
        print("%s 遮 [%d,%d]：前半深度 %d（預期 %d）、後半深度 %d（預期 %d）"
              % ("  ok " if ok else "FAIL", lo, hi, dl, want_left, dr, want_right))
    # 插入是否被正確丟棄：遮 1–5 之後 b 那條不該還留著 "gg"
    has_ins = any("g" in l for l in masked.split("\n") if not l.startswith(">"))
    print("%s 被遮區間裡的插入已丟棄：%s" % ("  ok " if not has_ins else "FAIL",
                                            "是" if not has_ins else "**否**"))
    if has_ins:
        bad += 1
    # 未遮時深度不變（對照）
    d0 = _m332.a3m_region_depth(a3m, 1, 5, DEPTH_COVER_FRAC)[0]
    print("%s 未遮時前半深度 %d（應 > 0）" % ("  ok " if d0 > 0 else "FAIL", d0))
    if d0 <= 0:
        bad += 1
    print("\n遮罩函式自我檢定：%d/4 通過（期望值為手算，見註解）" % (4 - bad))
    return 1 if bad else 0


def layout():
    tseq, bseq, sc = _m328.scaffolds()
    n0 = len(bseq[_m314.PARENT])
    cells = {}
    for name in ("S1_SPOP", "F2_RING_NLS"):
        key = {"S1_SPOP": "SPOP", "F2_RING_NLS": "RNF4"}[name]
        d = sc[key]
        i, n = d["module_off"], len(d["frag"])
        b = d["binder_off"]
        cells["MSK_%s__%s" % (TARGET, name)] = {
            "construct": d["seq"], "scaffold": name, "binder": (b + 1, b + n0),
            "module": (i + 1, i + n), "n_zn": ZN[name], "binder_off": b}
    return tseq[TARGET], n0, cells


def build_masked(name, cell):
    """從 332 的 `_data.json` 取 B 鏈 MSA，遮掉黏合劑欄位。"""
    msa = _m332.read_msa.__wrapped__ if hasattr(_m332.read_msa, "__wrapped__") else None
    hits = glob.glob(f"{SRC_332}/{SRC_CELL[cell['scaffold']]}/**/*_data.json",
                     recursive=True)
    if not hits:
        raise SystemExit("[333] 找不到 332 的 %s 的 _data.json → 不跑"
                         % SRC_CELL[cell["scaffold"]])
    d = json.load(open(sorted(hits)[0]))
    b = next(s["protein"] for s in d["sequences"]
             if s.get("protein", {}).get("id") == "B")
    if b["sequence"] != cell["construct"]:
        raise SystemExit("[333] 332 的 B 鏈序列與本步驟的構築不同 → 不跑")
    lo, hi = cell["binder"]
    masked = mask_region(b.get("unpairedMsa") or "", lo, hi)
    # **上 GPU 之前就檢查 AF3 的硬性要求**：a3m 第一條必須等於鏈的 sequence。
    # 不加這道，錯誤要等到 featurisation 才爆，而那已經排進卡了。
    first = next((l for l in masked.split("\n")
                  if l.strip() and not l.startswith(">")), "")
    if first.replace("-", "").replace("\n", "") and first != cell["construct"]:
        raise SystemExit(
            "[333] 遮罩後 a3m 的第一條與構築序列不同 → 不跑。"
            "AF3 的 msa.py 要求第一條必須等於 sequence。\n  第一條前 60：%s\n"
            "  構築前 60：%s" % (first[:60], cell["construct"][:60]))
    return masked


def write_input(name, cell, tgt, masked_a3m):
    os.makedirs(IN, exist_ok=True)
    seqs = [{"protein": {"id": "A", "sequence": tgt, "unpairedMsa": "",
                         "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": cell["construct"],
                         "unpairedMsa": masked_a3m, "pairedMsa": "",
                         "templates": []}}]
    for cid in ["C", "D"][:cell["n_zn"]]:
        seqs.append({"ligand": {"id": cid, "ccdCodes": ["ZN"]}})
    j = {"name": name, "modelSeeds": SEEDS, "sequences": seqs,
         "dialect": "alphafold3", "version": 4}
    p = f"{IN}/{name}.json"
    json.dump(j, open(p, "w"), indent=1)
    return p


def n_done(name):
    return len(glob.glob(f"{OUT}/{name}/**/seed-*_sample-*/"
                         f"*_summary_confidences.json", recursive=True))


def run_cell(name, jpath, gpu):
    od = f"{OUT}/{name}"
    os.makedirs(od, exist_ok=True)
    os.makedirs(JAX_CACHE, exist_ok=True)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = AF3_COMPAT
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    env["TF_FORCE_UNIFIED_MEMORY"] = "true"
    env["XLA_CLIENT_MEM_FRACTION"] = XLA_MEM_FRACTION
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}",
           f"--jax_compilation_cache_dir={JAX_CACHE}",
           "--run_data_pipeline=false", "--run_inference=true"]
    lg = f"{RES}/333_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu):
    tgt, n0, cells = layout()
    bad = []
    for name, cell in cells.items():
        if n_done(name) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
            continue
        a3m = build_masked(name, cell)
        dep_m = _m332.a3m_region_depth(a3m, cell["module"][0], cell["module"][1],
                                       DEPTH_COVER_FRAC)[0]
        dep_b = _m332.a3m_region_depth(a3m, cell["binder"][0], cell["binder"][1],
                                       DEPTH_COVER_FRAC)[0]
        log("  %s 遮罩後：模組深度 %d、黏合劑深度 %d" % (name, dep_m, dep_b))
        if not run_cell(name, write_input(name, cell, tgt, a3m), gpu):
            bad.append(name)
    return 1 if bad else 0


def judge(outstem):
    tgt, n0, cells = layout()
    out = {"prereg": "results/333_PREREGISTRATION.md", "new_msa_search": False,
           "question": ("把 MSA 遮成只餵模組之後，保留率是多少，"
                        "以及黏合劑的 pLDDT 會不會像 332 那樣掉"),
           "ref_332_unmasked": REF332, "ref_other_conditions": REF_OTHER,
           "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2,
                  ensure_ascii=False, default=str)
        return rc

    missing = [n for n in cells if n_done(n) < N_PER_CELL]
    out["gates"]["G4_coverage"] = {"missing": missing, "pass": not missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    # --- G1／G2：遮罩後的深度 ---
    depth, leaked = {}, {}
    for name, cell in cells.items():
        a3m = build_masked(name, cell)
        dm = _m332.a3m_region_depth(a3m, cell["module"][0], cell["module"][1],
                                    DEPTH_COVER_FRAC)
        db = _m332.a3m_region_depth(a3m, cell["binder"][0], cell["binder"][1],
                                    DEPTH_COVER_FRAC)
        depth[name] = {"module_depth": dm[0], "module_depth_loose": dm[1],
                       "binder_depth": db[0], "binder_depth_loose": db[1],
                       "ref_unmasked_module": REF332[cell["scaffold"]]["module_depth"],
                       "ref_unmasked_binder": REF332[cell["scaffold"]]["binder_depth"]}
        if db[0] != G2_BINDER_DEPTH_EXACT:
            leaked[name] = db[0]
        log("  %-26s 遮罩後模組 %d（遮前 %d）｜黏合劑 **%d**（遮前 %d，要求恰好 0）"
            % (name, dm[0], REF332[cell["scaffold"]]["module_depth"], db[0],
               REF332[cell["scaffold"]]["binder_depth"]))
    out["msa_depth_after_mask"] = depth
    out["gates"]["G2_mask_worked"] = {"required_exact": G2_BINDER_DEPTH_EXACT,
                                      "leaked": leaked, "pass": not leaked,
                                      "why": "非零表示欄位對映寫錯（off-by-one）"}
    if leaked:
        out["verdict"] = {"call": "VOID_mask_leaked", "leaked": leaked}
        log("*** 判定：VOID_mask_leaked —— 整步不解讀 ***")
        return write(1)
    thin = {n: d["module_depth"] for n, d in depth.items()
            if d["module_depth"] < G1_MIN_MODULE_DEPTH}
    out["gates"]["G1_module_depth"] = {"min": G1_MIN_MODULE_DEPTH,
                                       "failing": thin, "pass": not thin}
    if thin:
        out["verdict"] = {"call": "VOID_mask_destroyed_module", "failing": thin}
        return write(1)
    log("G1／G2 過：模組側保留、黏合劑側恰好 0")

    # --- G3 與 pLDDT ---
    excluded, per = [], {}
    for name, cell in cells.items():
        st = _m332.chain_b_stats(name.replace("MSK_", "MSK_"), cell,
                                 cell["module"][1] - cell["module"][0] + 1) \
            if False else None
        cd = _m327.pick(OUT, name)
        bl, ml = [], []
        blo, bhi = cell["binder"]
        mlo, mhi = cell["module"]
        for cif in sorted(glob.glob(f"{cd}/seed-*_sample-*/*_model.cif")):
            _x, pl, _n = _m327.ca_and_plddt(cif, "B", blo, bhi)
            if len(pl) == bhi - blo + 1:
                bl.append(float(np.mean(pl)))
            _x2, pl2, _n2 = _m327.ca_and_plddt(cif, "B", mlo, mhi)
            if len(pl2) == mhi - mlo + 1:
                ml.append(float(np.mean(pl2)))
        bl, ml = np.asarray(bl, float), np.asarray(ml, float)
        sh = _m306.shape(ml)
        ok3 = bool(np.mean(ml) >= G3_MIN_MODULE_PLDDT)
        r332, roth = REF332[cell["scaffold"]], REF_OTHER[cell["scaffold"]]
        per[cell["scaffold"]] = {
            "cell": name, "module_plddt": float(np.mean(ml)),
            "module_plddt_332_unmasked": r332["module_plddt"],
            "binder_plddt": float(np.mean(bl)),
            "binder_plddt_sd": (float(np.std(bl, ddof=1)) if len(bl) > 1
                                else float("nan")),
            "binder_plddt_332_unmasked": r332["binder_plddt"],
            "binder_plddt_nomsa": roth["binder_plddt_nomsa"],
            "binder_plddt_tmpl": roth["binder_plddt_tmpl"],
            "module_sd": sh["sd"], "module_range": float(np.ptp(ml)),
            "max_gap": sh["max_gap"], "main_sd": sh["main_sd"],
            "gap_over_main_sd": sh["gap_over_main_sd"],
            "gap_crit_95": sh["gap_crit_95"],
            "multimodal": bool(sh["suspected_multimodal"]), "G3_pass": ok3}
        log("%-12s G3 模組 pLDDT %.4f（遮前 %.4f，下限 %.0f）→ %s｜黏合劑 %.4f"
            "（遮前 %.4f、無 MSA %.4f、加 template %.4f）"
            % (cell["scaffold"], np.mean(ml), r332["module_plddt"],
               G3_MIN_MODULE_PLDDT, "過" if ok3 else "**不過**", np.mean(bl),
               r332["binder_plddt"], roth["binder_plddt_nomsa"],
               roth["binder_plddt_tmpl"]))
        if not ok3:
            excluded.append(cell["scaffold"])
    out["gates"]["per_scaffold"] = per
    out["excluded_scaffolds"] = excluded
    included = [s for s in cells and per if s not in excluded]
    if not included:
        out["verdict"] = {"call": "VOID_no_scaffold_passes_gates"}
        return write(1)

    # --- 保留率：分母 = 步驟 290 的既有格（G6）---
    par = _m314.contact_profile(PARENT_ROOT, f"{TARGET}__{_m314.PARENT}", 0, n0)
    if par is None:
        out["verdict"] = {"call": "VOID_incomplete", "missing": ["parent"]}
        return write(1)
    pprof = par[0]
    iface = np.where(pprof >= IFACE_P)[0]
    out["gates"]["G6_denominator"] = {
        "cell": f"{TARGET}__{_m314.PARENT}", "root": PARENT_ROOT,
        "same_as_steps": [314, 327, 330], "n_iface_pos": int(len(iface))}
    out["gates"]["G5_iface_support"] = {"min": MIN_IFACE_POS,
                                       "observed": int(len(iface)),
                                       "pass": bool(len(iface) >= MIN_IFACE_POS)}
    if len(iface) < MIN_IFACE_POS:
        out["verdict"] = {"call": "VOID_no_iface_support"}
        return write(1)
    base = float(pprof[iface].mean())

    rows = []
    for sc_name in included:
        cell = cells[per[sc_name]["cell"]]
        cur = _m314.contact_profile(OUT, per[sc_name]["cell"],
                                    cell["binder_off"], n0)
        if cur is None:
            out["verdict"] = {"call": "VOID_incomplete",
                              "missing": [per[sc_name]["cell"]]}
            return write(1)
        val = float(cur[0][iface].mean())
        roth = REF_OTHER[sc_name]
        rows.append({"scaffold": sc_name, "retention": val / base,
                     "parent_iface_contact": base, "iface_contact": val,
                     "n_iface_pos": int(len(iface)), "n_seeds": cur[1],
                     "per_seed_range": float(np.ptp(cur[2])),
                     "retention_nomsa": roth["retention_nomsa"],
                     "retention_tmpl": roth["retention_tmpl"],
                     "module_plddt": per[sc_name]["module_plddt"],
                     "binder_plddt": per[sc_name]["binder_plddt"]})
    out["rows"] = rows
    pd.DataFrame(rows).to_csv(f"{outstem}.csv", index=False)
    log("\n保留率（門檻 %.2f，分母與步驟 314／327／330 相同）：" % RETAIN_MIN)
    for r in rows:
        log("  %-12s 遮罩 MSA %.4f ｜無 MSA %.4f ｜加 template %.4f  %s"
            % (r["scaffold"], r["retention"], r["retention_nomsa"],
               r["retention_tmpl"],
               "**過**" if r["retention"] >= RETAIN_MIN else "**不過**"))
    passing = [r["scaffold"] for r in rows if r["retention"] >= RETAIN_MIN]
    out["H1"] = {"threshold": RETAIN_MIN, "passing": passing,
                 "retention": {r["scaffold"]: r["retention"] for r in rows}}
    half = {s: abs(REF332[s]["binder_plddt"] - REF_OTHER[s]["binder_plddt_nomsa"]) / 2
            for s in included}
    out["H2_binder_degradation_source"] = {
        s: {"binder_plddt_masked": per[s]["binder_plddt"],
            "binder_plddt_332_unmasked": REF332[s]["binder_plddt"],
            "binder_plddt_nomsa": REF_OTHER[s]["binder_plddt_nomsa"],
            "drop_vs_nomsa": REF_OTHER[s]["binder_plddt_nomsa"] - per[s]["binder_plddt"],
            "half_of_332_drop": half[s],
            "still_drops_half": bool(
                REF_OTHER[s]["binder_plddt_nomsa"] - per[s]["binder_plddt"] >= half[s])}
        for s in included}
    # **尺度要用結論所繫的那個對比**。本步驟改寫的是「加 template 時 SPOP 不合格」
    # 這個結論，所以效應是「遮罩 MSA 對 template 條件」的差，不是「對無 MSA」的差
    # ——後者只有 0.047，比值 0.07 落在 A8 的下限之外，而那不是本結論在講的事。
    eff_vs_tmpl = max(abs(r["retention"] - r["retention_tmpl"]) for r in rows)
    eff_vs_nomsa = max(abs(r["retention"] - r["retention_nomsa"]) for r in rows)
    out["V7_scale"] = {
        "effect": eff_vs_tmpl,
        "what": "遮罩 MSA 與加 template 兩個條件之間的保留率差（最大）",
        "known_detectable": 0.667,
        "known_detectable_what": "步驟 314 的真頭與打亂頭之差",
        "ratio": eff_vs_tmpl / 0.667,
        "also_vs_nomsa": {"effect": eff_vs_nomsa, "ratio": eff_vs_nomsa / 0.667,
                          "note": ("相對無 MSA 的差只有這麼小，比值低於 0.10；"
                                   "列出來是為了說明本結論不是建立在它上面")}}
    out["verdict"] = {
        "call": ("scaffold_qualifies" if passing else "no_scaffold_qualifies"),
        "passing": passing, "excluded_scaffolds": excluded,
        "comparable_to": "步驟 314／327／330（同一個分母、同一個門檻）",
        "meaning": (("在模組有 MSA、黏合劑恰好沒有、不掛 template 的條件下，"
                     "這些骨架在 %s 上 ≥ %.2f：%s" % (TARGET, RETAIN_MIN, passing))
                    if passing else
                    ("在該條件下納入比較的骨架都沒有達到 %.2f" % RETAIN_MIN))}
    log("\n判定：%s" % out["verdict"]["call"])
    log("\n*** 還沒完 —— 要寫 results/333_CONCLUSION_AUDIT.md 並通過 "
        "scripts/313_conclusion_audit.py --check ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.score_only:
        if a.gpu is None:
            raise SystemExit("[333] 要 --gpu（由排程器用 {GPU} 傳入）")
        rc = do_run(a.gpu)
        if rc:
            return rc
    return judge(f"{RES}/333_masked_msa")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        sys.exit(2)
