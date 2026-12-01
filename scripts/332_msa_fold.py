#!/usr/bin/env python
"""步驟 332：用 MSA 把模組摺起來 —— 鏈上不掛 template 的乾淨版本。

規則來自 `results/332_PREREGISTRATION.md`（含修訂一：MSA 深度的定義）。

步驟 329 證明「這條鏈上有 template」本身就讓黏合劑被預測得差
（模組還攤開時，保留率已經掉了全降幅的 78%）。本支改用 MSA：
模型靠演化資訊摺模組，**鏈上不掛任何 template**。

**AF3 的分支語意已逐字查過**（`data/pipeline.py` 的 `process_protein_chain`）：
省略 `unpairedMsa`／`pairedMsa`（→ None → 搜尋）＋ 明確給 `"templates": []`
（→ `has_templates` 為真 → `run_template_search=False`）。
註解原文：`# MSA None - search. Templates either [] - don't search, or None - search.`
**所以絕對不能省略 `templates`** —— 省略會讓 AF3 自己去搜 template 塞回來，
那就毀掉本步驟的全部意義。

分母必須同條件重跑：既有母體參照（步驟 290）是 `msa: empty`，
拿 MSA 的分子除無 MSA 的分母會混進「MAFG 自己有了 MSA」這個效應。

用法：
    env/tonsilmcl/bin/python -I scripts/332_msa_fold.py --verify_only
    env/tonsilmcl/bin/python -I scripts/332_msa_fold.py --gpu 3
    env/tonsilmcl/bin/python -I scripts/332_msa_fold.py --score_only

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
WORK = "/var/tmp/af3_332"
IN, OUT = f"{WORK}/in", f"{WORK}/out"
JAX_CACHE = "/var/tmp/af3_jax_cache"
DB_DIR = "/mnt/af3_databases"
HMMER_BIN = f"{BASE}/env/hmmer/bin"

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
# AF3 把四個資料庫的搜尋**平行**跑，每個都吃 `--jackhmmer_n_cpu` 條執行緒，
# 所以尖峰是 4 × 這個值。帳號上限是 32 核（cgroup CPUQuota=3200%），
# 2026-12-02 第一次排程時我寫 16 → 尖峰 64，既超過上限又向排程器宣告不實。
# 6 × 4 = 24，留 8 核給別的專案；而且這一段的瓶頸是 NFS I/O
# （實測 284 MB/s，約 305 GB 要讀），不是 CPU，所以降執行緒代價很小。
MSA_THREADS = 6
MSA_PARALLEL_DBS = 4              # uniprot／uniref90／bfd／mgnify 同時跑
DECLARED_THREADS = MSA_THREADS * MSA_PARALLEL_DBS

# --- 守門（事先寫死，見註冊第 5 節）---
G1_MIN_MODULE_DEPTH = 100     # 模組區段的 MSA 深度下限
G2_MAX_BINDER_DEPTH = 10      # 黏合劑區段的 MSA 深度上限（專一性）
G3_MIN_MODULE_PLDDT = 60.0    # 模組真的摺起來（只看最終狀態，不要求提升量）
DEPTH_COVER_FRAC = 0.50       # 修訂一：一條序列要覆蓋區段的 50% 才計入深度

# 既有參照（無 MSA／加 template），只作對照，不是被判定的量
REF = {
    "S1_SPOP": {"module_plddt_nomsa": 38.4442, "module_plddt_tmpl": 79.2176,
                "binder_plddt_nomsa": 78.7530, "binder_plddt_tmpl": 73.4888,
                "retention_nomsa": 0.9068, "retention_tmpl": 0.7493,
                "afdb_module": 90.0},
    "F2_RING_NLS": {"module_plddt_nomsa": 63.7202, "module_plddt_tmpl": 77.2563,
                    "binder_plddt_nomsa": 84.9211, "binder_plddt_tmpl": 85.5224,
                    "retention_nomsa": 0.9390, "retention_tmpl": 0.9341,
                    "afdb_module": 91.6},
}
ZN_PER_SCAFFOLD = {"S1_SPOP": 0, "F2_RING_NLS": 2}


def _load(mod, path):
    s = _u.spec_from_file_location(mod, path)
    m = _u.module_from_spec(s)
    try:
        s.loader.exec_module(m)
    except SystemExit:
        pass
    return m


_m314 = _load("_m314", f"{BASE}/scripts/314_fusion2.py")
_m297 = _load("_m297", f"{BASE}/scripts/297_fusion.py")
_m306 = _load("_m306", f"{BASE}/scripts/306_gate_validator.py")
_m327 = _load("_m327", f"{BASE}/scripts/327_templated.py")
_m328 = _load("_m328", f"{BASE}/scripts/328_three_scaffolds.py")


def log(*a):
    print("[332]", *a, flush=True)


def layout():
    """三格的序列，以及每個構築裡黏合劑段與模組段的 1-based 閉區間。"""
    tseq, bseq, sc = _m328.scaffolds()
    n0 = len(bseq[_m314.PARENT])
    out = {"target": tseq[TARGET], "parent": bseq[_m314.PARENT], "n0": n0,
           "cells": {}}
    out["cells"]["MSA_%s__%s" % (TARGET, _m314.PARENT)] = {
        "construct": bseq[_m314.PARENT], "scaffold": None,
        "binder": (1, n0), "module": None, "n_zn": 0, "binder_off": 0}
    for name, key in (("S1_SPOP", "SPOP"), ("F2_RING_NLS", "RNF4")):
        d = sc[key]
        i, n = d["module_off"], len(d["frag"])
        b = d["binder_off"]
        out["cells"]["MSA_%s__%s" % (TARGET, name)] = {
            "construct": d["seq"], "scaffold": name,
            "binder": (b + 1, b + n0), "module": (i + 1, i + n),
            "n_zn": ZN_PER_SCAFFOLD[name], "binder_off": b}
    return out


def write_input(name, cell, target_seq):
    """**省略 MSA 欄位（→ 搜尋）、明確給 templates: []（→ 不搜 template）。**"""
    os.makedirs(IN, exist_ok=True)
    seqs = [{"protein": {"id": "A", "sequence": target_seq, "templates": []}},
            {"protein": {"id": "B", "sequence": cell["construct"],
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
    env["PATH"] = HMMER_BIN + ":" + env.get("PATH", "")
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu)       # 卡號由排程器傳入
    env["TF_FORCE_UNIFIED_MEMORY"] = "true"
    env["XLA_CLIENT_MEM_FRACTION"] = XLA_MEM_FRACTION
    cmd = [AF3_PY, AF3_RUN, f"--json_path={jpath}", f"--output_dir={od}",
           f"--model_dir={AF3_MODEL}", f"--db_dir={DB_DIR}",
           f"--jax_compilation_cache_dir={JAX_CACHE}",
           # 二進位路徑明講，不靠 PATH（AF3 的預設是 shutil.which）
           f"--jackhmmer_binary_path={HMMER_BIN}/jackhmmer",
           f"--nhmmer_binary_path={HMMER_BIN}/nhmmer",
           f"--hmmalign_binary_path={HMMER_BIN}/hmmalign",
           f"--hmmsearch_binary_path={HMMER_BIN}/hmmsearch",
           f"--hmmbuild_binary_path={HMMER_BIN}/hmmbuild",
           f"--jackhmmer_n_cpu={MSA_THREADS}",
           f"--nhmmer_n_cpu={MSA_THREADS}",
           "--run_data_pipeline=true", "--run_inference=true"]
    lg = f"{RES}/332_run_{name}.log"
    with open(lg, "w") as fh:
        rc = subprocess.call(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    got = n_done(name)
    if rc != 0 or got < N_PER_CELL:
        log("  %s 失敗 rc=%d，樣本 %d/%d，見 %s" % (name, rc, got, N_PER_CELL, lg))
        return False
    log("  %s 完成（%d 樣本）" % (name, got))
    return True


def do_run(gpu):
    L = layout()
    bad = []
    for name, cell in L["cells"].items():
        if n_done(name) >= N_PER_CELL:
            log("  %s 已有 %d 樣本，跳過" % (name, n_done(name)))
            continue
        if not run_cell(name, write_input(name, cell, L["target"]), gpu):
            bad.append(name)
    if bad:
        log("失敗的格：%s" % bad)
        return 1
    return 0


# ---------------------------------------------------------------- MSA 深度

def a3m_region_depth(a3m, lo, hi, frac):
    """區段 [lo,hi]（1-based 閉區間）上的 MSA 深度。

    修訂一的定義：一條對位序列在該區段的 query 欄位上有 ≥ frac 的非 gap
    對位殘基才計入。**a3m 的小寫是相對 query 的插入，不佔 query 欄位。**
    回傳 (嚴格深度, 最寬鬆深度=至少一個殘基對上, 總行數)。
    """
    need = max(1, int(round((hi - lo + 1) * frac)))
    strict = loose = total = 0
    lines = a3m.split("\n")
    i = 0
    first = True
    while i < len(lines):
        if not lines[i].startswith(">"):
            i += 1
            continue
        seq = []
        i += 1
        while i < len(lines) and not lines[i].startswith(">"):
            seq.append(lines[i])
            i += 1
        s = "".join(seq)
        if first:                      # 第一條是 query 自己，不算深度
            first = False
            continue
        total += 1
        qpos, cov = 0, 0
        for ch in s:
            if ch.islower():           # 插入，不佔 query 欄位
                continue
            qpos += 1
            if qpos > hi:
                break
            if qpos >= lo and ch != "-":
                cov += 1
        if cov >= 1:
            loose += 1
        if cov >= need:
            strict += 1
    return strict, loose, total


def read_msa(name):
    """AF3 跑完 data pipeline 會寫 `<name>_data.json`，裡面有算好的 a3m。"""
    hits = glob.glob(f"{OUT}/{name}/**/*_data.json", recursive=True)
    if not hits:
        return None
    d = json.load(open(sorted(hits)[0]))
    out = {}
    for s in d.get("sequences", []):
        p = s.get("protein")
        if p:
            out[p["id"]] = {"unpaired": p.get("unpairedMsa") or "",
                            "paired": p.get("pairedMsa") or ""}
    return out


def chain_b_stats(name, cell, n_mod):
    """B 鏈的逐樣本 pLDDT（黏合劑段與模組段）。"""
    cd = _m327.pick(OUT, name)
    if cd is None:
        return None
    bl, ml = [], []
    blo, bhi = cell["binder"]
    for cif in sorted(glob.glob(f"{cd}/seed-*_sample-*/*_model.cif")):
        _x, pl, _n = _m327.ca_and_plddt(cif, "B", blo, bhi)
        if len(pl) == (bhi - blo + 1):
            bl.append(float(np.mean(pl)))
        if cell["module"]:
            mlo, mhi = cell["module"]
            _x2, pl2, _n2 = _m327.ca_and_plddt(cif, "B", mlo, mhi)
            if len(pl2) == (mhi - mlo + 1):
                ml.append(float(np.mean(pl2)))
    return (np.asarray(bl, float), np.asarray(ml, float))


def verify():
    L = layout()
    log("target %s %d 殘基；母體黏合劑 %d 殘基" % (TARGET, len(L["target"]), L["n0"]))
    for name, c in L["cells"].items():
        log("  %-26s 構築 %3d aa｜黏合劑 %s｜模組 %s｜鋅 %d"
            % (name, len(c["construct"]), c["binder"], c["module"], c["n_zn"]))
    for b in ("jackhmmer", "nhmmer", "hmmalign", "hmmsearch", "hmmbuild"):
        if not os.access(f"{HMMER_BIN}/{b}", os.X_OK):
            raise SystemExit("[332] 缺 %s/%s → 不跑" % (HMMER_BIN, b))
    for f in ("uniref90_2022_05.fa", "mgy_clusters_2022_05.fa",
              "uniprot_all_2021_04.fa"):
        if not os.path.exists(f"{DB_DIR}/{f}"):
            raise SystemExit("[332] 缺資料庫 %s/%s → 不跑" % (DB_DIR, f))
    if not os.path.isdir(f"{DB_DIR}/mmcif_files"):
        raise SystemExit("[332] 缺 %s/mmcif_files → 不跑" % DB_DIR)
    log("G0 過：HMMER 五個二進位檔、三個序列庫、mmcif 目錄都在")
    return L


def judge(outstem):
    L = verify()
    out = {"prereg": "results/332_PREREGISTRATION.md",
           "question": ("用 MSA（鏈上不掛 template）把模組摺起來之後，"
                        "SPOP 與 RNF4 在主標的上的保留率是多少"),
           "design": ("省略 unpairedMsa／pairedMsa 讓 AF3 搜尋，"
                      "明確給 templates: [] 讓它**不**搜 template；"
                      "分母同條件重跑"),
           "depth_definition": ("一條對位序列在該區段 query 欄位上有 ≥ %.0f%% "
                                "非 gap 殘基才計入（註冊修訂一）"
                                % (100 * DEPTH_COVER_FRAC)),
           "ref_other_conditions": REF, "gates": {}, "rows": []}

    def write(rc):
        json.dump(out, open(f"{outstem}.json", "w"), indent=2,
                  ensure_ascii=False, default=str)
        return rc

    missing = [n for n in L["cells"] if n_done(n) < N_PER_CELL]
    out["gates"]["G4_coverage"] = {"missing": missing, "pass": not missing}
    if missing:
        out["verdict"] = {"call": "VOID_incomplete", "missing": missing}
        log("*** VOID_incomplete：%s ***" % "、".join(missing))
        return write(1)

    # --- G1／G2：MSA 深度（逐格、逐區段）---
    depth = {}
    for name, c in L["cells"].items():
        msa = read_msa(name)
        if msa is None or "B" not in msa:
            out["verdict"] = {"call": "VOID_no_msa_written", "cell": name}
            log("*** VOID_no_msa_written：%s 找不到 _data.json 的 B 鏈 MSA ***" % name)
            return write(1)
        a3m = msa["B"]["unpaired"]
        rec = {"a3m_lines_unpaired": a3m.count(">"),
               "a3m_lines_paired": msa["B"]["paired"].count(">")}
        bs, bl, _t = a3m_region_depth(a3m, c["binder"][0], c["binder"][1],
                                      DEPTH_COVER_FRAC)
        rec["binder_depth"] = bs
        rec["binder_depth_loose"] = bl
        if c["module"]:
            ms, ml, tot = a3m_region_depth(a3m, c["module"][0], c["module"][1],
                                           DEPTH_COVER_FRAC)
            rec["module_depth"] = ms
            rec["module_depth_loose"] = ml
            rec["total_aligned"] = tot
        depth[name] = rec
        log("  %-26s MSA：模組深度 %s（寬鬆 %s）｜黏合劑深度 %s（寬鬆 %s）｜a3m %s 行"
            % (name, rec.get("module_depth", "n/a"),
               rec.get("module_depth_loose", "n/a"), rec["binder_depth"],
               rec["binder_depth_loose"], rec["a3m_lines_unpaired"]))
    out["msa_depth"] = depth

    # G2 先判：它不過就整步作廢（專一性是本設計的前提）
    deep_binder = {n: d["binder_depth"] for n, d in depth.items()
                   if d["binder_depth"] > G2_MAX_BINDER_DEPTH}
    out["gates"]["G2_msa_module_specific"] = {
        "max_binder_depth": G2_MAX_BINDER_DEPTH,
        "observed": {n: d["binder_depth"] for n, d in depth.items()},
        "failing": deep_binder, "pass": not deep_binder,
        "why": ("黏合劑是 de novo 序列，不該有同源物；若它也拿到深 MSA，"
                "MSA 就不是模組專一的操弄，本步驟與 template 犯同一個毛病")}
    if deep_binder:
        out["verdict"] = {"call": "VOID_msa_not_module_specific",
                          "failing": deep_binder}
        log("*** 判定：VOID_msa_not_module_specific —— 整步不解讀 ***")
        return write(1)
    log("G2 過：黏合劑區段的 MSA 都淺（上限 %d）" % G2_MAX_BINDER_DEPTH)

    excluded, per = [], {}
    for name, c in L["cells"].items():
        if c["scaffold"] is None:
            continue
        st = chain_b_stats(name, c, c["module"][1] - c["module"][0] + 1)
        if st is None or not len(st[1]):
            excluded.append(c["scaffold"])
            continue
        bpl, mpl = st
        sh = _m306.shape(mpl)
        ok1 = bool(depth[name].get("module_depth", 0) >= G1_MIN_MODULE_DEPTH)
        ok3 = bool(np.mean(mpl) >= G3_MIN_MODULE_PLDDT)
        r = REF[c["scaffold"]]
        per[c["scaffold"]] = {
            "cell": name,
            "module_depth": depth[name].get("module_depth"),
            "module_plddt": float(np.mean(mpl)),
            "module_plddt_sd": sh["sd"], "module_plddt_range": float(np.ptp(mpl)),
            "max_gap": sh["max_gap"], "main_sd": sh["main_sd"],
            "gap_over_main_sd": sh["gap_over_main_sd"],
            "gap_crit_95": sh["gap_crit_95"],
            "multimodal": bool(sh["suspected_multimodal"]),
            "binder_plddt": float(np.mean(bpl)),
            "binder_plddt_sd": (float(np.std(bpl, ddof=1)) if len(bpl) > 1
                                else float("nan")),
            "afdb_module": r["afdb_module"],
            "gap_to_afdb": r["afdb_module"] - float(np.mean(mpl)),
            "G1_pass": ok1, "G3_pass": ok3}
        log("%-12s G1 模組 MSA 深度 %s（下限 %d）→ %s｜G3 模組 pLDDT %.4f"
            "（下限 %.0f，AFDB %.1f，缺口 %.4f）→ %s｜黏合劑 pLDDT %.4f"
            % (c["scaffold"], depth[name].get("module_depth"),
               G1_MIN_MODULE_DEPTH, "過" if ok1 else "**不過**",
               float(np.mean(mpl)), G3_MIN_MODULE_PLDDT, r["afdb_module"],
               r["afdb_module"] - float(np.mean(mpl)), "過" if ok3 else "**不過**",
               float(np.mean(bpl))))
        if not (ok1 and ok3):
            excluded.append(c["scaffold"])
            log("             → **排除在比較之外**")
    out["gates"]["per_scaffold"] = per
    out["excluded_scaffolds"] = excluded
    included = [s for s in ("S1_SPOP", "F2_RING_NLS") if s not in excluded
                and s in per]
    if not included:
        out["verdict"] = {"call": "VOID_no_scaffold_passes_gates",
                          "meaning": "沒有骨架通過 G1／G3，H1 無從判定"}
        log("*** 判定：VOID_no_scaffold_passes_gates ***")
        return write(1)

    # --- 保留率：分母來自本批的 MSA 母體格（G6）---
    pname = "MSA_%s__%s" % (TARGET, _m314.PARENT)
    n0 = L["n0"]
    par = _m314.contact_profile(OUT, pname, 0, n0)
    if par is None:
        out["verdict"] = {"call": "VOID_incomplete", "missing": [pname]}
        return write(1)
    pprof, n_seeds_par = par[0], par[1]
    iface = np.where(pprof >= IFACE_P)[0]
    out["gates"]["G6_denominator_condition"] = {
        "denominator_cell": pname, "same_msa_condition": True,
        "n_iface_pos": int(len(iface)), "n_seeds": n_seeds_par,
        "why": "分母必須與分子同在 MSA 條件下，不得取自步驟 290 的 msa:empty 批"}
    out["gates"]["G5_iface_support"] = {
        "min_positions": MIN_IFACE_POS, "observed": int(len(iface)),
        "pass": bool(len(iface) >= MIN_IFACE_POS)}
    if len(iface) < MIN_IFACE_POS:
        out["verdict"] = {"call": "VOID_no_iface_support"}
        log("*** 判定：VOID_no_iface_support ***")
        return write(1)
    base = float(pprof[iface].mean())

    rows = []
    for sc_name in included:
        c = L["cells"][per[sc_name]["cell"]]
        cur = _m314.contact_profile(OUT, per[sc_name]["cell"],
                                   c["binder_off"], n0)
        if cur is None:
            out["verdict"] = {"call": "VOID_incomplete",
                              "missing": [per[sc_name]["cell"]]}
            return write(1)
        val = float(cur[0][iface].mean())
        r = REF[sc_name]
        rows.append({"scaffold": sc_name, "target": TARGET,
                     "retention": val / base if base else float("nan"),
                     "parent_iface_contact": base, "iface_contact": val,
                     "n_iface_pos": int(len(iface)), "n_seeds": cur[1],
                     "per_seed_range": float(np.ptp(cur[2])),
                     "per_seed_sd": (float(np.std(cur[2], ddof=1))
                                     if len(cur[2]) > 1 else float("nan")),
                     "ref_retention_nomsa": r["retention_nomsa"],
                     "ref_retention_tmpl": r["retention_tmpl"],
                     "module_plddt": per[sc_name]["module_plddt"],
                     "binder_plddt": per[sc_name]["binder_plddt"]})
    out["rows"] = rows
    pd.DataFrame(rows).to_csv(f"{outstem}.csv", index=False)

    log("\n保留率（門檻 %.2f，分母 = %s）：" % (RETAIN_MIN, pname))
    for r in rows:
        log("  %-12s MSA %.4f ｜無 MSA %.4f ｜加 template %.4f  %s"
            % (r["scaffold"], r["retention"], r["ref_retention_nomsa"],
               r["ref_retention_tmpl"],
               "**過**" if r["retention"] >= RETAIN_MIN else "**不過**"))
    passing = [r["scaffold"] for r in rows if r["retention"] >= RETAIN_MIN]
    out["H1"] = {"threshold": RETAIN_MIN, "passing": passing,
                 "retention": {r["scaffold"]: r["retention"] for r in rows}}
    out["H2_binder_not_degraded"] = {
        s: {"binder_plddt_msa": per[s]["binder_plddt"],
            "binder_plddt_nomsa": REF[s]["binder_plddt_nomsa"],
            "binder_plddt_tmpl": REF[s]["binder_plddt_tmpl"],
            "change_vs_nomsa": per[s]["binder_plddt"] - REF[s]["binder_plddt_nomsa"],
            "change_vs_nomsa_under_template":
                REF[s]["binder_plddt_tmpl"] - REF[s]["binder_plddt_nomsa"]}
        for s in included}
    out["H3_vs_afdb"] = {s: {"module_plddt": per[s]["module_plddt"],
                             "afdb": per[s]["afdb_module"],
                             "gap": per[s]["gap_to_afdb"]} for s in included}
    eff = max(abs(r["retention"] - r["ref_retention_nomsa"]) for r in rows)
    out["V7_scale"] = {"effect": eff, "what": "MSA 相對無 MSA 的保留率變化（最大）",
                       "known_detectable": 0.667,
                       "known_detectable_what": "步驟 314 的真頭與打亂頭之差",
                       "ratio": eff / 0.667}
    out["verdict"] = {
        "call": ("scaffold_qualifies" if passing else "no_scaffold_qualifies"),
        "passing": passing, "excluded_scaffolds": excluded,
        "cross_condition_warning": ("本批與既有各批是不同條件（開 MSA vs "
                                    "msa:empty），分母也不同；跨條件比較只能當方向"),
        "meaning": (("在 MSA 摺模組、鏈上無 template 的條件下，這些骨架在 %s 上 "
                     "≥ %.2f：%s" % (TARGET, RETAIN_MIN, passing)) if passing
                    else ("在 MSA 摺模組、鏈上無 template 的條件下，"
                          "納入比較的骨架都沒有達到 %.2f" % RETAIN_MIN))}
    log("\n判定：%s" % out["verdict"]["call"])
    log("\n*** 還沒完 —— 要寫 results/332_CONCLUSION_AUDIT.md 並通過 "
        "scripts/313_conclusion_audit.py --check 才可以把結論說出去 ***")
    return write(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", type=int, default=None)
    ap.add_argument("--verify_only", action="store_true")
    ap.add_argument("--score_only", action="store_true")
    a = ap.parse_args()
    if a.verify_only:
        verify()
        return 0
    if not a.score_only:
        if a.gpu is None:
            raise SystemExit("[332] 要 --gpu（由排程器用 {GPU} 傳入）")
        rc = do_run(a.gpu)
        if rc:
            return rc
    return judge(f"{RES}/332_msa_fold")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        sys.exit(2)
